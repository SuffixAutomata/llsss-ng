#include "boundary_lookahead.hpp"
#include "return_strip.hpp"
#include "rolling_boundary.hpp"
#include "solver.hpp"

namespace rlife::llsss {

namespace {

using Tree = SuccinctSliceTree;

template <class Visit> void leaf_paths(const Tree& tree, Visit visit) {
  std::vector<std::uint8_t> path(tree.depth());
  auto descend = [&](auto& self, Tree::Node v, std::size_t depth) -> void {
    if(depth == path.size()) {
      visit(v - tree.leaf_begin(), path);
      return;
    }
    const auto children = tree.child_block(v);
    auto child = children.first;
    for(unsigned label = 0; label < 4; ++label) {
      if(children.mask & (1U << label)) {
        path[depth] = label;
        self(self, child++, depth + 1);
      }
    }
  };
  descend(descend, 0, 0);
}

template <unsigned K> struct Plan {
  BoundaryRelation<K> actual;
  std::optional<BoundaryLookahead<K>> future;
};

// Two bits per possible return height. A real completion at h+j for
// 1 <= j <= K <= short_window must extend the old path by j zero rows.
// A stable background lets us pad a shorter return through the whole
// block. Follow the joint zero transition from the right and record both
// reachability and presence of a live cell in the preceding tile. A hit
// before the final row retries a shorter block before any trie mutation.
template <unsigned K> class ReturnScreen {
  std::size_t short_start_, long_start_;
  std::uint8_t initial_ = 0;
  std::vector<std::uint8_t> flags_, carry_;

  [[nodiscard]] unsigned advance(unsigned flags, std::size_t last) const {
    if(last == std::numeric_limits<std::size_t>::max())
      return flags;
    if(last >= short_start_ + K)
      return 0;
    for(unsigned j = 0; j < K; ++j) {
      if(last >= short_start_ + j + 1)
        flags &= ~(3U << (2 * j));
      else if(last >= long_start_ + j + 1)
        flags |= (flags & (1U << (2 * j))) << 1;
    }
    return flags;
  }

public:
  ReturnScreen(const Geometry& g, std::size_t h, bool detect, std::size_t leaves)
      : short_start_(h - g.short_window()), long_start_(h - g.long_window()) {
    for(unsigned j = 0; j < K; ++j)
      if(detect && g.complete_tile(h + j + 1))
        initial_ |= 1U << (2 * j);
    if(initial_)
      flags_.assign(leaves, initial_);
  }

  void start(std::size_t leaves) {
    if(initial_)
      carry_.assign(leaves, 0);
  }
#if defined(__GNUC__) || defined(__clang__)
  [[gnu::noinline]]
#endif
  void visit(std::size_t right, std::size_t left, const std::uint8_t* history, std::size_t h) {
    if(!flags_[right])
      return;
    auto last = std::numeric_limits<std::size_t>::max();
    for(auto i = h; i > long_start_ + 1; --i) {
      if(history[i - 1] & 3U) {
        last = i - 1;
        break;
      }
    }
    detail::merge_states(carry_[left], static_cast<std::uint8_t>(advance(flags_[right], last)));
  }
  void finish() { flags_.swap(carry_); }

  [[nodiscard]] bool enabled() const { return initial_ != 0; }
  void seed(std::size_t i, std::size_t last) { flags_[i] = advance(initial_, last); }
  unsigned at_end(std::size_t i) const { return flags_[i]; }
  static constexpr unsigned earlier = 0xaaU & ((1U << (2 * (K - 1))) - 1U);
  static constexpr unsigned final = 2U << (2 * (K - 1));
};

} // namespace

struct Solver::BoundarySearch {
  std::vector<Plan<1>> single;
  std::vector<Plan<2>> pairs;
  std::vector<Plan<3>> triples;
  std::vector<ReturnStrip> strips;

  void build_strips(Solver& s) {
    const auto m = s.options_.return_strip;
    strips.resize(s.width_);
    for(auto side : {Side::Left, Side::Right}) {
      const auto mode = side == Side::Left ? s.options_.left_edge : s.options_.right_edge;
      // Skip the fixed background columns or the redundant copy across
      // an even symmetry axis. The real edge is just outside the strip.
      const unsigned skip = mode == EdgeMode::Background ? 2 : mode == EdgeMode::Even ? 1 : 0;
      if(m + skip > s.width_)
        throw std::runtime_error("--return-strip does not fit beside the specified edge");
      const auto i = side == Side::Left ? skip : s.width_ - m - skip;
      auto& strip = strips[i];
      const auto count = m == 2 ? strip.add<2>(s.geometry_, s.rule_, side, mode) : strip.add<3>(s.geometry_, s.rule_, side, mode);
      if(s.options_.phase_timings)
        std::cerr << "Return strip " << i << " accepted " << count << " of " << (1U << (s.geometry_.short_window() * m)) << '\n';
    }
  }

  RollingBoundary reached;
  std::size_t previous_tile = 0;

  void prepare_cover(Solver& s) {
    const auto h = s.height_;
    const auto& g = s.geometry_;
    const auto interval = s.options_.rolling_cover;
    if(!interval || !g.complete_tile(h) || (previous_tile && g.w_position(h) - previous_tile < interval))
      return;

    // Bound both recursion depths and the explicit, temporary graph.
    // Large frontiers simply continue in the native succinct format.
    if(h > 4096 || s.slices_.size() > 512)
      return;
    std::uint64_t size = 0;
    for(const auto& t : s.slices_)
      size += t.leaf_count();
    for(const auto& gate : s.pair_gates_)
      size += gate.size();
    if(size > 100000)
      return;

    previous_tile = g.w_position(h);
    s.phase("  rolling boundary cover");
    reached.start_sample();
    try {
      const auto n = s.slices_.size();
      RollingBoundary::Difference diff{reached, {}};
      diff.graph.resize(n);
      for(std::size_t i = 0; i < n; ++i) {
        auto& layer = diff.graph[i];
        const auto& tree = s.slices_[i];
        layer.vertices.resize(tree.leaf_count());
        leaf_paths(tree, [&](std::size_t k, const auto& path) {
          auto& v = layer.vertices[k];
          v.symbol = reached.letter(path, g.short_window(), i == 0);
          v.witness = std::any_of(path.begin(), path.begin() + g.long_window(), [](auto x) { return x != 0; });
        });
        if(i + 1 < n) {
          const auto a = tree.leaf_begin(), b = s.slices_[i + 1].leaf_begin();
          s.walk_current_edges(i, [&](Node l, Node r, const auto&, const auto&) {
            layer.vertices[l - a].children.push_back(static_cast<RollingBoundary::Id>(r - b));
          });
        }
      }

      // Only expose restrictions once the complete diagram operation has
      // succeeded. The native and joint sweeps consume the same mask.
      const auto added = diff.apply(!s.options_.bcaf);
      std::size_t dropped = 0;
      s.rolling_keep_.resize(n);
      for(std::size_t i = 0; i < n; ++i) {
        auto& mask = diff.graph[i].keep;
        const auto removed = std::count(mask.begin(), mask.end(), 0);
        dropped += removed;
        if(removed)
          s.rolling_keep_[i] = std::move(mask);
      }
      if(!dropped)
        s.rolling_keep_.clear();
      if(s.options_.phase_timings)
        std::cerr << "Cover " << h << " dropped " << dropped << " states " << reached.count(reached.root())
                  << " new " << reached.count(added) << " nodes " << reached.nodes() << " units " << reached.units() << '\n';
    } catch(const RollingBoundary::Limit&) {
      if(s.options_.phase_timings)
        std::cerr << "Cover " << h << " skipped (diagram limit)\n";
      reached = RollingBoundary{};
      s.rolling_keep_.clear();
    }
    s.monitor_memory_cap();
  }

  template <unsigned K> struct Sweep;
};

// One transaction. Both sweeps read the old trees. They produce packed
// chronological extensions and a restart index, and commit only after
// excluding an earlier completion and finding support across every cut.
template <unsigned K> struct Solver::BoundarySearch::Sweep {
  using Relation = BoundaryRelation<K>;
  using State = typename Relation::State;
  using Edges = typename Relation::Edges;
  using Plane = BoundaryPlane<K>;
  using Extra = std::vector<std::uint64_t>;

  Solver& s;
  const Plan<K>& plan;
  const std::size_t h, n;
  const int workers;
  std::vector<BoundaryArchive<K>> right;
  std::vector<BoundaryTail<K>> tails;
  std::vector<PackedTags> keep;
  std::vector<PairGate> output;
  bool possible_final = false;

  Sweep(Solver& solver, const Plan<K>& p)
      : s(solver), plan(p), h(s.height_), n(s.slices_.size()), workers(s.options_.verbose ? 1 : s.options_.worker_count),
        right(n), tails(n), keep(n), output(n - 1) {}

  // Between columns all
  // workers have joined, and neither pass has changed the input. We
  // can abandon an oversized block without completing the other pass.
  void check_stop() const {
    s.monitor_memory_cap();
    if(s.options_.return_plan != ReturnPlan::Fixed && (s.memory_cap_reached_ || checkpoint_interrupt_requested()))
      throw TerminalStop{};
  }

  template <class Visit> void walk(std::size_t i, Visit visit) {
    if(s.can_walk_current_edges_parallel(i)) {
      s.walk_current_edges_parallel<false>(i, visit);
    } else {
      s.walk_current_edges(i, [&](Node l, Node r, const auto& history, const auto&) {
        visit(l, r, history, [&] { return s.history_all_accepts(history.data(), h); }, std::nullopt, 0, 0);
      });
    }
  }

  void mark(Side side, Plane& plane, Extra* extra) const {
    const bool from_left = side == Side::Left;
    const auto& tree = s.slices_[from_left ? 0 : n - 1];
    const auto mode = from_left ? s.options_.left_edge : s.options_.right_edge;
    plane = new_plane(from_left ? 0 : n - 1);
    if(extra)
      extra->resize(plane.size());
    if(mode == EdgeMode::Background) {
      for(std::size_t i = 0; i < plane.size(); ++i)
        plane.set(i, {1, 0});
      if(extra)
        std::fill(extra->begin(), extra->end(), plan.future->right_end(mode, nullptr));
      return;
    }
    leaf_paths(tree, [&](std::size_t i, const auto& path) {
      plane.set(i, {plan.actual.end_mask(mode, side, path.data() + h), 0});
      if(extra)
        (*extra)[i] = plan.future->right_end(mode, path.data() + h);
    });
  }

  Plane new_plane(std::size_t i) const {
    const auto& tree = s.slices_[i];
    if(!s.options_.bcaf)
      return Plane(tree.leaf_count(), 0);
    const auto range = local_prefix_uninteresting_range(tree, s.geometry_.long_window());
    if(range.begin != range.end && range.begin != tree.leaf_begin())
      throw std::logic_error("all-zero prefix is out of order");
    return Plane(tree.leaf_count(), range.end - range.begin);
  }

  const ReturnStrip* strip(std::size_t i, unsigned columns) const {
    if constexpr(K == 3) {
      if(s.options_.return_strip == columns) {
        const auto& table = s.boundary_search_->strips[i];
        if(table.active())
          return &table;
      }
    }
    return nullptr;
  }

  // Visit just the last 2p-3 old levels. The table entry already has
  // its final three rows in boundary-state order.
  void filter_pairs(std::size_t i, Plane& plane, const ReturnStrip& table) const {
    const auto& tree = s.slices_[i];
    const auto start = h - table.prefix_rows();
    const auto first = tree.level_begin(start), last = tree.level_end(start);
    auto descend = [&](auto& self, Node v, std::size_t depth, unsigned key) -> void {
      if(depth == h) {
        auto k = v - tree.leaf_begin();
        auto reach = plane[k];
        reach.normal &= table.pairs(key);
        reach.witness &= reach.normal;
        plane.set(k, reach);
        return;
      }
      const auto children = tree.child_block(v);
      auto child = children.first;
      for(unsigned labels = children.mask; labels; labels &= labels - 1)
        self(self, child++, depth + 1, (key << 2) | std::countr_zero(labels));
    };
    constexpr Node block = 256;
    detail::boundary_tasks((last - first + block - 1) / block, workers, [&](std::size_t index) {
      const auto lo = first + index * block;
      for(auto v = lo; v < std::min(lo + block, last); ++v)
        descend(descend, v, start, 0);
    });
  }

  void finish_right(std::size_t i, Plane& plane, Extra& extra) const {
    if(s.trim_diagonal_ && i + 2 == n) {
      unsigned forbidden = 0;
      for(unsigned j = 0; j < K; ++j)
        if(s.clipped_row(h + j))
          forbidden |= 1U << (2 * K - 1 - j);
      State allowed = 0;
      for(unsigned pair = 0; pair < Relation::state_count; ++pair)
        if(!(pair & forbidden))
          allowed |= State{1} << pair;
      for(std::size_t k = 0; k < plane.size(); ++k) {
        auto reach = plane[k];
        reach.normal &= allowed;
        reach.witness &= allowed;
        plane.set(k, reach);
      }
    }
    if(!s.rolling_keep_.empty() && !s.rolling_keep_[i].empty()) {
      if(plane.size() != s.rolling_keep_[i].size())
        throw std::logic_error("rolling cut changed inside a boundary sweep");
      for(std::size_t k = 0; k < plane.size(); ++k)
        if(!s.rolling_keep_[i][k])
          plane.set(k, {});
    }
    if(const auto* table = strip(i, 2))
      filter_pairs(i, plane, *table);
    if(plan.future || strip(i, 3)) {
      for(std::size_t k = 0; k < plane.size(); ++k) {
        auto reach = plane[k];
        if(plan.future)
          plan.future->filter(reach, extra[k]);
        else
          reach.witness &= reach.normal;
        plane.set(k, reach);
      }
    }
    plane.mark_local();
  }

  unsigned backward() {
    Plane incoming;
    Extra future;
    mark(Side::Right, incoming, plan.future ? &future : nullptr);
    finish_right(n - 1, incoming, future);
    // A general file start need not have the forced zero prefix of @bg.
    bool detect = s.options_.detect_ends;
    if(detect && h + K <= 2 * s.geometry_.short_window()) {
      detect = false;
      for(const auto& t : s.slices_) {
        for(std::size_t j = 0; j < h + K - s.geometry_.short_window(); ++j)
          if(t.child_mask(t.level_begin(j)) != 1U) {
            detect = true;
            break;
          }
        if(detect)
          break;
      }
    }
    ReturnScreen<K> ends(s.geometry_, h, detect, incoming.size());
    right.back().encode(std::move(incoming), workers);
    if(ends.enabled()) {
      const auto& last_tree = s.slices_.back();
      s.walk_leaves(last_tree, [&](Node leaf, std::size_t, std::size_t last) {
        ends.seed(leaf - last_tree.leaf_begin(), last);
      });
    }

    for(std::size_t t = n - 1; t > 0; --t) {
      const auto i = t - 1;
      const auto a = s.slices_[i].leaf_begin(), b = s.slices_[t].leaf_begin();
      auto dst = new_plane(i);
      ends.start(dst.size());
      Extra previous(plan.future ? dst.size() : 0);
      const auto* table = strip(i, 3);
      walk(i, [&](Node l, Node r, const auto& history, auto active, auto packed, std::size_t, std::size_t) {
        const auto& src = right[t][r - b];
        if(!src.normal)
          return;
        const auto x = active();
        if(!x)
          return;
        if constexpr(K == 1) {
          // The native one-step mask already *is* the entire relation.
          const auto allowed = static_cast<std::uint8_t>(x & expand_right_edges(src.normal));
          if(!allowed)
            return;
          if(ends.enabled() && (allowed & 1U))
            ends.visit(r - b, l - a, history.data(), h);
          dst.merge_normal(l - a, project_left_edges(allowed));
          dst.merge_witness(l - a, project_left_edges(allowed & expand_right_edges(src.witness)));
          return;
        }
        auto edges = plan.actual.mask(x, history.data() + h, packed);
        auto reached = edges.backward(src.normal);
        if(!reached)
          return;
        if(ends.enabled() && (src.normal & edges.bits[0] & 1U))
          ends.visit(r - b, l - a, history.data(), h);
        // Compute witness support with the ordinary relation. Lookahead
        // only restricts normal reach. The final intersection in filter()
        // makes S a subset of R without needing persistent forbidden edges.
        if(src.witness == src.normal)
          dst.merge_witness(l - a, reached);
        else if(src.witness)
          dst.merge_witness(l - a, edges.backward(src.witness));
        if constexpr(K == 3) {
          if(table) {
            table->restrict(edges, history.data() + h, packed);
            reached = edges.backward(src.normal);
            if(!reached)
              return;
          }
        }
        if(plan.future) {
          const auto extra = plan.future->restrict_edges(edges, future[r - b], history.data() + h, x, packed);
          reached = edges.backward(src.normal);
          if(!reached)
            return;
          detail::merge_states(previous[l - a], extra);
        }
        dst.merge_normal(l - a, reached);
      });
      ends.finish();
      finish_right(i, dst, previous);
      right[i].encode(std::move(dst), workers);
      future = std::move(previous);
      check_stop();
    }
    unsigned possible = 0;
    if(ends.enabled()) {
      Plane test;
      mark(Side::Left, test, nullptr);
      for(std::size_t v = 0; v < test.size(); ++v)
        if(test[v].normal & 1U)
          possible |= ends.at_end(v);
    }
    possible_final = possible & ReturnScreen<K>::final;
    return possible & ReturnScreen<K>::earlier;
  }

  // The edge layout is column-major, but restart paths use DFS order,
  // oldest row first. Start a new range at the first surviving descendant
  // before adding a group that would cross the target range size.
  static void emit_index(PairGate& gate, const Edges& edges, const std::uint8_t* history, std::size_t h) {
    static constexpr auto order = [] {
      std::array<unsigned, Relation::edge_count> result{};
      for(unsigned i = 0; i < result.size(); ++i)
        for(unsigned j = 0; j < K; ++j)
          result[i] = result[i] * 8 + Relation::triple(i, j);
      return result;
    }();
    auto first = Relation::edge_count;
    for(unsigned a = 0; a < Relation::radix; ++a) {
      auto bits = edges.bits[a];
      while(bits) {
        first = std::min(first, order[Relation::state_count * a + std::countr_zero(bits)]);
        bits &= bits - 1;
      }
    }
    if(first == Relation::edge_count)
      throw std::logic_error("empty boundary restart group");
    std::vector<std::uint8_t> path(history, history + h);
    for(unsigned j = 0; j < K; ++j)
      path.push_back(geometry_pair_triple_order[(first >> (3 * (K - 1 - j))) & 7U]);
    gate.add_index_path(gate.size(), path.data(), h + K);
  }

  bool forward() {
    Plane left;
    mark(Side::Left, left, nullptr);
    const bool indexed = workers > 1;
    for(std::size_t i = 0; i < n; ++i) {
      const auto a = s.slices_[i].leaf_begin();
      keep[i].reset_size(s.slices_[i].node_count());
      tails[i].collect(left, right[i], keep[i], a, workers);
      right[i].release();
      if(i + 1 == n)
        break;
      const auto b = s.slices_[i + 1].leaf_begin();
      const auto& src = right[i + 1];
      BoundaryArchive<K> here;
      here.encode(std::move(left), workers);
      auto next = new_plane(i + 1);
      auto& gate = output[i];
      std::vector<PairGate> segments;
      if(indexed) {
        segments.resize(s.pair_gates_[i].index_starts.size());
        if(segments.empty())
          throw std::logic_error("missing input boundary index");
        for(auto& part : segments)
          part.reset_index(h + K);
        gate.reset_index(h + K);
      }
      walk(i, [&](Node l, Node r, const auto& history, auto active, auto packed, std::size_t checkpoint, std::size_t) {
        l -= a;
        r -= b;
        const auto& L = here[l];
        if(!L.normal)
          return;
        const auto& R = src[r];
        if(!R.normal)
          return;
        const auto x = active();
        if(!x)
          return;
        if constexpr(K == 1) {
          const auto all = static_cast<std::uint8_t>(x & expand_left_edges(L.normal) & expand_right_edges(R.normal));
          if(!all)
            return;
          const auto prefix = expand_left_edges(L.witness);
          next.merge_normal(r, project_right_edges(all));
          next.merge_witness(r, project_right_edges(all & prefix));
          const auto final = static_cast<std::uint8_t>(all & (prefix | expand_right_edges(R.witness)));
          if(!final)
            return;
          const auto count = std::popcount(final);
          auto& part = indexed ? segments[checkpoint] : gate;
          if(indexed && (!part.size() || part.size() - part.index_starts.back() + count > PairGate::index_quantum))
            part.add_index_path_with_final(part.size(), history.data(), h, geometry_pair_triple_order[std::countr_zero(final)]);
          part.append_implicit_ones(count);
          return;
        }
        auto edges = plan.actual.mask(x, history.data() + h, packed);
        unsigned count = 0;
        State normal = 0, witness = 0;
        for(unsigned u = 0; u < Relation::radix; ++u) {
          const auto prefix = Relation::spread(L.witness, u);
          auto& allowed = edges.bits[u];
          allowed &= Relation::spread(L.normal, u) & R.normal;
          normal |= allowed;
          witness |= allowed & prefix;
          allowed &= prefix | R.witness;
          count += std::popcount(allowed);
        }
        next.merge_normal(r, normal);
        next.merge_witness(r, witness);
        if(!count)
          return;
        auto& part = indexed ? segments[checkpoint] : gate;
        if(indexed && (!part.size() || part.size() - part.index_starts.back() + count > PairGate::index_quantum))
          emit_index(part, edges, history.data(), h);
        part.append_implicit_ones(count);
      });
      if(indexed) {
        std::size_t indexes = 0;
        for(const auto& part : segments)
          indexes += part.index_starts.size();
        gate.reserve_index_entries(indexes);
        for(auto& part : segments)
          gate.append(std::move(part));
      }
      if(gate.size() == 0)
        return false;
      if(indexed && !gate.index_ready(h + K))
        throw std::logic_error("invalid boundary output index");
      left = std::move(next);
      check_stop();
    }

    return true;
  }

  void commit() {
    s.phase("  boundary reification");
    std::vector<Tree*> trees;
    std::vector<PackedTags*> tags;
    for(std::size_t i = 0; i < n; ++i) {
      trees.push_back(&s.slices_[i]);
      tags.push_back(&keep[i]);
    }
    if(!Tree::reify_parallel_group(trees, tags, workers))
      throw std::logic_error("supported boundary has an empty tree");
    keep.clear();
    s.phase("  boundary append");
    detail::boundary_tasks(n, workers, [&](std::size_t i) { tails[i].append_to(s.slices_[i]); });
    s.pair_gates_ = std::move(output);
    s.height_ += K;
    s.pair_gate_depth_ = s.height_;
    s.cached_partial_.reset();
    s.cached_completion_.reset();
    s.cached_completion_height_ = possible_final ? std::numeric_limits<std::size_t>::max() : s.height_;
    s.monitor_memory_cap();
  }

  static constexpr unsigned retry_two = 4; // outside the range of committed step sizes

  unsigned run() {
    s.phase("  boundary right");
    if(auto earlier = backward()) {
      // A return at h+2 allows an exact two-row retry. A possible
      // return at h+1 must go through the single-row path.
      return (earlier & 2U) ? 0U : retry_two;
    }
    s.phase("  boundary left");
    if(!forward())
      return 0;
    commit();
    return K;
  }
};

// A screened return can be extremely sparse. Start at the unique blank
// right edge and follow only histories with an all-zero final window.
// The old graph is implicit, so fixing the right pair and descending the
// two tries is sufficient. No gate offsets or explicit edge list are needed.
std::optional<Board> Solver::sparse_completion() {
  if(options_.right_edge != EdgeMode::Background || height_ > 2048 || slices_.size() < 2 || slices_.back().leaf_count() != 1)
    return std::nullopt;
  const auto last = slices_.back().leaf_begin();
  if(!std::ranges::all_of(slices_.back().lineage(last), [](auto label) { return label == 0; }))
    return std::nullopt;

  using Id = std::uint32_t;
  constexpr Id none = std::numeric_limits<Id>::max();
  struct Supported {
    Node leaf;
    unsigned local;
    // Smallest successor supplying the requested flags anywhere in this
    // suffix. Bit 0 means activity immediately before the zero window,
    // bit 1 means activity in the first long window (BCAF).
    std::array<Id, 4> next;
  };
  struct alignas(64) Part {
    std::size_t visits = 0, entries = 0;
    std::vector<std::uint8_t> history;
    std::vector<Supported> kept;
  };
  const auto first = geometry_.long_window();
  const auto short_start = height_ - geometry_.short_window();
  const auto long_start = height_ - first;
  std::vector<std::vector<Supported>> layers(slices_.size());
  layers.back().push_back({last, 0, {0, none, none, none}});
  const auto workers = options_.verbose ? 1 : options_.worker_count;
  std::vector<Part> parts(workers);
  for(auto& part : parts)
    part.history.resize(height_);

  // Dense cases use the ordinary tag sweep. Charge in batches to avoid
  // synchronizing workers at every branch.
  struct Limit {};
  std::atomic<std::size_t> work = 0, stored = 0;
  try {
    for(auto j = layers.size() - 1; j > 0; --j) {
      auto& dst = layers[j - 1];
      const auto& source = layers[j];
      auto action = [&](Id k, std::size_t worker) {
        auto& part = parts[worker];
        const auto labels = slices_[j].lineage(source[k].leaf);
        auto guard = [&] {
          if(!(part.visits++ % 16384) && work.fetch_add(16384, std::memory_order_relaxed) >= 300000000)
            throw Limit{};
        };
        auto emit = [&](Node leaf, Id) {
          if(!(part.entries++ % 4096) && stored.fetch_add(4096, std::memory_order_relaxed) >= 2000000)
            throw Limit{};
          unsigned local = 0;
          for(auto q = long_start; q < short_start; ++q)
            if(part.history[q] & 3)
              local |= 1;
          for(std::size_t q = 0; q < first; ++q)
            if(part.history[q] & 3)
              local |= 2;
          Supported out{leaf, local, {}};
          for(unsigned mask = 0; mask < 4; ++mask)
            out.next[mask] = source[k].next[mask & ~local] == none ? none : k;
          part.kept.push_back(out);
        };
        walk_fixed_right<true>(j - 1, 0, part.history, [&](auto d) { return labels[d]; }, emit, guard);
      };
      if(source.size() > 16 && workers > 1) {
        execute_indexed_tasks(source.size(), workers, &action, [](void* context, std::size_t id, std::size_t worker) {
          (*static_cast<decltype(action)*>(context))(id, worker);
        });
      } else {
        for(Id k = 0; k < source.size(); ++k)
          action(k, 0);
      }
      for(auto& part : parts) {
        dst.insert(dst.end(), part.kept.begin(), part.kept.end());
        part.kept.clear();
      }
      if(dst.empty())
        return std::nullopt;
      std::sort(dst.begin(), dst.end(), [](const auto& x, const auto& y) { return x.leaf < y.leaf; });
      std::size_t pos = 0;
      for(const auto& item : dst) {
        if(pos && dst[pos - 1].leaf == item.leaf) {
          for(unsigned mask = 0; mask < 4; ++mask)
            dst[pos - 1].next[mask] = std::min(dst[pos - 1].next[mask], item.next[mask]);
        } else {
          dst[pos++] = item;
        }
      }
      dst.resize(pos);
    }
  } catch(const Limit&) {
    return std::nullopt;
  }

  unsigned needed = options_.bcaf ? 3 : 1;
  for(Id k = 0; k < layers.front().size(); ++k) {
    if(layers.front()[k].next[needed] == none)
      continue;
    std::vector<std::vector<std::uint8_t>> lineages;
    for(std::size_t i = 0; i < layers.size(); ++i) {
      const auto& node = layers[i][k];
      lineages.push_back(slices_[i].lineage(node.leaf));
      k = node.next[needed];
      needed &= ~node.local;
    }
    if(needed)
      throw std::logic_error("sparse return lost its witness");
    if(options_.phase_timings)
      std::cerr << "Sparse return at " << height_ << '\n';
    return board_from_lineages(lineages);
  }
  return std::nullopt;
}

void Solver::initialize_boundary_search() {
  if(options_.return_strip) {
    if(options_.explicitly_set.contains("boundary_rows") && options_.boundary_rows != 3)
      throw std::runtime_error("--return-strip requires three-row boundary sweeps");
    options_.boundary_rows = 3;
  }
  const auto rows = options_.boundary_rows;
  const auto gap = options_.boundary_gap;
  if(rows > geometry_.short_window())
    throw std::runtime_error("--boundary-rows exceeds the geometry lookback");
  if(gap) {
    if(rows == 1 || gap < rows || gap > geometry_.short_window())
      throw std::runtime_error("--boundary-gap requires 2 or 3 boundary rows and a gap between that count and the geometry lookback");
    if(!rule_.accepts(0))
      throw std::runtime_error("--boundary-gap requires a stable zero background");
  }
  if(options_.rolling_cover && (!options_.detect_ends || !options_.halt_on_ends))
    throw std::runtime_error("--rolling-cover requires detection and halt on the first completion");

  boundary_search_ = std::make_shared<BoundarySearch>();
  if(options_.return_strip)
    boundary_search_->build_strips(*this);
  auto build = [&]<unsigned K>(std::vector<Plan<K>>& plans) {
    typename BoundaryRelation<K>::Rows offsets{};
    std::iota(offsets.begin(), offsets.end(), 0);
    plans.resize(geometry_.subtile_count);
    for(std::size_t i = 0; i < plans.size(); ++i) {
      plans[i].actual.build(geometry_acceptance_, i, offsets, options_.left_edge, options_.right_edge);
      if(gap && K > 1) {
        plans[i].future.emplace().build(geometry_acceptance_, i, gap, options_.right_edge);
      }
    }
  };
  build(boundary_search_->single);
  if(rows >= 2)
    build(boundary_search_->pairs);
  if(rows == 3)
    build(boundary_search_->triples);
  std::cout << "boundary rows=" << rows << " gap=" << gap << " rolling_cover=" << options_.rolling_cover << '\n';
}

unsigned Solver::advance_boundary(std::size_t completed_rows) {
  auto& search = *boundary_search_;
  rolling_keep_.clear();
  if(height_ < geometry_.long_window() || options_.partition_constraint || !pair_gates_ready_ || slices_.size() < 2)
    return 0;
  search.prepare_cover(*this);
  auto rows = options_.boundary_rows;
  if((options_.bcaf && !bcaf_clause_begin_depth_) || (options_.detect_ends && !rule_.accepts(0)))
    return 0;
  // Use short steps at the inexpensive end of a bounded search. Do not
  // cross a requested halt, checkpoint, partial or partition materialization.
  if(options_.halt_height >= 0 || return_cut_ != no_cut || probe_cut_ != no_cut) {
    const auto target = options_.halt_height >= 0 ? static_cast<std::size_t>(options_.halt_height) * geometry_.subtile_count
                                                  : std::min(return_cut_, probe_cut_);
    if(target <= height_)
      return 0;
    if(auto remainder = (target - height_) % rows)
      rows = static_cast<unsigned>(remainder);
  }
  for(unsigned j = 1; j < rows; ++j) {
    const auto middle = height_ + j;
    if((options_.row_limit && completed_rows + j >= *options_.row_limit) ||
       (options_.partial_mode == PartialMode::Every && middle % options_.partial_every == 0) ||
       (options_.save_mode == SaveMode::Every && middle % options_.save_every == 0))
      rows = j;
  }

  const auto phase = height_ % geometry_.subtile_count;
  if(rows == 1)
    return BoundarySearch::Sweep<1>(*this, search.single[phase]).run();
  if(rows == 2)
    return BoundarySearch::Sweep<2>(*this, search.pairs[phase]).run();
  const auto advanced = BoundarySearch::Sweep<3>(*this, search.triples[phase]).run();
  if(advanced == BoundarySearch::Sweep<3>::retry_two)
    return BoundarySearch::Sweep<2>(*this, search.pairs[phase]).run();
  return advanced;
}

} // namespace rlife::llsss
