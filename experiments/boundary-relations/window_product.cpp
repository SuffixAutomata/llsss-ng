// Offline measurement. See BOUNDARY_SEARCH.md for the probe build.
// The input should be an unpartitioned BCAF search from @bg.
#include "probe.hpp"

#include <array>
#include <atomic>
#include <bit>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <omp.h>

namespace {
using namespace rlife::llsss;
using Index = std::uint32_t;
using Count = std::uint64_t;
using Tree = SuccinctSliceTree;

constexpr Index none = ~Index{0};
constexpr int workers = 16;

void require(bool condition, const char* message) {
  if(!condition)
    throw std::runtime_error(message);
}

// A column or adjacent pair is encoded oldest first. Only the last
// 'window' labels survive. The low bit records local BCAF interest.
template <bool Pair, class Emit>
void recent(const Tree& tree, const Geometry& g, Emit emit) {
  const auto depth = tree.depth();
  const auto window = g.history_window(g.subtile_position(depth));
  constexpr unsigned bits = Pair ? 2 : 1;
  require(depth >= g.long_window() && window * bits < 64, "unsupported lookback");
  const auto mask = (Count{1} << (bits * window)) - 1;
  std::vector<Count> cursor(depth);
  for(std::size_t j = 0; j < depth; ++j)
    cursor[j] = tree.level_begin(j + 1);
  auto visit = [&](auto& self, Count v, std::size_t d, Count code, bool interesting) -> void {
    if(d == depth) {
      emit(v - tree.leaf_begin(), ((code & mask) << 1) | interesting);
      return;
    }
    const auto children = tree.child_mask(v);
    for(unsigned x = 0; x < 4; ++x)
      if(children & (1U << x))
        self(self, cursor[d]++, d + 1, (code << bits) | (Pair ? x : x >> 1),
             interesting || (d < g.long_window() && x));
  };
  visit(visit, 0, 0, 0, false);
}


#include "residual.hpp"

// Translated copies of old pairs and triples. Descend all matching
// positions in lockstep. The occurrence mask at a leaf is the exact set
// of positions admitting this *full* history. No suffix hashing.
struct ColumnCounts {
  Count total = 0, distinct = 0, adjacent = 0, holes = 0;
  std::array<Count, 33> multiplicity{};

  void add(unsigned positions) {
    const auto copies = std::popcount(positions);
    total += copies;
    ++distinct;
    const auto consecutive = std::popcount(positions & (positions >> 1));
    adjacent += consecutive;
    holes += consecutive + 1 < copies;
    ++multiplicity[copies];
  }

  void combine(const ColumnCounts& other) {
    distinct += other.distinct;
    total += other.total;
    adjacent += other.adjacent;
    holes += other.holes;
    for(unsigned i = 1; i < multiplicity.size(); ++i)
      multiplicity[i] += other.multiplicity[i];
  }
};

template <bool Triples> void columns(Solver& s) {
  const auto n = s.slices_.size() - Triples;
  const auto h = s.height_;
  require(n > 0 && n < 32 && h < 512, "width or height exceeds probe limits");
  struct Cursor {
    Tree::Node a, b;
  };
  struct Cuts {
    unsigned mask = 0;
    std::array<Cursor, 32> v;
  };
  struct Seed {
    Cuts cuts;
    std::vector<std::uint8_t> path;
  };
  constexpr auto choices = Triples ? 8U : 4U;
  const auto split = std::min(h, s.geometry_.short_window() + (Triples ? 5 : 7));
  std::vector<Seed> seeds;
  auto visit = [&](auto& self, const Cuts& at, std::size_t d, auto& path, ColumnCounts& result, bool divide) -> void {
    if(divide && d == split) {
      // Inactive slots of the scratch arrays are intentionally untouched.
      // Initialize them only when making a persistent work item.
      Seed seed{};
      seed.cuts.mask = at.mask;
      for(auto x = at.mask; x; x &= x - 1) {
        const auto i = std::countr_zero(x);
        seed.cuts.v[i] = at.v[i];
      }
      seed.path = path;
      seeds.push_back(std::move(seed));
      return;
    }
    if(d == h) {
      result.add(at.mask);
      return;
    }
    Cuts next[choices];
    const auto allowed = Triples ? s.history_all_accepts(path.data(), d) : 255U;
    for(auto x = at.mask; x; x &= x - 1) {
      unsigned i = std::countr_zero(x);
      auto [a, b] = at.v[i];
      if constexpr(Triples) {
        auto step = s.pair_step(s.slices_[i], s.slices_[i + 1], a, b, d, [&] { return allowed; });
        for(unsigned y = step.active; y; y &= y - 1) {
          unsigned t = std::countr_zero(y);
          const auto delta = s.pair_transitions_[step.transition_key].child_offsets[t];
          next[t].mask |= 1U << i;
          next[t].v[i] = {step.left_first + (delta & 3U), step.right_first + (delta >> 2U)};
        }
      } else {
        const auto step = s.slices_[i].child_block(a);
        auto child = step.first;
        for(unsigned y = step.mask; y; y &= y - 1) {
          unsigned t = std::countr_zero(y);
          next[t].mask |= 1U << i;
          next[t].v[i] = {child++, 0};
        }
      }
    }
    for(unsigned t = 0; t < choices; ++t) {
      if(next[t].mask) {
        path[d] = geometry_pair_triple_order[t];
        self(self, next[t], d + 1, path, result, divide);
      }
    }
  };
  Cuts root{};
  root.mask = (1U << n) - 1;
  std::vector<std::uint8_t> path(h);
  ColumnCounts total;
  visit(visit, root, 0, path, total, true);
  std::vector<ColumnCounts> per(seeds.size());
#pragma omp parallel for num_threads(workers) schedule(dynamic, 1)
  for(std::size_t k = 0; k < seeds.size(); ++k)
    visit(visit, seeds[k].cuts, split, seeds[k].path, per[k], false);
  for(const auto& part : per)
    total.combine(part);
  Count expected = 0;
  for(unsigned i = 0; i < n; ++i)
    expected += Triples ? s.pair_gates_[i].size() : s.slices_[i].leaf_count();
  require(total.total == expected, "multicolumn traversal count mismatch");
  std::cout << "columns," << h << ',' << (Triples ? 3 : 2) << ',' << total.total << ',' << total.distinct
            << ',' << total.adjacent << ',' << total.holes;
  for(unsigned i = 1; i <= n; ++i)
    std::cout << ',' << total.multiplicity[i];
  std::cout << std::endl;
}


void spectrum(Solver& s) {
  Count total = 0, labels = 0, tagged = 0, max_group = 0;
  for(const auto& t : s.slices_) {
    std::vector<Count> codes(t.leaf_count());
    recent<true>(t, s.geometry_, [&](Count v, Count x) { codes[v] = x; });
    std::sort(codes.begin(), codes.end());
    total += codes.size();
    for(std::size_t j = 0; j < codes.size();) {
      const auto start = j;
      if(!j || (codes[j] >> 1) != (codes[j - 1] >> 1))
        ++labels;
      ++tagged;
      while(j < codes.size() && codes[j] == codes[start])
        ++j;
      max_group = std::max<Count>(max_group, j - start);
    }
  }
  std::cout << "labels," << s.height_ << ',' << total << ',' << labels << ',' << tagged << ',' << max_group << std::endl;
}

// Predecessor lists for one adjacency, indexed by the right vertex.
// The last vertex of the full chain is a fixed all-zero pair. Once the
// two right histories match on their recent columns, the two predecessors
// need match only on their outer (left) column.
struct Layer {
  std::vector<Index> start, targets, label;

  void load(Solver& s, std::size_t i) {
    auto& left = s.slices_[i];
    auto& right = s.slices_[i + 1];
    const auto a = left.leaf_begin(), b = right.leaf_begin();
    const auto count = s.pair_gates_[i].size();
    require(std::max({left.leaf_count(), right.leaf_count(), count}) < none, "index overflow");
    start.resize(right.leaf_count() + 1);
    auto walk = [&](auto emit) {
      s.walk_current_edges_parallel(i, [&](Count l, Count r, const auto&, const auto&, std::size_t, std::size_t) {
        emit(l - a, r - b);
      });
    };
    walk([&](Index, Index r) {
      std::atomic_ref<Index>(start[r + 1]).fetch_add(1, std::memory_order_relaxed);
    });
    std::partial_sum(start.begin(), start.end(), start.begin());
    require(start.back() == count, "gate count mismatch");
    targets.resize(count);
    std::vector<Index> offsets(start);
    walk([&](Index l, Index r) {
      targets[std::atomic_ref<Index>(offsets[r]).fetch_add(1, std::memory_order_relaxed)] = l;
    });
    label.resize(left.leaf_count());
    recent<false>(left, s.geometry_, [&](Count v, Count x) { label[v] = x; });
  }

  Index outer(Index x) const { return label[x] >> 1; }
  unsigned interest(Index x) const { return label[x] & 1U; }
};

using Graph = std::vector<Layer>;

struct Match {
  Index a, b;
  unsigned flags;
  bool operator<(const Match& rhs) const { return std::tie(a, b) < std::tie(rhs.a, rhs.b); }
};

// Bit i records existence of a matched suffix whose two prefix-interest
// booleans are the two bits of i. OR combines alternatives without ever
// taking the first witness from one suffix and the second from another.
unsigned advance(unsigned flags, unsigned interest) {
  if(interest & 1)
    flags = (flags & 10U) | ((flags & 5U) << 1);
  if(interest & 2)
    flags = (flags & 12U) | ((flags & 3U) << 2);
  return flags;
}

struct alignas(64) Worker {
  std::vector<Index> head, next;
  std::vector<Match> out;

  Worker() : head(65536, none) {}

  void append(Index a, Index b, unsigned flags, bool same) {
    if(same && a > b) {
      std::swap(a, b);
      flags = (flags & 9U) | ((flags & 2U) << 1) | ((flags & 4U) >> 1);
    }
    out.push_back({a, b, flags});
  }
};

template <class Iterator> std::size_t reduce_matches(Iterator first, Iterator last) {
  std::sort(first, last);
  auto dst = first;
  for(auto it = first; it != last; ++it) {
    auto m = *it;
    if(dst != first && m.a == dst[-1].a && m.b == dst[-1].b)
      dst[-1].flags |= m.flags;
    else
      *dst++ = m;
  }
  return dst - first;
}

void combine(std::vector<Match>& pairs, std::vector<Worker>& tasks, Index vertices) {
  std::size_t size = 0;
  for(auto& w : tasks)
    size += w.out.size();
  pairs.clear();
  if(size < 65536) {
    pairs.reserve(size);
    for(auto& w : tasks)
      pairs.insert(pairs.end(), w.out.begin(), w.out.end());
    pairs.resize(reduce_matches(pairs.begin(), pairs.end()));
    return;
  }

  // The product can generate many copies of a single match. Give equal
  // endpoints the same bucket, sorted on a disjoint interval. Buckets
  // must remain ordered for the next layer's lower_bound.
  constexpr int buckets = 512;
  using Row = std::array<std::size_t, buckets>;
  std::vector<Row> offsets(tasks.size());
  const auto shift = std::bit_width(vertices) > 9 ? std::bit_width(vertices) - 9 : 0;
#pragma omp parallel for num_threads(workers)
  for(std::size_t j = 0; j < tasks.size(); ++j)
    for(auto m : tasks[j].out)
      ++offsets[j][m.a >> shift];

  std::array<std::size_t, buckets + 1> start{};
  for(int k = 0; k < buckets; ++k) {
    auto cursor = start[k];
    for(auto& w : offsets) {
      auto count = w[k];
      w[k] = cursor;
      cursor += count;
    }
    start[k + 1] = cursor;
  }
  pairs.resize(size);
#pragma omp parallel for num_threads(workers)
  for(std::size_t j = 0; j < tasks.size(); ++j) {
    auto write = offsets[j];
    for(auto m : tasks[j].out)
      pairs[write[m.a >> shift]++] = m;
  }
  tasks.clear();
  Row used{};
#pragma omp parallel for num_threads(workers) schedule(dynamic, 1)
  for(int k = 0; k < buckets; ++k)
    used[k] = reduce_matches(pairs.begin() + start[k], pairs.begin() + start[k + 1]);
  size = 0;
  for(int k = 0; k < buckets; ++k) {
    if(used[k] && size < start[k])
      std::copy(pairs.begin() + start[k], pairs.begin() + start[k] + used[k], pairs.begin() + size);
    size += used[k];
  }
  pairs.resize(size);
}

std::vector<Match> product(const Graph& first, Solver& other, bool same) {
  std::vector<Match> pairs;
  // In a self-product, implicit diagonal paths have not diverged yet.
  // A pair in 'pairs' has diverged even if it has since rejoined.
  if(!same)
    pairs.push_back({0, 0, 1});
  std::vector<std::uint8_t> common(1, 1);
  for(std::size_t pos = first.size(); pos > 0; --pos) {
    if(!same && pairs.empty())
      break;
    Layer tmp;
    if(!same)
      tmp.load(other, pos - 1);
    const auto& x = first[pos - 1];
    const auto& y = same ? x : tmp;
    std::vector<std::uint8_t> next(same ? x.label.size() : 0);
    std::vector<Worker> tasks(workers);
    const std::size_t n = x.start.size() - 1;
    constexpr unsigned grain = 4096;
#pragma omp parallel for num_threads(workers) schedule(dynamic, 1)
    for(std::size_t chunk = 0; chunk < n; chunk += grain) {
      auto& w = tasks[omp_get_thread_num()];
      auto cur = std::lower_bound(pairs.begin(), pairs.end(), Match{static_cast<Index>(chunk), 0, 0});
      for(std::size_t a = chunk; a < std::min(chunk + grain, n); ++a) {
        if(!same && (cur == pairs.end() || cur->a != a))
          continue;
        const auto begin = x.start[a], end = x.start[a + 1];
        if(w.next.size() < end - begin)
          w.next.resize(end - begin);
        for(auto j = begin; j < end; ++j) {
          const auto l = x.targets[j], c = x.outer(l);
          if(same && common[a]) {
            std::atomic_ref<std::uint8_t>(next[l]).fetch_or(advance(common[a], 3 * x.interest(l)), std::memory_order_relaxed);
            for(auto m = w.head[c]; m != none; m = w.next[m - begin]) {
              const auto k = x.targets[m];
              if(l != k)
                w.append(l, k, advance(common[a], 2 * x.interest(l) + x.interest(k)), true);
            }
          }
          w.next[j - begin] = w.head[c];
          w.head[c] = j;
        }
        while(cur != pairs.end() && cur->a == a) {
          const auto b = cur->b;
          for(auto j = y.start[b]; j < y.start[b + 1]; ++j) {
            const auto k = y.targets[j];
            for(auto m = w.head[y.outer(k)]; m != none; m = w.next[m - begin]) {
              const auto l = x.targets[m];
              w.append(l, k, advance(cur->flags, 2 * x.interest(l) + y.interest(k)), same);
            }
          }
          ++cur;
        }
        for(auto j = begin; j < end; ++j)
          w.head[x.outer(x.targets[j])] = none;
      }
    }
    common.swap(next);
    combine(pairs, tasks, x.label.size());
  }
  return pairs;
}

// Tiny-instance check. Enumerate complete paths independently of the
// synchronized product. Count paths for each word and left endpoint.
using Word = std::vector<Index>;
struct Counts {
  Count all = 0;
  Count witnessed = 0;
};
using Paths = std::map<Word, std::map<Index, Counts>>;

Graph materialize(Solver& s) {
  Graph graph(s.slices_.size() - 1);
  for(std::size_t i = 0; i < graph.size(); ++i)
    graph[i].load(s, i);
  return graph;
}

Paths enumerate(const Graph& graph) {
  Paths words;
  Word path(graph.size());
  Count n = 0;
  auto walk = [&](auto& self, std::size_t pos, Index r, bool witness) -> void {
    if(!pos) {
      require(++n <= 2000000, "use --check only on small instances");
      auto& item = words[path][r];
      ++item.all;
      item.witnessed += witness;
      return;
    }
    const auto& layer = graph[pos - 1];
    for(auto j = layer.start[r]; j < layer.start[r + 1]; ++j) {
      auto l = layer.targets[j];
      path[pos - 1] = layer.outer(l);
      self(self, pos - 1, l, witness || layer.interest(l));
    }
  };
  walk(walk, graph.size(), 0, false);
  return words;
}

void check(const Paths& first, const Paths& second, bool same, const std::vector<Match>& pairs) {
  std::map<std::pair<Index, Index>, bool> expected;
  for(const auto& [word, endpoints] : first) {
    auto it = second.find(word);
    if(it == second.end())
      continue;
    for(auto [a, u] : endpoints) {
      for(auto [b, v] : it->second) {
        if(same && (a > b || (a == b && u.all < 2)))
          continue;
        expected[{a, b}] |= same && a == b ? u.witnessed >= 2 : u.witnessed && v.witnessed;
      }
    }
  }
  require(expected.size() == pairs.size(), "incorrect product size");
  for(auto m : pairs)
    require(expected.at({m.a, m.b}) == bool(m.flags & 8U), "incorrect witness result");
}

void compare(Solver& s, bool verify) {
  const auto& g = s.geometry_;
  const auto phase = g.subtile_position(s.height_);
  const auto length = g.history_window(phase);
  const auto tile = static_cast<std::size_t>(g.subtile_count);
  require(s.options_.right_edge == EdgeMode::Background && s.slices_.back().leaf_count() == 1 &&
          s.options_.bcaf && s.height_ >= g.long_window() &&
          Solver::magic_background(s.options_.start, g.short_window()).width == s.width_,
          "use a live @bg checkpoint with BCAF and right background");

  // If the omitted rows are all forced zeros, the window is injective.
  // At any earlier same-phase height, the first active tile would also
  // have to be shifted, which is impossible for two BCAF witnesses.
  if(!verify && s.height_ - length <= g.short_window()) {
    const auto earlier = (s.height_ - g.long_window()) / tile;
    std::cout << "forced," << s.height_ << ',' << length << ',' << earlier << std::endl;
    return;
  }
  require(length <= 16, "product lookup requires at most 16 bits per column");
  if(!s.can_walk_current_edges_parallel(0))
    s.build_pair_gate_indexes();
  const auto graph = materialize(s);
  const auto paths = verify ? enumerate(graph) : Paths{};
  auto measure = [&](Solver& rhs) {
    const bool same = &s == &rhs;
    auto pairs = product(graph, rhs, same);
    if(verify) {
      if(same)
        check(paths, paths, true, pairs);
      else
        check(paths, enumerate(materialize(rhs)), false, pairs);
    }
    auto both = std::count_if(pairs.begin(), pairs.end(), [](Match m) { return m.flags & 8U; });
    std::cout << "product," << s.height_ << ',' << rhs.height_ << ',' << pairs.size() << ',' << both << std::endl;
  };
  measure(s);

  Options o;
  o.start = s.options_.start;
  o.rule = s.options_.rule;
  o.left_edge = s.options_.left_edge;
  o.right_edge = s.options_.right_edge;
  o.geometry = s.options_.geometry;
  o.bcaf = true;
  o.detect_ends = false;
  o.partial_mode = PartialMode::None;
  o.save_mode = SaveMode::None;
  o.worker_count = workers;
  o.inspection_only = true;
  Solver earlier(o);
  while(earlier.height_ + 1 < s.height_) {
    require(earlier.advance_one_row(), "unexpected exhaustion during replay");
    if(earlier.height_ >= g.long_window() && g.subtile_position(earlier.height_) == phase)
      measure(earlier);
  }
}

// Compare complete tries, then compare every arc in canonical DFS
// order. Restart indexes can split up that order differently. Witness
// clauses on intermediate ancestors may have been strengthened when
// more than one row was built at once. Count those differences separately.
void equal_frontiers(Solver& a, Solver& b) {
  require(a.options_.geometry == b.options_.geometry && a.options_.rule == b.options_.rule &&
              a.options_.bcaf == b.options_.bcaf && a.options_.left_edge == b.options_.left_edge &&
              a.options_.right_edge == b.options_.right_edge && a.options_.start == b.options_.start &&
              a.height_ == b.height_ && a.width_ == b.width_ && a.slices_.size() == b.slices_.size() &&
              a.pair_gates_.size() == b.pair_gates_.size(),
          "incompatible searches");
  Count labels = 0, nodes = 0, clauses = 0, different = 0, edges = 0, largest = 0;
  for(std::size_t i = 0; i < a.slices_.size(); ++i) {
    const auto& x = a.slices_[i];
    const auto& y = b.slices_[i];
    require(x.checkpoint_levels() == y.checkpoint_levels() && x.checkpoint_words() == y.checkpoint_words(),
            "unequal history tries");
    labels += x.leaf_count();
    nodes += x.node_count();
    const auto& u = x.bcaf_checkpoint_bytes();
    const auto& v = y.bcaf_checkpoint_bytes();
    require(u.size() == v.size(), "different clause dimensions");
    clauses += u.size();
    for(std::size_t j = 0; j < u.size(); ++j)
      different += u[j] != v[j];
  }

  for(auto* s : {&a, &b})
    if(!s->can_walk_current_edges_parallel(0))
      s->build_pair_gate_indexes();

  for(std::size_t i = 0; i < a.pair_gates_.size(); ++i) {
    const Count total = a.pair_gates_[i].size();
    require(total == b.pair_gates_[i].size(), "different arc counts");
    require(total <= (Count{1} << 31), "too many arcs at one position for comparison");
    auto stream = std::make_unique_for_overwrite<Count[]>(total);
    for(auto* s : {&a, &b}) {
      const auto& starts = s->pair_gates_[i].index_starts;
      auto cursor = starts;
      const auto left = s->slices_[i].leaf_begin(), right = s->slices_[i + 1].leaf_begin();
      require(s->slices_[i].leaf_count() <= none && s->slices_[i + 1].leaf_count() <= none, "large leaf id");
      s->walk_current_edges_parallel(i, [&](Count l, Count r, const auto&, const auto&, std::size_t task, std::size_t) {
        const auto j = cursor[task]++;
        require(j < (task + 1 < starts.size() ? starts[task + 1] : total), "arc range overflow");
        const Count word = ((l - left) << 32) | (r - right);
        if(s == &a)
          stream[j] = word;
        else
          require(stream[j] == word, "different arc endpoints");
      });
      for(std::size_t j = 0; j < cursor.size(); ++j)
        require(cursor[j] == (j + 1 < starts.size() ? starts[j + 1] : total), "incomplete arc range");
    }
    edges += total;
    largest = std::max(largest, total);
  }
  std::cout << "equal," << a.height_ << ',' << nodes << ',' << labels << ',' << edges << ',' << largest
            << ',' << clauses << ',' << different << std::endl;
}
} // namespace

int main(int argc, char** argv) try {
  require(argc >= 3, "window_product --columns|--labels|--product|--check|--equal|--left|--right CHECKPOINT ...");
  const std::string mode = argv[1];
  if(mode == "--equal") {
    require(argc == 4, "window_product --equal FIRST SECOND");
    Options o;
    o.loadfile = argv[2];
    o.inspection_only = true;
    o.worker_count = workers;
    o.explicitly_set.insert("threads");
    Solver a(o);
    o.loadfile = argv[3];
    Solver b(o);
    equal_frontiers(a, b);
    return 0;
  }
  require(mode == "--columns" || mode == "--labels" || mode == "--product" || mode == "--check" ||
              mode == "--left" || mode == "--right" || mode == "--plan-left" || mode == "--plan-right", "unknown mode");
  for(int arg = 2; arg < argc; ++arg) {
    Options o;
    o.loadfile = argv[arg];
    o.inspection_only = true;
    o.worker_count = workers;
    o.explicitly_set.insert("threads");
    Solver s(o);
    if(mode.ends_with("left") || mode.ends_with("right")) {
      residual::profile(s, mode.ends_with("right"), mode.starts_with("--plan-"));
    } else if(mode == "--columns") {
      columns<false>(s);
      columns<true>(s);
    } else if(mode == "--labels")
      spectrum(s);
    else
      compare(s, mode == "--check");
  }
  return 0;
} catch(const std::exception& e) {
  std::cerr << e.what() << '\n';
  return 1;
}
