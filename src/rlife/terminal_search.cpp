#include "phase_tail.hpp"
#include "solver.hpp"

#include <atomic>
#include <unordered_map>

namespace rlife::llsss {

// Each join answers a bounded existence question. At cut h there are
// 'rows' unrestricted rows and then S forced zero rows. Any earlier
// solution can be padded through the bound. Work right to left over the
// OLD slice graph, computing sets of possible tails at each vertical cut.
//
// Two implementations share the same local product. The layered version
// stores each message at an old leaf. When histories fit in a word, the
// shared version can use a shorter suffix from a different horizontal
// position and pad it with background at the right edge.
template <class Plan> struct Solver::TerminalSearch {
  using Tree = SuccinctSliceTree;
  using Word = std::uint64_t;
  using Product = typename Plan::Product;
  using Id = std::uint32_t;
  using Bytes = std::vector<std::uint8_t>;
  using Limit = PhaseLimit;
  using Stop = TerminalStop;

  // On the edge A,B,C -> B,C a message on B,C stores the entire
  // Cartesian domain of B and a concrete C. The suffix backpointer works
  // for *every* B in the domain. 'seen' records a first-tile witness.
  // In layered mode ref = local leaf number, next = next layer's index.
  // In shared mode (ref,next) is a pointer to an immutable earlier suffix.
  struct Item {
    Product domain;
    Id column;
    Id ref;
    Id next : 31;
    Id seen : 1;
    Id compatible = ~Id{0};

    bool same(const Item& other) const { return column == other.column && domain == other.domain; }
    bool earlier(const Item& other) const {
      return column < other.column || (column == other.column && domain < other.domain);
    }
    bool preferred(const Item& other) const {
      if(!same(other))
        return earlier(other);
      if(seen != other.seen)
        return seen > other.seen;
      return ref == other.ref ? next < other.next : ref < other.ref;
    }
    bool operator<(const Item& other) const { return ref == other.ref ? preferred(other) : ref < other.ref; }
    bool operator==(const Item& other) const { return ref == other.ref && same(other); }
  };
  struct Record {
    Word pair;
    Item item;
    bool operator<(const Record& other) const { return pair == other.pair ? item.preferred(other.item) : pair < other.pair; }
    bool operator==(const Record& other) const { return pair == other.pair && item.same(other.item); }
  };

  // Only one worker at a time handles a shared pair. The item list grows
  // by sorted runs after a whole layer, so vector indices stay valid.
  struct Vertex {
    Word pair;
    std::vector<Item> items;
    std::unordered_map<Id, Id> processed;
    std::vector<Id> ends;
  };

  // Messages with many possible extensions can fill the whole layer
  // before we try to join them. Group them by the old pair A,B. For
  // frequently used pairs, look up which D columns can actually precede
  // them in the old graph. All phases must use the same old column.
  struct Context {
    struct Previous {
      typename Plan::Prefix prefix;
      bool border;
      Word history;
    };
    Word tag = 0;
    unsigned uses = 0;
    bool complete = false;
    Word possible = 0;
    std::vector<Id> signatures;
    std::vector<Previous> columns;
  };

  template <class Entry> struct alignas(64) Buffer {
    std::vector<Entry> output;
    Bytes history;
    std::vector<std::pair<Id, Word>> cache;
    Word visits = 0, excluded = 0, reused = 0, new_edges = 0;
    Bytes predecessor;
    std::size_t slice = 0;
    std::vector<Context> contexts;
    std::vector<Word> seen_columns;
    Word built = 0, tested = 0, avoided = 0;
  };

  // Limit work before touching the old frontier. A retry at a later cut
  // is safe even when a worker aborts in the middle of a relation.
  const Word max_items;
  const Word max_visits;
  static constexpr Word batch = 4096;
  static constexpr unsigned context_bits = 9, column_bits = 12;
  std::atomic<Word> emitted = 0, visited = 0;
  Word retained = 0, remembered = 0;
  bool extra_column = std::is_same_v<Plan, WidePhaseTail>;
  unsigned lookup_after = extra_column ? 0 : 16;

  Solver& s;
  const std::size_t h, n, start;
  const unsigned rows;
  const int workers;
  const unsigned context_limit;
  const Plan plan;

  TerminalSearch(Solver& solver, unsigned free_rows, ReturnSchedule::Budget budget)
      : max_items(budget.items), max_visits(budget.visits), s(solver), h(s.height_), n(s.slices_.size()),
        start(s.geometry_.short_window()), rows(free_rows),
        workers(s.options_.verbose ? 1 : s.options_.worker_count),
        context_limit(std::clamp(std::bit_floor(static_cast<unsigned>(max_items / (2048ULL * workers))), 96U, 1024U)),
        plan(s.geometry_acceptance_, s.geometry_, s.rule_, h, rows) {
    if(!s.pair_gates_ready_ || s.slices_.back().leaf_count() != 1)
      throw Limit{};
    for(const auto& slice : s.slices_)
      if(slice.leaf_count() >= std::numeric_limits<Id>::max())
        throw Limit{};
  }

  template <class Action> void parallel(std::size_t size, Action action) const {
    if(workers > 1) {
      execute_indexed_tasks(size, workers, &action, [](void* context, std::size_t index, std::size_t worker) {
        (*static_cast<Action*>(context))(index, worker);
      });
    } else {
      for(std::size_t index = 0; index < size; ++index)
        action(index, 0);
    }
  }

  void check_stop() {
    s.monitor_memory_cap();
    if(s.memory_cap_reached_ || checkpoint_interrupt_requested())
      throw Stop{};
  }

  // If the live set is sparse, fix the right lineage and enumerate only
  // incoming edges. The first S rows are all zero in every old slice.
  template <class Label, class Visit>
  void incoming(std::size_t i, Bytes& history, Label label, Visit visit) const {
    const auto first = s.slices_[i].leaf_begin();
    s.walk_fixed_right<false>(i, start, history, label,
                              [&](Node v, Id column) { visit(static_cast<Id>(v - first), column); }, [] {});
  }

  struct Skip {};

  // For a high-pressure layer retain the actual edge data as well as
  // the signatures. Test whether the next join can produce ANY message
  // before storing this one. As with the cheaper signature test, every
  // real path supplies a witness. A work limit leaves the item alive.
  bool extends(const typename Context::Previous& prev, const Product& a, unsigned b, unsigned& work) const {
    bool found = false;
    auto guard = [&] {
      if(!work--)
        throw Skip{};
    };
    plan.template extend<true>(prev.prefix, a, b, prev.border, [&] { return prev.history; },
                               [&](const Product&, unsigned, Id) {
                                 found = true;
                                 return true;
                               }, guard);
    return found;
  }

  template <class Entry> void prepare_contexts(Buffer<Entry>& buf, std::size_t i) const {
    if(s.options_.return_plan == ReturnPlan::Fixed || !i || h > 256)
      return;
    buf.slice = i;
    buf.predecessor.resize(h);
    buf.contexts.resize(1U << context_bits);
    if constexpr(std::is_same_v<Entry, Record>)
      buf.seen_columns.resize(1U << column_bits);
  }

  // A layered item will only be used at this position. A shared one
  // may be reused farther left. In that case test the UNION of the
  // possible D columns over every remaining non-border position.
  // Position 0 is special: shared() redoes the join there without D.
  template <class Entry>
  bool supported(Buffer<Entry>& buf, Word ref, const std::uint8_t* end, Id compatible, const Product& a, unsigned b,
                 Word& earlier) const {
    if(buf.contexts.empty())
      return true;
    constexpr bool sharing = std::is_same_v<Entry, Record>;
    const auto bucket = sharing ? (ref * 0x9e3779b97f4a7c15ULL >> (64 - context_bits)) : ref % buf.contexts.size();
    auto& entry = buf.contexts[bucket];
    if(!entry.uses || entry.tag != ref) {
      entry.tag = ref;
      entry.uses = 0;
      entry.complete = false;
    }
    if(entry.uses <= lookup_after && entry.uses++ == lookup_after) {
      // The current history encodes A,B,C in bits 0,1,2. The right
      // lineage of the preceding triple is A,B in bits 1,0.
      const auto* path = end - h;
      auto label = [&](auto depth) { return ((path[depth] & 1U) << 1) | ((path[depth] >> 1) & 1U); };
      ++buf.built;
      auto& keys = entry.signatures;
      keys.clear();
      auto& columns = entry.columns;
      columns.clear();
      const bool deep = extra_column && buf.slice > 1;
      const auto capacity = deep ? context_limit : 96U;
      unsigned steps = std::max(4096U, 32 * capacity);
      if constexpr(sharing) {
        steps *= std::min<std::size_t>(8, buf.slice);
        if(!static_cast<Id>(buf.built))
          std::fill(buf.seen_columns.begin(), buf.seen_columns.end(), 0);
      }
      auto guard = [&] {
        if(!steps--)
          throw Skip{};
      };
      bool border = false;
      auto collect_key = [&](Node, Id column) {
        if constexpr(sharing) {
          // At most 32 old bits per column. Store the full column
          // and a lookup serial. A collision only causes extra work.
          auto& seen = buf.seen_columns[(column * 0x9e3779b9U) >> (32 - column_bits)];
          const Word stamp = (buf.built << 32) | column;
          if(static_cast<Id>(buf.built) && seen == stamp)
            return;
          seen = stamp;
        }
        const auto* cut = buf.predecessor.data() + h;
        const auto old = plan.template prefix<true>(cut);
        if(deep) {
          const auto history = plan.history(cut);
          // Equal factor inputs need one test. Allow either set of
          // earlier histories. Mixing them can only add support.
          if(!columns.empty() && columns.back().prefix.abc == old.abc && columns.back().prefix.ab == old.ab) {
            columns.back().history |= history;
            columns.back().border |= border;
            return;
          }
          if(keys.size() < capacity)
            columns.push_back({old, border, history});
        } else if(!keys.empty() && keys.back() == old.signature) {
          return;
        }
        if(keys.size() == capacity)
          throw Skip{};
        keys.push_back(old.signature);
      };
      try {
        if constexpr(sharing) {
          // Visit the border first. If the same D occurs again we
          // must keep the version that does not require an E to its left.
          for(std::size_t j = 1; j <= buf.slice; ++j) {
            if(!contains(s.slices_[j], ref))
              continue;
            border = j == 1;
            s.walk_fixed_right<false>(j - 1, start, buf.predecessor, label, collect_key, guard);
          }
        } else {
          s.walk_fixed_right<false>(buf.slice - 1, start, buf.predecessor, label, collect_key, guard);
        }
        if(deep) {
          Id all = 0;
          for(auto key : keys)
            all |= key;
          // Expand the four-bit signature to a byte per phase. If three
          // old bits are read, permit both values of the high bit.
          entry.possible = 0;
          for(unsigned t = 0; t < 8; ++t)
            entry.possible |= (Word{17} * ((all >> (4 * t)) & 15U)) << (8 * t);
        }
        entry.complete = true;
      } catch(const Skip&) {
        // An incomplete list cannot reject a candidate.
      }
    }
    if(!entry.complete)
      return true;
    if(extra_column && buf.slice > 1)
      earlier &= entry.possible;
    ++buf.tested;
    unsigned work = std::max(32768U, 128 * context_limit);
    try {
      for(unsigned i = 0; i < entry.signatures.size(); ++i) {
        if(entry.signatures[i] & ~compatible)
          continue;
        if(entry.columns.empty() || extends(entry.columns[i], a, b, work))
          return true;
      }
    } catch(const Skip&) {
      return true;
    }
    ++buf.avoided;
    return false;
  }

  // Apply the phase product to an interval of states on one old edge.
  // The optional D-history bound depends only on the left leaf (old A,B).
  template <class Entry>
  void join(Buffer<Entry>& buf, const std::vector<Item>& from, Id first, Id last, const std::uint8_t* end,
            bool border, bool witness, Id ref, Word pair = 0) {
    if(first == last)
      return;
    if(s.options_.return_plan == ReturnPlan::Fixed)
      combine<false>(buf, from, first, last, end, border, witness, ref, pair);
    else
      combine<true>(buf, from, first, last, end, border, witness, ref, pair);
  }

  template <bool Filter, class Entry>
  void combine(Buffer<Entry>& buf, const std::vector<Item>& from, Id first, Id last, const std::uint8_t* end,
               bool border, bool witness, Id ref, Word pair) {
    const auto prefix = plan.template prefix<Filter>(end);
    Word earlier = 0;
    auto history = [&] {
      if(!earlier) {
        if constexpr(std::is_same_v<Entry, Item>) {
          auto& saved = buf.cache[ref % buf.cache.size()];
          if(saved.first != ref + 1)
            saved = {ref + 1, plan.history(end)};
          earlier = saved.second;
        } else {
          earlier = plan.history(end);
        }
      }
      return earlier;
    };
    for(auto k = first; k < last; ++k) {
      if((buf.visits++ % batch) == 0) {
        if(visited.fetch_add(batch, std::memory_order_relaxed) >= max_visits)
          throw Limit{};
        if(checkpoint_interrupt_requested())
          throw Stop{};
      }
      const auto& item = from[k];
      if constexpr(Filter) {
        if(prefix.signature & ~item.compatible) {
          ++buf.excluded;
          continue;
        }
      }
      if(border && !witness && !item.seen)
        continue;
      plan.template extend<Filter>(prefix, item.domain, item.column, border, history,
                                  [&](Product domain, unsigned b, Id compatible = ~Id{0}) {
        if constexpr(Filter)
          if(!supported(buf, std::is_same_v<Entry, Item> ? ref : pair, end, compatible, domain, b, earlier))
            return false;
        if(buf.output.size() % batch == 0 && emitted.fetch_add(batch, std::memory_order_relaxed) >= max_items)
          throw Limit{};
        const Item entry{domain, b, ref, k, static_cast<unsigned>(witness) | item.seen, compatible};
        if constexpr(std::is_same_v<Entry, Item>)
          buf.output.push_back(entry);
        else
          buf.output.push_back({pair, entry});
        return false;
      });
    }
  }

  struct Counts {
    Word visits = 0, excluded = 0, generated = 0, reused = 0;
    Word built = 0, tested = 0, avoided = 0;
  };

  // Large layers can spend more time ordering messages than joining
  // them. Scatter to disjoint buckets with one writer per input range.
  // Layered messages must remain ordered by leaf ID for the dense walk.
  // Shared messages only need each pair's items together and sorted.
  template <class Entry>
  void bucket_sort(std::vector<Entry>& joined, std::vector<Buffer<Entry>>& parts, Id highest_leaf) {
    constexpr unsigned buckets = 256;
    using Histogram = std::array<Id, buckets>;
    std::vector<Histogram> offsets(parts.size());
    const auto shift = highest_leaf > 255 ? std::bit_width(highest_leaf) - 8 : 0;
    auto bucket = [&](const Entry& entry) -> unsigned {
      if constexpr(std::is_same_v<Entry, Item>)
        return entry.ref >> shift;
      else
        return (entry.pair * 0x9e3779b97f4a7c15ULL) >> 56;
    };
    parallel(parts.size(), [&](std::size_t i, std::size_t) {
      for(const auto& entry : parts[i].output)
        ++offsets[i][bucket(entry)];
    });
    Id end = 0;
    std::array<Id, buckets + 1> starts{};
    for(unsigned b = 0; b < buckets; ++b) {
      for(auto& row : offsets) {
        const auto n = row[b];
        row[b] = end;
        end += n;
      }
      starts[b + 1] = end;
    }
    joined.resize(end);
    parallel(parts.size(), [&](std::size_t i, std::size_t) {
      auto pos = offsets[i];
      for(const auto& entry : parts[i].output)
        joined[pos[bucket(entry)]++] = entry;
    });
    parts.clear();
    Histogram used{};
    parallel(buckets, [&](std::size_t b, std::size_t) {
      auto first = joined.begin() + starts[b], last = joined.begin() + starts[b + 1];
      std::sort(first, last);
      used[b] = std::unique(first, last) - first;
    });
    Id count = 0;
    for(unsigned b = 0; b < buckets; ++b) {
      if(used[b] && count < starts[b]) {
        auto first = joined.begin() + starts[b];
        std::move(first, first + used[b], joined.begin() + count);
      }
      count += used[b];
    }
    joined.resize(count);
  }

  template <class Entry>
  std::vector<Entry> collect(std::vector<Buffer<Entry>>& parts, Counts& count, Id highest_leaf = 0) {
    for(const auto& part : parts) {
      count.generated += part.output.size();
      count.visits += part.visits;
      count.excluded += part.excluded;
      count.reused += part.reused;
      count.built += part.built;
      count.tested += part.tested;
      count.avoided += part.avoided;
      remembered += part.new_edges;
    }
    if(remembered > 2 * max_items || count.generated > max_items)
      throw Limit{};
    check_stop();
    std::vector<Entry> joined;
    // Ties on the interface prefer a suffix carrying a witness. Either
    // backpointer is good if the witness flag is the same.
    if(count.generated >= 16384 && workers > 1) {
      bucket_sort(joined, parts, highest_leaf);
    } else {
      joined.reserve(count.generated);
      for(auto& part : parts)
        joined.insert(joined.end(), part.output.begin(), part.output.end());
      parts.clear();
      std::sort(joined.begin(), joined.end());
      joined.erase(std::unique(joined.begin(), joined.end()), joined.end());
    }
    emitted = 0;
    visited = 0;
    return joined;
  }

  void report(std::size_t i, const Counts& count, std::size_t fresh, bool compact = false) {
    if(!compact)
      retained += fresh;
    if(s.options_.return_plan != ReturnPlan::Fixed)
      s.schedule_.layer(count.visits, count.excluded, count.generated + count.avoided);
    if(s.options_.phase_timings) {
      std::cerr << "Terminal slice " << i << " states " << fresh << " visits " << count.visits
                << " emitted " << count.generated << " reused " << count.reused;
      if(s.options_.return_plan != ReturnPlan::Fixed)
        std::cerr << " excluded " << count.excluded;
      std::cerr << '\n';
      if(count.built)
        std::cerr << "Terminal contexts " << i << " after " << lookup_after << " lookups " << count.built
                  << " tested " << count.tested << " avoided " << count.avoided
                  << " depth " << (extra_column && i > 1 ? 2 : 1) << '\n';
    }
    // Learn the break-even point from the previous layer. A lookup is
    // worthwhile on high fan-out edges where most messages are rejected.
    if(s.options_.return_plan != ReturnPlan::Fixed && count.generated + count.avoided > max_items / 4) {
      extra_column = true;
      lookup_after = 0;
    } else if(!extra_column && count.tested >= 65536) {
      if(count.avoided * 5 >= count.tested * 4 && count.tested >= count.built * 32)
        lookup_after = std::max(4U, lookup_after / 2);
      else if(count.avoided * 2 < count.tested || count.tested < count.built * 16)
        lookup_after = std::min(128U, lookup_after * 2);
    }
    if(!compact && retained > 2 * max_items)
      throw Limit{};
    check_stop();
  }

  // Check the remaining left boundary, enumerating only here the possible
  // first column. All old rows have already passed this boundary.
  bool accepts_left(const Item& item, Bytes& path, unsigned& first) const {
    const auto left = s.options_.left_edge;
    if(left == EdgeMode::Background) {
      first = 0;
      if(item.column)
        return false;
      for(int t = 0; t < s.geometry_.period; ++t)
        if(!(Plan::values(item.domain, t) & 1U))
          return false;
      return true;
    }
    path.resize(h + rows + start, 0);
    return plan.enumerate(item.domain, [&](unsigned a) {
      for(unsigned j = 0; j < rows; ++j)
        path[h + j] = (((a >> j) & 1U) << 1) | ((item.column >> j) & 1U);
      for(auto j = h; j < path.size(); ++j)
        if(!s.geometry_acceptance_.boundary_step(path.data(), j, left, Side::Left, path[j]).accepted)
          return false;
      first = a;
      return true;
    });
  }

  template <class Label>
  void write_pair(Board& result, std::size_t i, Label label, unsigned a, unsigned b) const {
    for(auto j = start; j < h + rows; ++j) {
      const auto value = j < h ? label(j) : (((a >> (j - h)) & 1U) << 1) | ((b >> (j - h)) & 1U);
      if(i == 0)
        result[j][0] = value >> 1;
      else if(result[j][i] != (value >> 1))
        throw std::logic_error("terminal backpointer lost its shared column");
      result[j][i + 1] = value & 1U;
    }
  }

  // Ordinary position-dependent variant, using a dense right-leaf index
  // for large ranges and a selective traversal for sparse ranges.
  std::vector<Item> layer(std::size_t i, const std::vector<Item>& from) {
    const auto& left = s.slices_[i];
    const auto& right = s.slices_[i + 1];
    const auto plain = local_prefix_uninteresting_range(left, s.geometry_.long_window());
    std::vector<Buffer<Item>> parts(workers);
    for(auto& buf : parts) {
      buf.history.resize(h);
      buf.cache.resize(4096);
      prepare_contexts(buf, i);
    }
    auto visit = [&](Id l, Id first, Id last, const std::uint8_t* end, std::size_t w) {
      const auto v = left.leaf_begin() + l;
      join(parts[w], from, first, last, end, !i, v < plain.begin || v >= plain.end, l);
    };
    struct Range {
      Id leaf, first, last;
    };
    std::vector<Range> ranges;
    for(Id j = 0; j < from.size();) {
      const auto first = j, leaf = from[j++].ref;
      while(j < from.size() && from[j].ref == leaf)
        ++j;
      ranges.push_back({leaf, first, j});
    }
    if(h < 4096 && ranges.size() * (16 * h + 32) < s.pair_gates_[i].size()) {
      parallel(ranges.size(), [&](std::size_t index, std::size_t w) {
        const auto range = ranges[index];
        const auto labels = right.lineage(right.leaf_begin() + range.leaf);
        auto& history = parts[w].history;
        incoming(i, history, [&](auto d) { return labels[d]; }, [&](Id l, Id) {
          visit(l, range.first, range.last, history.data() + h, w);
        });
      });
    } else {
      std::vector<Id> begin(right.leaf_count() + 1);
      for(auto range : ranges)
        begin[range.leaf + 1] = range.last - range.first;
      std::partial_sum(begin.begin(), begin.end(), begin.begin());
      auto process = [&](Node l, Node r, const auto& history, std::size_t worker) {
        r -= right.leaf_begin();
        visit(l - left.leaf_begin(), begin[r], begin[r + 1], history.data() + h, worker);
      };
      if(s.can_walk_current_edges_parallel(i)) {
        s.walk_current_edges_parallel<false>(i, [&](Node l, Node r, const auto& history, auto&&, auto, auto, auto worker) {
          process(l, r, history, worker);
        });
      } else {
        s.walk_current_edges(i, [&](Node l, Node r, const auto& history, const auto&) { process(l, r, history, 0); });
      }
    }
    Counts count;
    auto result = collect(parts, count, static_cast<Id>(left.leaf_count() - 1));
    result.shrink_to_fit();
    report(i, count, result.size(), s.options_.return_plan != ReturnPlan::Fixed);
    return result;
  }

  // After joining a layer the only live references to it are the indices
  // in the new layer. The product and the D test have both been consumed.
  // Save a concrete suffix for each referenced parent, once. Its next
  // index already refers to the compacted layer on its right.
  struct Trace {
    Id column, ref, next;
  };

  void seal(std::size_t j, std::vector<Trace>& saved, std::vector<Item>& old, std::vector<Item>& fresh) {
    for(auto& parent : old)
      parent.compatible = 0; // scratch space for a one-based index
    saved.reserve(std::min(old.size(), fresh.size() / 16));
    for(auto& child : fresh) {
      auto& parent = old[child.next];
      if(!parent.compatible) {
        saved.push_back({parent.column, parent.ref, parent.next});
        parent.compatible = static_cast<Id>(saved.size());
      }
      child.next = parent.compatible - 1;
    }
    retained += saved.capacity();
    if(s.options_.phase_timings)
      std::cerr << "Terminal trace " << j << " parents " << old.size() << " saved " << saved.size() << '\n';
    if(retained * sizeof(Trace) > 2 * max_items * sizeof(Item))
      throw Limit{};
    check_stop();
  }

  template <bool Compact> [[nodiscard]] std::optional<Board> layered() {
    using Saved = std::conditional_t<Compact, Trace, Item>;
    std::vector<std::vector<Saved>> states(n);
    std::vector<Item> from{{Plan::zero_column, 0, 0, 0, 0}};
    for(auto j = n - 1; j > 0; --j) {
      auto fresh = layer(j - 1, from);
      if(s.trim_diagonal_ && j + 2 == n) {
        unsigned forbidden = 0;
        for(unsigned r = 0; r < rows; ++r)
          if(s.clipped_row(h + r))
            forbidden |= 1U << r;
        std::erase_if(fresh, [&](const Item& item) { return item.column & forbidden; });
      }
      if(fresh.empty())
        return std::nullopt;
      if constexpr(Compact)
        seal(j, states[j], from, fresh);
      else
        states[j] = std::move(from);
      from = std::move(fresh);
    }
    unsigned a = 0;
    Bytes path;
    Id cached = std::numeric_limits<Id>::max();
    for(const auto& item : from) {
      if(cached != item.ref) {
        cached = item.ref;
        path = s.slices_.front().lineage(s.slices_.front().leaf_begin() + item.ref);
      }
      if(!item.seen || !accepts_left(item, path, a))
        continue;
      Board result(h + rows, Bytes(s.width_));
      Trace link{item.column, item.ref, item.next};
      for(std::size_t i = 0; i < n; ++i) {
        const auto& tree = s.slices_[i];
        const auto labels = tree.lineage(tree.leaf_begin() + link.ref);
        write_pair(result, i, [&](auto d) { return labels[d]; }, a, link.column);
        a = link.column;
        if(i + 1 < n) {
          const auto& parent = states[i + 1][link.next];
          link = {parent.column, parent.ref, parent.next};
        }
      }
      return result;
    }
    return std::nullopt;
  }

  // Shared variant. The high half stores the full left column above the
  // cut (omitting S fixed zeros), and the low half the right column.
  unsigned label(Word pair, std::size_t depth) const {
    const auto bits = pair >> (depth - start);
    return ((bits >> 31) & 2U) | (bits & 1U);
  }
  bool contains(const Tree& tree, Word pair) const {
    Node node = tree.level_begin(start);
    for(auto j = start; j < h; ++j) {
      const auto block = tree.child_block(node);
      const auto bit = 1U << label(pair, j);
      if(!(block.mask & bit))
        return false;
      node = block.first + std::popcount(block.mask & (bit - 1));
    }
    return true;
  }

  // Merge-difference one sorted run against all earlier runs of a vertex.
  // A witness may replace a weaker message for subsequent joins. Keep the
  // old entry intact because it might be referenced by a shorter suffix.
  static std::size_t append(Vertex& vertex, std::vector<Record>& records, std::size_t first, std::size_t last) {
    auto& dst = vertex.items;
    Id prev = 0;
    for(auto end : vertex.ends) {
      if(first == last)
        return 0;
      auto at = first;
      for(auto k = first; k < last; ++k) {
        const auto& item = records[k].item;
        while(prev < end && dst[prev].earlier(item))
          ++prev;
        if(prev < end && dst[prev].same(item) && dst[prev].seen >= item.seen)
          continue;
        if(at != k)
          records[at] = records[k];
        ++at;
      }
      prev = end;
      last = at;
    }
    if(first != last) {
      dst.reserve(dst.size() + last - first);
      for(auto at = first; at < last; ++at)
        dst.push_back(records[at].item);
      vertex.ends.push_back(dst.size());
    }
    return last - first;
  }

  [[nodiscard]] std::optional<Board> shared() {
    // The all-zero seed points to itself. Following it pads a shorter
    // suffix out to the requested width, even for a cut at i = 0.
    std::vector<Vertex> active;
    std::unordered_map<Word, Id> index;
    active.push_back({0, {{Plan::zero_column, 0, 0, 0, 0}}, {}, {1}});
    index.emplace(0, 0);
    const auto first_tile = 0x100000001ULL * ((Word{1} << s.geometry_.subtile_count) - 1);

    for(auto j = n - 1; j > 0; --j) {
      const auto i = j - 1;
      std::vector<Buffer<Record>> parts(workers);
      for(auto& buf : parts) {
        buf.history.resize(h);
        prepare_contexts(buf, i);
      }
      parallel(active.size(), [&](std::size_t id, std::size_t worker) {
        auto& old = active[id];
        if(!contains(s.slices_[j], old.pair))
          return;
        auto& buf = parts[worker];
        incoming(i, buf.history, [&](auto d) { return label(old.pair, d); }, [&](Id, Id column) {
          // For the same old triple the join is position independent.
          // At the left edge there is no D column, so redo all intervals
          // without the optional D probe.
          auto [pos, inserted] = old.processed.try_emplace(column, 0);
          buf.new_edges += inserted;
          const auto first = i ? pos->second : 0U;
          buf.reused += first;
          pos->second = old.items.size();
          const Word pair = (Word{column} << 32) | (old.pair >> 32);
          join(buf, old.items, first, pos->second, buf.history.data() + h, !i, pair & first_tile, id, pair);
        });
      });

      // Do not make a new suffix visible in the same layer. Otherwise the
      // algorithm could assemble a path wider than the available space.
      Counts count;
      auto records = collect(parts, count);
      std::size_t fresh = 0;
      for(std::size_t k = 0; k < records.size();) {
        const auto pair = records[k].pair;
        const auto first = k;
        while(k < records.size() && records[k].pair == pair)
          ++k;
        auto [it, added] = index.try_emplace(pair, active.size());
        if(added)
          active.push_back({pair, {}, {}, {}});
        fresh += append(active[it->second], records, first, k);
      }
      report(i, count, fresh);
    }
    Bytes path(h);
    unsigned a = 0;
    for(const auto& vertex : active) {
      if(!contains(s.slices_.front(), vertex.pair))
        continue;
      for(auto j = start; j < h; ++j)
        path[j] = label(vertex.pair, j);
      for(auto item : vertex.items) {
        if(!item.seen || !accepts_left(item, path, a))
          continue;
        Board result(h + rows, Bytes(s.width_));
        auto pair = vertex.pair;
        for(std::size_t i = 0; i < n; ++i) {
          write_pair(result, i, [&](auto d) { return label(pair, d); }, a, item.column);
          a = item.column;
          pair = active[item.ref].pair;
          item = active[item.ref].items[item.next];
        }
        return result;
      }
    }
    return std::nullopt;
  }

  std::optional<Board> run() {
    // Large right frontiers make the table of distinct spatial histories
    // expensive. This heuristic changes only the execution strategy.
    // A clipped column makes the join position dependent.
    const bool share = !s.trim_diagonal_ && h - start <= 32 && s.slices_[n - 2].leaf_count() <= 5000;
    if(s.options_.phase_timings)
      std::cerr << "Terminal cut " << h << " free " << rows << " target " << h + rows + start
                << " mode " << (share ? "shared" : "layered") << '\n';
    check_stop();
    auto result = share ? shared() : s.options_.return_plan == ReturnPlan::Fixed ? layered<false>() : layered<true>();
    if(result)
      s.finalize_terminal(*result, h + rows + start);
    return result;
  }
};

// Return the earliest end of this particular witness, discarding any
// padding. Check every ordinary geometry projection and both boundaries
// again, including the old prefix and the full empty closing window.
void Solver::finalize_terminal(Board& result, std::size_t limit) const {
  using Bytes = std::vector<std::uint8_t>;
  const auto start = geometry_.short_window();
  const auto n = width_ - 1;
  auto blank = [](const Bytes& row) { return std::ranges::none_of(row, [](auto b) { return b != 0; }); };
  const auto tile = geometry_.subtile_count;
  if(result.size() < start + tile || !std::all_of(result.begin(), result.begin() + start, blank) ||
     std::all_of(result.begin() + start, result.begin() + start + tile, blank))
    throw std::logic_error("invalid terminal background or witness");
  while(blank(result.back()))
    result.pop_back();
  result.resize(((result.size() + tile - 1) / tile) * tile + start, Bytes(width_));
  if(result.size() > limit || result.size() > return_height_ || !geometry_.complete_tile(result.size()))
    throw std::logic_error("terminal completion outside the requested bound");

  Bytes path(result.size());
  for(std::size_t i = 0; i + 1 < n; ++i) {
    for(std::size_t j = 0; j < result.size(); ++j) {
      const auto& row = result[j];
      if(i + 2 == n && clipped_row(j) && row[i])
        throw std::logic_error("terminal completion exceeds diagonal width");
      const auto label = (row[i] << 2) | (row[i + 1] << 1) | row[i + 2];
      if(!(geometry_acceptance_.interior_mask(path.data(), j) & (1U << label)))
        throw std::logic_error("terminal completion violates a CA equation");
      path[j] = geometry_pair_triple_order[label];
    }
  }
  for(auto side : {Side::Left, Side::Right}) {
    const auto edge = side == Side::Left ? options_.left_edge : options_.right_edge;
    const auto i = side == Side::Left ? 0U : n - 1;
    for(std::size_t j = 0; j < result.size(); ++j) {
      path[j] = (result[j][i] << 1) | result[j][i + 1];
      if(!geometry_acceptance_.boundary_step(path.data(), j, edge, side, path[j]).accepted)
        throw std::logic_error("terminal completion violates a boundary");
    }
  }
}

void Solver::initialize_terminal_search() {
  const auto start = geometry_.short_window();
  const auto tile = static_cast<std::size_t>(geometry_.subtile_count);
  const auto p = static_cast<unsigned>(geometry_.period);
  const auto width = magic_background(options_.start, 0).width;
  if(!rule_.accepts(0) || !width)
    throw std::runtime_error("terminal search requires @bg(W) and a stable zero background");
  if(options_.return_by > std::numeric_limits<std::size_t>::max() / tile)
    throw std::runtime_error("--return-by is too large for this geometry");
  const auto span = options_.return_plan == ReturnPlan::Fixed ? 3ULL : 4ULL;
  if(options_.terminal_rows && *options_.terminal_rows > span * p)
    throw std::runtime_error("--terminal-rows exceeds the phase capacity for this return plan");
  if(options_.return_plan != ReturnPlan::Fixed)
    select_return_plan(width);
  if(!loaded_from_checkpoint_ && !options_.explicitly_set.contains("boundary_rows"))
    options_.boundary_rows = start < 3 || options_.boundary_gap == 2 ? 2 : 3;
  const bool supported = p >= 2 && p <= 8 && geometry_.displacement > 0 && geometry_.displacement < geometry_.period &&
                         options_.right_edge == EdgeMode::Background;
  const bool adaptive = options_.return_plan != ReturnPlan::Fixed && !use_row_cycle_;
  if(adaptive && supported) {
    schedule_.initialize(p, tile);
    if(!options_.probe_returns && !options_.return_by)
      probe_cut_ = start + tile + schedule_.spacing();
  }
  if(options_.probe_returns) {
    if(!supported)
      throw std::runtime_error("--probe-returns needs a background right edge and 0 < k < p <= 8");
    if(options_.probe_returns > (no_cut - start - tile) / tile)
      throw std::runtime_error("--probe-returns interval is too large");
    probe_cut_ = start + tile + options_.probe_returns * tile;
  }
  if(!options_.return_by)
    return;
  return_height_ = options_.return_by * tile;

  // We need one complete active tile between the two zero windows.
  if(return_height_ < 2 * start + tile) {
    return_cut_ = start;
    return;
  }
  // The row search itself always answers the bounded question. A phase
  // join just lets us stop it earlier when the geometry is supported.
  return_cut_ = return_height_;
  if(!supported)
    return;

  const auto available = return_height_ - 2 * start - tile;
  const auto choice = adaptive || available + tile <= 32 + 3 * p ? 3 * p : 5 * p / 2;
  const auto rows = std::min<std::size_t>(available, options_.terminal_rows.value_or(choice));
  return_cut_ = return_height_ - start - rows;
  if(geometry_.history_window(geometry_.subtile_position(return_cut_)) > 32)
    return_cut_ += tile - geometry_.subtile_position(return_cut_);
}

void Solver::consider_early_join() {
  const auto p = static_cast<unsigned>(geometry_.period);
  // Only move the first, automatic cut. For orthogonal, coprime
  // motion a block of at most three rows fits in the fourth phase
  // bit at these periods, even at an unaligned cut.
  if(p < 6 || p > 8 || geometry_.diagonal() || geometry_.subtile_count != 1 ||
     return_height_ - return_cut_ != geometry_.short_window() + 3 * p ||
     height_ < geometry_.short_window() + 1)
    return;
  const auto resident = getMaxRSS();
  const auto block = static_cast<unsigned>(return_cut_ - height_);
  if(const auto move = schedule_.move_to_ending(options_.max_rss_bytes, resident, block)) {
    if(options_.phase_timings)
      std::cerr << "Terminal pressure " << resident << " moving cut " << return_cut_ << " to " << return_cut_ - move << '\n';
    return_cut_ -= move;
  }
}

std::optional<int> Solver::try_terminal() {
  const auto start = geometry_.short_window();
  const auto tile = static_cast<std::size_t>(geometry_.subtile_count);
  const bool adaptive = options_.return_plan != ReturnPlan::Fixed;
  if(height_ < geometry_.long_window() || height_ >= return_height_) {
    std::cout << "no return by W position " << options_.return_by << '\n';
    return finish(0, "bounded");
  }

  // Materializing a partition may have moved past the last legal
  // join. Check the remaining ordinary rows up to the original bound.
  if(return_height_ - height_ < start) {
    return_cut_ = return_height_;
    probe_cut_ = no_cut;
    return std::nullopt;
  }
  const bool probe = height_ < return_cut_;
  const bool automatic = adaptive && probe && !options_.probe_returns;
  const auto resident = adaptive ? getMaxRSS() : 0;
  const bool pressure = automatic && !options_.terminal_rows &&
                        schedule_.reserve_probe(options_.max_rss_bytes, resident);
  const auto remaining = return_height_ - start - height_;
  unsigned rows;
  if(probe) {
    // A probe borrows the current frontier, even for an unbounded run.
    // A miss or work limit leaves all its continuations available.
    const auto interval = tile * options_.probe_returns;
    probe_cut_ = interval && height_ <= no_cut - interval ? height_ + interval : no_cut;
    const unsigned p = geometry_.period;
    const auto choice = automatic ? schedule_.span(pressure) : (height_ - start <= 32 ? 3 * p : 5 * p / 2);
    rows = std::min<std::size_t>(remaining, options_.terminal_rows.value_or(choice));
    rows -= rows % tile;
  } else {
    probe_cut_ = no_cut;
    rows = remaining;
  }
  ReturnSchedule::Budget budget;
  if(adaptive) {
    budget = schedule_.begin(options_.max_rss_bytes, resident, automatic);
    if(options_.phase_timings)
      std::cerr << "Terminal policy at " << height_ << " growth " << schedule_.growth()
                << " items " << budget.items << " visits " << budget.visits << '\n';
  }
  bool limited = false;
  phase("terminal boundary join");
  for(;;) {
    try {
      auto completion = rows > 3U * geometry_.period ? TerminalSearch<WidePhaseTail>(*this, rows, budget).run()
                                                      : TerminalSearch<PhaseTail>(*this, rows, budget).run();
      if(completion) {
        height_ = completion->size();
        completion_at_current_row_ = true;
        std::cout << "completion at flattened depth " << height_ << " (w_pos " << geometry_.position_string(height_) << ")\n";
        emit_board(*completion, "completion");
        return finish(0, "completion");
      }
      if(adaptive)
        confirmed_through_ = std::max(confirmed_through_, (height_ + rows + start) / tile);
      if(!probe || rows == remaining) {
        std::cout << "no return by W position " << options_.return_by << " (cut at " << height_ << ")\n";
        return finish(0, "bounded");
      }
      break;
    } catch(const PhaseLimit&) {
      limited = true;
      if(pressure && !checkpoint_interrupt_requested() && getMaxRSS() < options_.max_rss_bytes) {
        const auto retry = schedule_.retry_span(rows);
        if(retry && (height_ + retry + start) / tile > confirmed_through_) {
          std::cerr << "terminal join at " << height_ << " exceeded limits, reducing to " << retry << " rows\n";
          rows = retry;
          continue;
        }
      }
      // No destructive update has taken place. Try a narrower join a few
      // rows later, eventually letting the ordinary solver reach the bound.
      if(!probe) {
        const auto step = adaptive && schedule_.growth() > 1.5 ? 2U : std::max(2U, (rows + 3) / 4);
        return_cut_ = rows ? height_ + std::min(step, rows) : return_height_;
        if(return_cut_ < return_height_ && geometry_.history_window(geometry_.subtile_position(return_cut_)) > 32)
          return_cut_ += geometry_.subtile_count - geometry_.subtile_position(return_cut_);
      }
      std::cerr << "terminal join at " << height_ << " exceeded limits, continuing the row search\n";
      break;
    } catch(const TerminalStop&) {
      // Report the incomplete run at the untouched frontier.
      break;
    }
  }
  if(checkpoint_interrupt_requested())
    return finish_interrupted();
  monitor_memory_cap();
  if(memory_cap_reached_)
    return finish(0, "memory_cap");
  if(automatic) {
    schedule_.feedback(limited);
    const auto interval = schedule_.spacing();
    probe_cut_ = height_ <= no_cut - interval ? height_ + interval : no_cut;
    if(options_.phase_timings)
      std::cerr << "Terminal work " << schedule_.work() << " next " << probe_cut_
                << " free " << options_.terminal_rows.value_or(schedule_.span()) << '\n';
  }
  return std::nullopt;
}

} // namespace rlife::llsss
