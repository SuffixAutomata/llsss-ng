// Included by the offline window_product diagnostic. Compare the right
// (or left) languages of suffix-labelled vertices without determinizing
// their path graph. This computes a sufficient test for equivalence.
// One layer of adjacency is materialized at a time.
#pragma once

namespace residual {

Count hash64(Count x) {
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31);
}

// Store one original vertex ID per class. Representatives can depend
// on scheduling. Class membership never depends on a hash collision.
template <class Hash, class Equal>
std::vector<Index> identify(Index n, Hash hash, Equal equal) {
  const auto capacity = std::bit_ceil(Count{n} * 2);
  std::vector<Index> slots(capacity);
  std::vector<Index> cls(n);
#pragma omp parallel for num_threads(workers) schedule(static)
  for(Index i = 0; i < n; ++i) {
    auto h = hash(i);
    for(;; ++h) {
      std::atomic_ref<Index> slot(slots[h & (capacity - 1)]);
      auto used = slot.load(std::memory_order_relaxed);
      if(!used && slot.compare_exchange_strong(used, i + 1, std::memory_order_relaxed)) {
        cls[i] = i;
        break;
      }
      if(equal(i, used - 1)) {
        cls[i] = used - 1;
        break;
      }
    }
  }
  return cls;
}

struct Neighbors {
  std::vector<Index> begin, end, values;

  void collect(Solver& s, std::size_t pos, bool to_right, const std::vector<Index>& other) {
    const auto i = to_right ? pos : pos - 1;
    const auto n = s.slices_[pos].leaf_count();
    const auto& gate = s.pair_gates_[i];
    const auto m = gate.size();
    require(m < none, "too many arcs per layer");
    begin.assign(n + 1, 0);

    // Enumerate once, in disjoint DFS intervals. Group by source so
    // comparisons can scan flat, sorted successor lists.
    struct Edge {
      Index src, dst;
    };
    auto arcs = std::make_unique_for_overwrite<Edge[]>(m);
    auto cursor = gate.index_starts;
    const auto l0 = s.slices_[i].leaf_begin(), r0 = s.slices_[i + 1].leaf_begin();
    s.walk_current_edges_parallel(i, [&](Count l, Count r, const auto&, const auto&, std::size_t task, std::size_t) {
      const Index a = l - l0, b = r - r0;
      const auto v = to_right ? a : b;
      const auto u = to_right ? b : a;
      const auto idx = cursor[task]++;
      require(idx < (task + 1 < cursor.size() ? gate.index_starts[task + 1] : m), "offset outside arc range");
      arcs[idx] = {v, other[u]};
      std::atomic_ref<Index>(begin[v]).fetch_add(1, std::memory_order_relaxed);
    });
    std::partial_sum(begin.begin(), begin.end(), begin.begin());
    require(begin.back() == m, "incomplete arcs");

    values.resize(m);
#pragma omp parallel for num_threads(workers) schedule(static)
    for(Count j = 0; j < m; ++j) {
      const auto [a, b] = arcs[j];
      const auto k = std::atomic_ref<Index>(begin[a]).fetch_sub(1, std::memory_order_relaxed);
      values[k - 1] = b;
    }
    arcs.reset();
    end.resize(n);
#pragma omp parallel for num_threads(workers) schedule(dynamic, 8192)
    for(Count v = 0; v < n; ++v) {
      auto first = values.begin() + begin[v], last = values.begin() + begin[v + 1];
      std::sort(first, last);
      end[v] = std::unique(first, last) - values.begin();
    }
  }

  Index size(Index v) const { return end.empty() ? 0 : end[v] - begin[v]; }

  std::vector<Index> groups(Index n) const {
    if(end.empty())
      return std::vector<Index>(n);
    return identify(n, [&](Index v) {
      Count h = 0;
      for(auto j = begin[v]; j != end[v]; ++j)
        h = (h + values[j] + 1) * 0x9e3779b97f4a7c15ULL;
      return hash64(h);
    }, [&](Index u, Index v) {
      return size(u) == size(v) &&
             std::equal(values.begin() + begin[u], values.begin() + end[u], values.begin() + begin[v]);
    });
  }
};

// At a vertex AB with a fixed list of right neighbors BC, B is
// already fixed by their labels. Only A can change the transfer. The
// reverse sweep varies C. Keep every old bit of the outside column
// sharing a CA equation with any of the K future candidate triples.
// This is conservative. Different arguments can still yield equal masks.
Count arguments(const Geometry& g, Count h, unsigned rows, bool to_right) {
  const int x = to_right ? 0 : 2;
  const int bit = to_right ? 1 : 0;
  const unsigned recent = g.history_window(g.subtile_position(h));
  const std::array<std::array<int, 3>, 10> offsets = {
      std::array{-1, -1, 0}, std::array{0, -1, 0}, std::array{1, -1, 0}, std::array{-1, 0, 0}, std::array{0, 0, 0},
      std::array{1, 0, 0}, std::array{-1, 1, 0}, std::array{0, 1, 0}, std::array{1, 1, 0}, std::array{0, 0, 1}};
  Count result = 0;
  for(unsigned d = 1; d <= recent; ++d) {
    const auto cell = g.cell(x, h - d);
    for(unsigned j = 0; j < rows; ++j) {
      for(int c = 0; c < 3; ++c) {
        const auto candidate = g.cell(c, h + j);
        for(auto [a, b, t] : offsets) {
          for(auto [u, v, p] : offsets) {
            if(g.shift(candidate, u - a, v - b, p - t) == cell)
              result |= Count{1} << (1 + bit + 2 * (d - 1));
          }
        }
      }
    }
  }
  return result;
}

void costs(const Neighbors& lists, const std::vector<Index>& groups, const std::vector<Count>& symbol, Count mask) {
  const Index n = groups.size();
  const auto ids = identify(n, [&](Index i) { return hash64((symbol[i] & mask) ^ hash64(groups[i])); },
                            [&](Index i, Index j) {
                              return groups[i] == groups[j] && !((symbol[i] ^ symbol[j]) & mask);
                            });
  Count classes = 0, edges = 0;
#pragma omp parallel for num_threads(workers) reduction(+ : classes, edges)
  for(Index j = 0; j < n; ++j)
    if(ids[j] == j) {
      ++classes;
      edges += lists.size(j);
    }
  std::cout << ',' << std::popcount(mask) << ',' << classes << ',' << edges;
}


void profile(Solver& s, bool to_right, bool annotate) {
  require(s.pair_gates_ready_ && s.slices_.size() > 1, "need a live pair graph");
  if(!s.can_walk_current_edges_parallel(0))
    s.build_pair_gate_indexes();

  // Equality of the recent pair, its local witness and the SET of
  // neighbor classes preserves the labelled path language by induction.
  // Equality of the neighbor sets alone permits sharing just the list.
  std::vector<Index> other;
  for(std::size_t step = 0; step < s.slices_.size(); ++step) {
    const auto pos = to_right ? s.slices_.size() - 1 - step : step;
    const auto& tree = s.slices_[pos];
    require(tree.leaf_count() && tree.leaf_count() < none, "too many leaves");
    const Index n = tree.leaf_count();
    Neighbors lists;
    if(step)
      lists.collect(s, pos, to_right, other);
    auto groups = lists.groups(n);
    std::vector<Count> symbol(n);
    recent<true>(tree, s.geometry_, [&](Count v, Count value) { symbol[v] = value; });
    other = identify(n, [&](Index i) { return hash64(symbol[i] ^ hash64(groups[i])); },
                     [&](Index i, Index j) { return groups[i] == groups[j] && symbol[i] == symbol[j]; });

    Count classes = 0, arcs = 0, sets = 0, entries = 0;
#pragma omp parallel for num_threads(workers) reduction(+ : classes, arcs, sets, entries)
    for(Index j = 0; j < n; ++j) {
      if(other[j] == j) {
        ++classes;
        arcs += lists.size(j);
      }
      if(groups[j] == j) {
        ++sets;
        entries += lists.size(j);
      }
    }
    std::cout << (to_right ? "right" : "left") << ',' << pos << ',' << n << ',' << lists.values.size() << ','
              << classes << ',' << arcs << ',' << sets << ',' << entries;
    if(annotate) {
      for(unsigned k : {1, 2, 3})
        costs(lists, groups, symbol, arguments(s.geometry_, s.height_, k, to_right));
    }
    std::cout << std::endl;
  }
}

} // namespace residual
