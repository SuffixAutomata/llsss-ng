#pragma once

#include "row_ending.hpp"
#include "row_projection.hpp"

namespace rlife::llsss::rows {

template <unsigned Words> class DenseCycle {
  using Set = Mask<Words>;
  using Ring = Domains<Words>;
  struct Pair {
    Row row;
    Set below;
  };
  using Pairs = std::vector<Pair>;
  const Order& order_;
  const int p_;

public:
  using Relation = Table<Words>;
  using Candidates = Ring;
  static constexpr unsigned words = Words;
  const Relation table;

  // An incoming pair list lives until the next physical time phase
  // reaches the cut. For k > 1 this may be several DFS levels later.
  // Each frame owns just the list it computed. Jobs take their own
  // copies of the pending lists so the sender can backtrack freely.
  struct State {
    static constexpr int offset = 0;
    Ring ring;
    std::array<const Pairs*, Order::max_period> incoming{};
    Pairs generated;
  };
  struct Payload {
    Ring ring;
    std::array<Pairs, Order::max_period> incoming;
  };

private:
  const Set all_;

public:
  DenseCycle(const Order& order, const RuleTable& rule, EdgeMode edge, unsigned bits, bool bounded)
      : order_(order), p_(order.p), table(rule, edge, bits, bounded), all_(table.all()) {}

  // The carried lower-row lists use chronological order.
  static void prioritize(State&, int, std::size_t, std::size_t, int) {}
  static Row take(State& at, int root) { return at.ring[root].take(); }
  static bool pending(const State& at, int root) { return !at.ring[root].empty(); }
  Payload release(State& at, int root) const {
    Payload out{at.ring, {}};
    for(int i = 0; i < p_; ++i)
      if(at.incoming[i])
        out.incoming[i] = *at.incoming[i];
    at.ring[root] = {};
    return out;
  }
  void load(State& at, const Payload& data) const {
    at.ring = data.ring;
    for(int i = 0; i < p_; ++i)
      at.incoming[i] = data.incoming[i].empty() ? nullptr : &data.incoming[i];
  }
  static const Ring& domains(const State& at) { return at.ring; }

  // At the cut t, write A_j=t[j-2p], B_j=t[j-p], X_j=t[j] for
  // 0<=j<p. X is unknown. The target lies d=jump[slot] past the
  // center. When j+d<p we know F(A_j,B_j,X_j)=B_{j+d}, and
  // X_{j+d} must belong to out(B_j,X_j). Otherwise we have the
  // deterministic link F(A_j,B_j,X_j)=X_{j+d-p}. Follow these
  // links around physical time, removing unsupported values.
  bool propagate(const Row* t, int root, Ring& ring, std::size_t free, bool initial, int resume = -1) const {
    const int last = (root + p_ - 1) % p_;
    int j = resume < 0 ? p_ - 1 - order_.back[last] : resume;
    int b = (root + j) % p_;
    for(int step = resume < 0 ? 1 : 3;; ++step) {
      const int to = order_.next[b], raw = j + order_.jump[b];
      const auto& x = ring[b];
      auto& domain = ring[to];
      Set y{};
      if(raw < p_) {
        const auto end = ending_class(order_, j, b, free);
        x.each([&](unsigned v) {
          y |= table.out(t[j - p_], v, end);
          return false;
        });
        y &= domain;
      } else if(x.count() > domain.count()) {
        domain.each([&](unsigned v) {
          if(!(x & table.inverse(t[j - 2 * p_], t[j - p_], v)).empty())
            y.set(v);
          return false;
        });
      } else {
        x.each([&](unsigned v) {
          auto z = table.evolve(t[j - 2 * p_], t[j - p_], v);
          if(z != invalid)
            y.set(z);
          return false;
        });
        y &= domain;
      }
      if(y.empty())
        return false;
      const bool unchanged = y == domain;
      domain = y;
      // Rolling changes just the two links touching the new unknown.
      // Start at its incoming link. Further transfers can only remove
      // values if their input changed.
      if(unchanged && step >= (initial ? p_ : 2))
        return true;
      j = raw < p_ ? raw : raw - p_;
      b = to;
    }
  }

  bool begin(const Row* t, Payload& data, std::size_t free) const {
    auto& ring = data.ring;
    for(int j = 0; j < p_; ++j) {
      auto& domain = ring[j];
      domain = j + order_.jump[j] < p_ ? table.inverse(0, 0, 0) : all_;
      if(static_cast<unsigned>(j) >= free)
        domain &= Set{{1}};
      if(domain.empty())
        return false;
    }
    return propagate(t, 0, ring, free, true);
  }

  bool extend(Row* t, int root, std::size_t free, const State& at, State& child, Row x) const {
    if constexpr(Words <= 16) {
      if(p_ >= 7 && (Words <= 8 || order_.k == 1) && free > 4U * p_)
        return advance<false>(t, root, free, at, child, x);
      if constexpr(Words <= 8)
        if(p_ >= 7 && free > 2U * p_)
          return advance<true>(t, root, free, at, child, x);
    }
    const auto& ring = at.ring;
    auto& next = child.ring;
    child.incoming = {};
    // x is the new known output of the preceding time phase. Its
    // predecessor is now subject to one additional inverse constraint.
    const int j = p_ - order_.back[root];
    const int from = (root + j) % p_;
    const Set pre = ring[from] & table.inverse(t[j - 2 * p_], t[j - p_], x);
    if(pre.empty())
      return false;
    std::copy_n(ring.begin(), p_, next.begin());
    next[from] = pre;
    next[root] = free <= static_cast<unsigned>(p_) ? Set{{1}} : all_;
    t[0] = x;
    return propagate(t + 1, (root + 1) % p_, next, free - 1, false);
  }

private:
  // With two full blocks of free rows, join the changed links before
  // copying the other domains. Fix x and call the rows in its preceding
  // and following time phases M and Y. U is directly below x. The
  // necessary equations are
  //
  //      F(A_j,B_j,M) = x       F(B_j,M,N) = U       F(B_0,x,U) = Y.
  //
  // When a nonwrapping phase Z precedes M, it also gives information
  // about the possible N below M. With Q directly below Z, require
  //
  //      F(B_q,Z,Q) = M         N in out(Z,Q).
  //
  // A surviving (M,N) will be the (Z,Q) for the next time phase.
  // Remember the possible N for each M until that join. A whole
  // matrix per phase is unnecessary. Only rows still in play occur.
  // X, M, Z and the rows immediately below them are still free.
  // Near the end impose the blank constraints also on the unknown
  // rows below U, N and Q. For N = F(Z,Q,...) the center is Q,
  // one physical row farther down than Z.
  template <bool near>
  bool advance(Row* t, int root, std::size_t free, const State& at, State& child, Row x) const {
    const auto& ring = at.ring;
    auto& next = child.ring;
    const int to = order_.next[root];
    const auto top = t[-p_];
    const auto end_y = near ? ending_class(order_, 0, root, free) : 0;
    const auto ys = ring[to] & table.out(top, x, end_y);
    if(ys.empty())
      return false;
    const int j = p_ - order_.back[root], from = (root + j) % p_;
    const auto mid = t[j - p_];
    const auto ms = ring[from] & table.inverse(t[j - 2 * p_], mid, x);
    if(ms.empty())
      return false;

    Set kept_m{}, us{}, kept_y{};
    const int q = j - order_.back[from];
    const auto end_u = near ? ending_class(order_, j, from, free) : 0;
    child.incoming = at.incoming;
    child.incoming[root] = nullptr;
    child.incoming[to] = nullptr;
    if(q > 0) {
      const int older = (root + q) % p_;
      const auto end_n = near ? ending_class(order_, q + p_, older, free) : 0;
      const auto* pairs = at.incoming[root];
      child.generated.clear();
      child.incoming[to] = &child.generated;
      Set allowed{};
      ys.each([&](unsigned y) {
        allowed |= table.inverse(top, x, y);
        return false;
      });
      ms.each([&](unsigned m) {
        const auto targets = allowed & table.out(mid, m, end_u);
        if(targets.empty())
          return false;
        Set ns{};
        // Both lists are in increasing row order. Propagation between
        // the two cuts may have removed some rows from the domain.
        std::size_t cursor = 0;
        ring[older].each([&](unsigned z) {
          auto qs = table.inverse(t[q - p_], z, m);
          if(pairs) {
            while(cursor < pairs->size() && (*pairs)[cursor].row < z)
              ++cursor;
            if(cursor < pairs->size() && (*pairs)[cursor].row == z)
              qs &= (*pairs)[cursor++].below;
          }
          qs.each([&](unsigned lower) {
            ns |= table.out(z, lower, end_n);
            return false;
          });
          return false;
        });
        Set kept_n{};
        targets.each([&](unsigned u) {
          const auto options = ns & table.inverse(mid, m, u);
          if(!options.empty()) {
            us.set(u);
            kept_n |= options;
          }
          return false;
        });
        if(!kept_n.empty()) {
          kept_m.set(m);
          child.generated.push_back({static_cast<Row>(m), kept_n});
        }
        return false;
      });
      if(us.empty())
        return false;
      if(ys.count() == 1) {
        kept_y = ys;
      } else {
        // Each U came from the inverse image of ys, so its output
        // here is a valid member of that set.
        us.each([&](unsigned u) {
          kept_y.set(table.evolve(top, x, u));
          return false;
        });
      }
    } else {
      // The extra predecessor crosses the cut. Use the ordinary pair
      // of links, with N unconstrained.
      kept_m = ms;
      ms.each([&](unsigned m) {
        us |= table.out(mid, m, end_u);
        return false;
      });
      ys.each([&](unsigned y) {
        if(!(us & table.inverse(top, x, y)).empty())
          kept_y.set(y);
        return false;
      });
      if(kept_y.empty())
        return false;
    }
    t[0] = x;
    std::copy_n(ring.begin(), p_, next.begin());
    next[from] = kept_m;
    next[root] = us;
    next[to] = kept_y;
    if(kept_y == ring[to])
      return true;
    return propagate(t + 1, (root + 1) % p_, next, free - 1, false, order_.jump[root] - 1);
  }
};

// If two consecutive time jumps always sum to less than p, each
// deterministic (wrapping) link is preceded by a nonwrapping link.
// Its input Y has no independent inverse constraint. Keep only the
// p-k lists with such constraints and project out every intervening Y.
inline bool projectable(const Order& order) {
  for(int j = 0; j < order.p; ++j)
    if(order.jump[j] + order.back[j] >= order.p)
      return false;
  return true;
}

template <unsigned Words> class ProjectedCycle {
  using Values = std::vector<Row>;
  const Order& order_;
  const int p_;
  const bool adjacent_, conditional_;

  // For 3c/8, one omitted row V can be reconstructed separately for
  // each possible Z. This only depends on the parent. Cache requested
  // lists as siblings are tried. Nothing here is needed to resume a job.
  struct Predecessors {
    Word ready = 0;
    std::vector<Values> by_z;
  };

public:
  using Relation = Projection<Words>;
  using Payload = std::array<Values, Order::max_period>;
  static constexpr unsigned words = Words;
  const Relation table;

  // Retain unchanged lists by reference to an ancestor (or to the job).
  // Frames in the live DFS stack must therefore have stable addresses.
  struct State {
    std::array<const Values*, Order::max_period> lists{};
    Payload storage;
    Values temp;
    mutable Predecessors predecessors;
    std::size_t position = 0;
    // Relative to the number of assigned rows. +1 chooses the next
    // row first. At the following cut, -1 fills the one remaining gap.
    int offset = 0;
  };

  ProjectedCycle(const Order& order, const RuleTable& rule, EdgeMode edge, unsigned bits, bool bounded)
      : order_(order), p_(order.p), adjacent_(order.tile == 1 && order.k >= 2 && 1 + 2 * order.k < p_),
        conditional_(p_ == 8 && order.k == 3), table(rule, edge, bits, bounded) {}

  // For constant jump k, row 1 can go first if its incoming link
  // wraps (k >= 2) and the next two do not (1+2k < p). This preserves
  // the isolated wraps required for projection. Keep period boundaries,
  // the first activity, reflection and checks for a blank end in order.
  void prioritize(State& at, int root, std::size_t h, std::size_t free, int zeros) const {
    if(adjacent_ && root + 1 < p_ && h >= 3U * p_ && free > 4U * p_ && zeros < 2 * p_ - 2 &&
       (!conditional_ || at.lists[(root + 2) % p_]->size() > 64) &&
       at.lists[root]->size() >= 2 * at.lists[root + 1]->size())
      at.offset = 1;
  }

  static Row take(State& at, int root) {
    const auto& items = *at.lists[root + at.offset];
    return at.position == items.size() ? invalid : items[at.position++];
  }
  static bool pending(const State& at, int root) { return at.position < at.lists[root + at.offset]->size(); }

  Payload release(State& at, int root) const {
    // Only donate from contiguous prefixes. The receiving job may
    // choose in either order as long as the selected list is restricted
    // to its untried values.
    root += at.offset;
    Payload out;
    for(int i = 0; i < p_; ++i) {
      if(const auto* src = at.lists[i])
        out[i].assign(src->begin() + (i == root ? at.position : 0), src->end());
    }
    at.position = at.lists[root]->size();
    return out;
  }

  void load(State& at, const Payload& data) const {
    for(int i = 0; i < p_; ++i)
      at.lists[i] = data[i].empty() ? nullptr : &data[i];
    at.position = 0;
    at.offset = 0;
    at.predecessors.ready = 0;
  }

  // The lists in a projected cycle are sorted. Choosing a seed phase
  // only needs sizes. Materialize a full mask just for a selected path.
  // A projected-out row is initially unrestricted. The trial checks its
  // actual value against the complete evolution equations.
  struct View {
    const Values* list;
    unsigned count() const { return list ? static_cast<unsigned>(list->size()) : Words * 64; }
    bool contains(Row r) const { return !list || std::binary_search(list->begin(), list->end(), r); }

    operator Mask<Words>() const {
      Mask<Words> out{};
      if(list) {
        for(auto v : *list)
          out.set(v);
      } else {
        for(auto& word : out.bits)
          word = ~Word{0};
      }
      return out;
    }
  };
  using Candidates = std::array<View, Order::max_period>;
  Candidates domains(const State& at) const {
    Candidates out{};
    for(int i = 0; i < p_; ++i)
      out[i].list = at.lists[i];
    return out;
  }

  bool begin(const Row* t, Payload& data, std::size_t free) const {
    State initial;
    const auto allowed = table.inverse(0, 0, 0);
    for(int j = 0; j < p_; ++j) {
      if(j + order_.jump[j] >= p_)
        continue;
      auto& list = initial.storage[j];
      if(static_cast<unsigned>(j) >= free) {
        list.push_back(0);
      } else {
        allowed.each([&](unsigned v) {
          list.push_back(static_cast<Row>(v));
          return false;
        });
      }
      initial.lists[j] = &list;
    }
    if(!propagate(t, 0, initial, free, true, p_ - 1 - order_.back[p_ - 1]))
      return false;
    data = std::move(initial.storage);
    return true;
  }

  bool extend(Row* t, int root, std::size_t free, const State& at, State& child, Row x) const {
    // Choosing x also fixes the first two inputs of the equation in
    // the following time phase. If it supports no row there we can
    // skip expanding the incoming link entirely.
    const int pick = root + at.offset;
    const auto& successors = *at.lists[order_.next[pick]];
    const auto end = ending_class(order_, at.offset, pick, free);
    if(!std::ranges::any_of(successors, [&](Row y) { return table.direct(t[at.offset - p_], x, y, end); }))
      return false;
    // The previous time phase Y, at offset j, now has known output x.
    // The phase before that one is represented explicitly at offset u.
    const int j = p_ + at.offset - order_.back[pick], from = (root + j) % p_;
    const int u = j - order_.back[from];
    const int source = (root + u) % p_;
    auto& ys = child.storage[from];
    ys.clear();
    table.materialize(t[u - p_], *at.lists[source], t[j - 2 * p_], t[j - p_], x, [&](Row y) {
      if(!y || static_cast<unsigned>(j) < free)
        ys.push_back(y);
    }, ending_class(order_, u, source, free));
    if(ys.empty())
      return false;
    child.lists = at.lists;
    child.lists[pick] = nullptr;
    child.lists[from] = &ys;
    child.position = 0;
    child.predecessors.ready = 0;
    t[at.offset] = x;
    child.offset = at.offset > 0 ? -1 : 0;
    if(child.offset < 0)
      return propagate(t, root, child, free, false, j);
    const int next = (root + 1) % p_;
    if(!propagate(t + 1, next, child, free - 1, false, j - 1))
      return false;
    if(conditional_ && !at.offset && at.lists[source]->size() <= 64 && ys.size() <= 128) {
      const auto size = ys.size();
      if(!condition(t, root, at, child, ys))
        return false;
      // The narrowed list can no longer vouch for all the values
      // reached in the first pass. Start at its outgoing link again.
      if(ys.size() != size)
        return propagate(t + 1, next, child, free - 1, false, j - 1);
    }
    return true;
  }

private:
  // At 3c/8 the last part of the time cycle, with the newly assigned
  // x at offset zero, is
  //
  //               W(4) -> V(7) -> Z(2) -> M(5) -> x(0) -> Y(3).
  //                               Q(10)   N(13)   U(8)
  //
  // The lower row Q used to produce M must itself be an image of V,
  // and the same V must produce Z. On small products also require a
  // common N connecting Q to a U that produces Y. These are necessary
  // physical equations. All three lower rows are quantified locally.
  bool condition(const Row* t, int root, const State& parent, State& child, Values& ms) const {
    const int source = (root + 2) % 8;
    const auto& zs = *parent.lists[source];
    const auto& current = *child.lists[source];
    const auto& ws = *parent.lists[(root + 4) % 8];
    const auto& ys = *child.lists[(root + 3) % 8];
    auto& cache = parent.predecessors;
    auto& qs = child.temp;
    const bool trim = zs.size() * ms.size() <= 128;
    const bool deeper = zs.size() * ms.size() * ys.size() <= 128;
    Word reached = 0;

    auto supports = [&](unsigned i, Row m) {
      const Row z = zs[i];
      if(zs.size() > 1 && !table.direct(t[-6], z, m))
        return false;
      const Word bit = Word{1} << i;
      if(!(cache.ready & bit)) {
        if(cache.by_z.size() < zs.size())
          cache.by_z.resize(zs.size());
        auto& vs = cache.by_z[i];
        vs.clear();
        table.materialize(t[-4], ws, t[-9], t[-1], z, [&](Row v) { vs.push_back(v); });
        cache.ready |= bit;
      }
      const auto& vs = cache.by_z[i];
      if(!deeper)
        return std::ranges::any_of(vs, [&](Row v) { return table.through(t[-1], v, t[-6], z, m); });
      qs.clear();
      table.materialize(t[-1], vs, t[-6], z, m, [&](Row q) { qs.push_back(q); });
      if(qs.empty())
        return false;
      for(auto y : ys) {
        bool hit = false;
        table.materialize(t[-3], {&m, 1}, t[-8], t[0], y, [&](Row u) {
          if(!hit)
            hit = std::ranges::any_of(qs, [&](Row q) { return table.through(z, q, t[-3], m, u); });
        });
        if(hit)
          return true;
      }
      return false;
    };

    // The first pass may already have reduced Z. Index the cache by
    // the parent's sorted list but take support only from current Zs.
    Word active = ~Word{0} >> (64 - zs.size());
    if(&zs != &current) {
      active = 0;
      for(auto z : current)
        active |= Word{1} << (std::lower_bound(zs.begin(), zs.end(), z) - zs.begin());
    }
    std::erase_if(ms, [&](Row m) {
      bool found = false;
      for(auto bits = active; bits; bits &= bits - 1) {
        const unsigned i = std::countr_zero(bits);
        if(supports(i, m)) {
          if(!trim)
            return false;
          found = true;
          reached |= Word{1} << i;
        }
      }
      return !found;
    });
    if(ms.empty())
      return false;
    if(trim && reached != active) {
      // Every retained M has a supporting Z among these values. Only
      // M can be affected by shrinking Z, so this needs no extra pass.
      auto& list = child.storage[source];
      list.clear();
      for(; reached; reached &= reached - 1)
        list.push_back(zs[std::countr_zero(reached)]);
      child.lists[source] = &list;
    }
    return true;
  }

  bool propagate(const Row* t, int root, State& state, std::size_t free, bool initial, int first) const {
    int j = first;
    int i = (root + j) % p_;
    for(int step = 1;; ++step) {
      const int h = j + order_.jump[i], via = order_.next[i];
      const int s = h + order_.jump[via];
      // After assigning row 1 first, the newly explicit row at
      // 1+p-k goes through 1+p. Its own incoming link is now direct.
      const bool project = s >= p_ && !(state.offset < 0 && h == first);
      const int to = project ? order_.next[via] : via;
      const auto& xs = *state.lists[i];
      const auto& dest = *state.lists[to];
      auto& kept = state.temp;
      kept.clear();
      const Row mid = t[j - p_];
      const auto end = ending_class(order_, j, i, free);
      if(!project) {
        for(auto y : dest)
          if(std::ranges::any_of(xs, [&](Row x) { return table.direct(mid, x, y, end); }))
            kept.push_back(y);
      } else {
        const Row a = t[h - 2 * p_], b = t[h - p_];
        if(static_cast<unsigned>(h) >= free) {
          const auto z = table.evolve(a, b, 0);
          if(std::binary_search(dest.begin(), dest.end(), z) &&
             std::ranges::any_of(xs, [&](Row x) { return table.direct(mid, x, 0, end); }))
            kept.push_back(z);
        } else if(!initial && step == 1 && xs.size() > 1 && dest.size() <= 8) {
          // Only the first list belongs to this frame unconditionally.
          // For a small target, test both directions in one pass. Keep
          // all supported target values and remove sources that cannot
          // reach any of them. Later lists can belong to ancestors.
          unsigned matched = 0;
          std::erase_if(state.storage[i], [&](Row x) {
            unsigned hits = 0;
            for(unsigned k = 0; k < dest.size(); ++k)
              if(table.through(mid, x, a, b, dest[k], end))
                hits |= 1U << k;
            matched |= hits;
            return !hits;
          });
          for(; matched; matched &= matched - 1)
            kept.push_back(dest[std::countr_zero(matched)]);
        } else {
          for(auto z : dest) {
            if(step == 1 && xs.size() > 1 && !table.direct(a, b, z))
              continue;
            if(std::ranges::any_of(xs, [&](Row x) { return table.through(mid, x, a, b, z, end); }))
              kept.push_back(z);
          }
        }
      }
      if(kept.empty())
        return false;
      if(dest.size() == kept.size()) {
        if(!initial || step >= p_ - order_.k)
          return true;
      } else {
        state.storage[to].swap(kept);
        state.lists[to] = &state.storage[to];
      }
      i = to;
      j = project ? s - p_ : h;
    }
  }
};

} // namespace rlife::llsss::rows
