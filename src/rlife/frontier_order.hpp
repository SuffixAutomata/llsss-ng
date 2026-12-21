#pragma once

#include "row_support.hpp"

namespace rlife::llsss::rows {

// A cut inside one period is specified by the set of already chosen
// offsets. For phase i its first unknown is r[i] = i or i+p. The jump
// from i to j goes to r[j] or r[j]+p. In the latter case call it a
// wrap. Only nonwrapping phases have an independent inverse constraint
// and hence an explicit list. A run of two wraps hides two variables.
class CutOrders {
  static constexpr int P = Order::max_period;

  struct Cut {
    int first[P]{};
    int wraps = 0;
    bool valid = false;
  };
  int p, k;
  std::array<Cut, 1<<P> cuts{};
  // moves[n][m] contains only choices that can reach the contiguous
  // prefix of length n. A probe may have a shorter last period.
  unsigned moves[P+1][1<<P]{};

  int prev(int i) const { return (i+p-k)%p; }
  int next(int i) const { return (i+k)%p; }

public:
  explicit CutOrders(const Order& order) : p(order.p), k(order.k) {
    for(int mask = 0; mask < (1<<p); ++mask) {
      auto& cut = cuts[mask];
      for(int i = 0; i < p; ++i)
        cut.first[i] = i + p*((mask>>i)&1);
      cut.valid = true;
      for(int i = 0; i < p; ++i) {
        const int d = cut.first[i] + k - cut.first[next(i)];
        if(d == p)
          cut.wraps |= 1<<i;
        else if(d != 0)
          cut.valid = false;
      }
      for(int i = 0; i < p; ++i) {
        const int run = (1<<i) | (1<<next(i)) | (1<<prev(i));
        if((cut.wraps & run) == run)
          cut.valid = false;
      }
    }
    for(int n = 1; n <= p; ++n) {
      const int full = (1<<n)-1;
      for(int m = full-1; m >= 0; --m) {
        if(!cuts[m].valid)
          continue;
        for(int i = 0; i < n; ++i) {
          const auto bit = 1<<i;
          if(!(m & bit) && ((m|bit) == full || moves[n][m|bit]))
            moves[n][m] |= bit;
        }
      }
    }
  }

  unsigned allowed(int length, int mask) const { return moves[length][mask]; }

  template <class State>
  int choose(const State& state, int root, int length, int mask) const {
    auto choices = allowed(length, mask);
    int pick = std::countr_zero(choices);
    if(!std::has_single_bit(choices)) {
      auto best = state.lists[(root+pick)%p]->size();
      // Prefer closing a gap. Creating one can require the composition
      // of three links, so demand a real reduction in the branch count.
      while((choices &= choices-1)) {
        const int i = std::countr_zero(choices);
        const auto count = state.lists[(root+i)%p]->size();
        if(2*count <= best) {
          best = count;
          pick = i;
        }
      }
    }
    return pick;
  }

  // The already known rows are at offsets r[i]-2p and r[i]-p.
  // After fixing x, its implicit predecessor has a known output x and
  // becomes explicit. The new unknown below x takes its place. Rebuild
  // that one list and pass support forward only while domains shrink.
  template <class Table, class State, class Row>
  bool extend(const Table& table, Row* t, int root, int mask, int pick, Row x, const State& at, State& child) const {
    const auto& old = cuts[mask];
    const auto& cut = cuts[mask | (1<<pick)];
    auto slot = [&](int i) { return (root+i)%p; };
    const int from = prev(pick);
    const int before = prev(from);
    const bool two = old.wraps & (1<<before);
    const int source = two ? prev(before) : before;
    const int j = old.first[from];
    const Row mid = t[old.first[source]-p];
    const auto& xs = *at.lists[slot(source)];
    auto& ys = child.storage[slot(from)];
    ys.clear();
    if(!two) {
      table.materialize(mid, xs, t[j-2*p], t[j-p], x, [&](Row y) { ys.push_back(y); });
    } else {
      const int v = old.first[before];
      // A predecessor of x must itself be in the image of the
      // intermediate phase. The far source supplies its lower row.
      auto append = [&](Row y) {
        if(std::ranges::any_of(xs, [&](Row u) { return table.through(mid, u, t[v-2*p], t[v-p], y); }))
          ys.push_back(y);
      };
      if constexpr(std::is_same_v<Row, WideRow>) {
        auto& candidates = child.temp;
        candidates.clear();
        table.materialize(t[v-2*p], {t+v-p, 1}, t[j-2*p], t[j-p], x, [&](Row y) { candidates.push_back(y); });
        const bool swept = table.sweep(mid, xs, candidates, ys, 0, [&](auto& image) {
          table.map_image(image, t[v-2*p], t[v-p]);
        });
        if(!swept)
          std::ranges::for_each(candidates, append);
      } else {
        table.enumerate(t[j-2*p], t[j-p], x, append);
      }
    }
    if(ys.empty())
      return false;
    t[pick] = x;
    child.reset();
    child.lists = at.lists;
    child.lists[slot(pick)] = nullptr;
    child.lists[slot(from)] = &ys;

    for(int i = from;;) {
      const int a = next(i), b = next(a);
      const int hidden = !(cut.wraps & (1<<a)) ? 0 : (cut.wraps & (1<<b)) ? 2 : 1;
      const int dest = slot(!hidden ? a : hidden == 1 ? b : next(b));
      const auto& src = *child.lists[slot(i)];
      const auto& out = *child.lists[dest];
      auto& kept = child.temp;
      kept.clear();
      const auto m = t[cut.first[i]-p];
      const int u = cut.first[a], v = cut.first[b];
      bool swept = false;
      if constexpr(std::is_same_v<Row, WideRow>)
        swept = table.sweep(m, src, out, kept, 0, [&](auto& image) {
          if(hidden)
            table.map_image(image, t[u-2*p], t[u-p]);
          if(hidden == 2)
            table.map_image(image, t[v-2*p], t[v-p]);
        });
      auto append = [&](Row z) {
        auto through = [&](Row w) {
          return std::ranges::any_of(src, [&](Row q) { return table.through(m, q, t[u-2*p], t[u-p], w); });
        };
        bool hit;
        if(!hidden)
          hit = std::ranges::any_of(src, [&](Row q) { return table.direct(m, q, z); });
        else if(hidden == 1)
          hit = through(z);
        else
          hit = table.triple(m, src, t[u-2*p], t[u-p], t[v-2*p], t[v-p], z);
        if(hit)
          kept.push_back(z);
      };
      if(!swept)
        std::ranges::for_each(out, append);
      if(kept.empty())
        return false;
      if(kept.size() == out.size())
        return true;
      child.storage[dest].swap(kept);
      child.lists[dest] = &child.storage[dest];
      i = (dest+p-root)%p;
    }
  }
};

} // namespace rlife::llsss::rows
