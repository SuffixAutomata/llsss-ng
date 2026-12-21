#pragma once

#include "row_cycle.hpp"

namespace rlife::llsss::rows {

enum class Answer { No, Yes, Defer };

template <unsigned Words>
using Domains = std::array<Mask<Words>, Order::max_period>;

// If the last input row is at offset r, its output is at r-p+jump.
// Follow that descending sequence until reaching an assigned row. In
// one turn round the phase cycle the offset falls by p*(p-k). With
// <= p-k seeds these paths never need a later seed to evaluate F.
// Precompute the paths once for each possible distance to the blank end.
// Choosing among them still depends on the live domains at each cut.
class SeedPlans {
  static constexpr int P = Order::max_period;

public:
  static constexpr int layers = 3;
  struct Path {
    std::array<std::uint8_t, P> offsets, slots;
    int count, known;
  };
  struct Plan {
    int first, count;
    std::array<Path, layers> paths;
  };

private:
  std::array<std::vector<Plan>, layers * P> plans_;

public:
  SeedPlans(const Order& order, std::size_t end) {
    if(end == std::numeric_limits<std::size_t>::max())
      return;
    const int p = order.p;
    for(int free = 0; free < layers * p; ++free) {
      auto& plans = plans_[free];
      if(free < p) {
        // There is already a fully known phase, including its blank tail.
        plans.push_back({free, 0, {}});
        continue;
      }
      const int root = (static_cast<int>(end % p) + layers * p - free) % p;
      for(int j = 0; j < p; ++j) {
        const int count = (free + p - 1 - j) / p;
        if(count > p - order.k)
          continue;
        auto& plan = plans.emplace_back();
        plan.first = j;
        plan.count = count;
        for(int a = 0; a < count; ++a) {
          auto& path = plan.paths[a];
          int r = j + a * p;
          while(r >= 0) {
            const int slot = (root + r) % p;
            path.offsets[path.count++] = static_cast<std::uint8_t>(r);
            if(r < p)
              path.slots[path.known++] = static_cast<std::uint8_t>(slot);
            r += order.jump[slot] - p;
          }
        }
      }
    }
  }

  template <class Candidates>
  const Plan* choose(int free, const Candidates& domains, int budget) const {
    int best = budget + 1;
    const Plan* use = nullptr;
    for(const auto& plan : plans_[free]) {
      int cost = 1;
      for(int a = 0; a < plan.count; ++a) {
        const auto& path = plan.paths[a];
        int choices = 128;
        for(int s = 0; s < path.known; ++s)
          choices = std::min(choices, static_cast<int>(domains[path.slots[s]].count()));
        cost *= choices * (a ? 2 + path.count : 1);
        if(cost >= best)
          break;
      }
      if(cost < best) {
        use = &plan;
        best = cost;
        if(best == 1)
          break;
      }
    }
    return use;
  }
};

// A finite remaining strip can be much cheaper to specify by its contents
// at ONE time than by guessing the next row, then its successor, etc. Each
// candidate for that one phase determines the other p-1 phases. Check the
// last evolution back to the chosen phase, including the two empty rows on
// the far side. Size and work limits here only cause deferral to the DFS.
template <class Cycle> class Ending {
  using Row = ProjectedRow<Cycle::words>;
  using Set = Mask<Cycle::words>;
  using Relation = typename Cycle::Relation;
  using Candidates = typename Cycle::Candidates;
  static constexpr int P = Order::max_period;
  static constexpr int layers = SeedPlans::layers;

  const Order& order_;
  const Relation& table_;
  const Candidates& domains_;
  const int p_, root_, free_;
  int budget_;
  const SeedPlans::Plan* plan_;
  // Negative offsets always refer to the last two physical rows. Only
  // trial() writes into the second buffer, so a failed trial cannot change
  // any of the assignments used to compute the other seeds.
  std::array<Row, (2 + layers) * P> scratch_;
  std::array<Row, (4 + layers) * P> trial_{};

  int slot(int offset) const { return (root_ + offset) % p_; }

  Answer trial() {
    if(--budget_ < 0)
      return Answer::Defer;
    auto* x = trial_.data() + 2 * P;
    const auto* t = scratch_.data() + 2 * P;
    // It suffices to reset the seed. Every other in-range value is
    // overwritten by its predecessor phase before it is read.
    for(int a = 0; a < plan_->count; ++a) {
      const int r = plan_->first + a * p_;
      x[r] = t[r];
    }
    int j = plan_->first;
    int b = slot(j);
    for(int step = 0; step < p_; ++step) {
      const int d = order_.jump[b];
      b = order_.next[b];
      for(int u = j; u < free_ + 2 * p_; u += p_) {
        const Row y = table_.evolve(x[u - 2 * p_], x[u - p_], x[u]);
        const int s = u - p_ + d;
        if(s < 0 || s >= free_ || step + 1 == p_) {
          if(y != x[s])
            return Answer::No;
        } else {
          if(y == std::numeric_limits<Row>::max() || (s < p_ && !domains_[b].contains(y)))
            return Answer::No;
          x[s] = y;
        }
      }
      j = (j + d) % p_;
    }
    return Answer::Yes;
  }

  Answer fill(int layer) {
    if(layer == plan_->count)
      return trial();
    const auto& path = plan_->paths[layer];
    auto* t = scratch_.data() + 2 * P;
    // Pull back from the assigned endpoint along this path. The other
    // two inputs of each equation are known from the prefix or earlier
    // layers. The pullback can yield a very sparse set of possible seeds.
    // The final input before the known endpoint is a nonwrapping
    // phase. Its domain already includes this inverse constraint.
    Set goals = domains_[slot(path.offsets[path.count - 1])];
    for(int s = path.count - 2; s >= 0; --s) {
      const int r = path.offsets[s];
      const Row a = t[r - 2 * p_], b = t[r - p_];
      Set seeds{};
      if constexpr(requires { table_.out(a, b); })
        goals &= table_.out(a, b);
      if(goals.each([&](unsigned y) {
        if constexpr(requires { table_.direct(a, b, y); })
          if(!table_.direct(a, b, y))
            return false;
        if constexpr(Cycle::words > 512)
          table_.enumerate(a, b, y, [&](Row x) { seeds.set(x); });
        else
          seeds |= table_.inverse(a, b, y);
        return --budget_ < 0;
      }))
        return Answer::Defer;
      if(r < p_)
        seeds &= static_cast<Set>(domains_[slot(r)]);
      if(seeds.empty())
        return Answer::No;
      goals = seeds;
    }
    Answer status = Answer::No;
    goals.each([&](unsigned x) {
      if(layer + 1 == plan_->count && table_.evolve(x, 0, 0) != 0)
        return false;
      if(--budget_ < 0) {
        status = Answer::Defer;
        return true;
      }
      t[path.offsets[0]] = static_cast<Row>(x);
      for(int j = 0; j + 1 < path.count; ++j) {
        const int r = path.offsets[j];
        t[path.offsets[j + 1]] = table_.evolve(t[r - 2 * p_], t[r - p_], t[r]);
      }
      status = fill(layer + 1);
      return status != Answer::No;
    });
    return status;
  }

public:
  Ending(const Order& order, const Relation& table, const Candidates& domains, int root, int free, int budget,
         const SeedPlans& plans)
    : order_(order), table_(table), domains_(domains), p_(order.p), root_(root), free_(free), budget_(budget),
      plan_(plans.choose(free, domains, budget)) {}

  Answer solve(const Row* t) {
    if(!plan_)
      return Answer::Defer;
    std::copy_n(t - 2 * p_, 2 * p_, scratch_.data() + 2 * P - 2 * p_);
    std::copy_n(t - 2 * p_, 2 * p_, trial_.data() + 2 * P - 2 * p_);
    return fill(0);
  }

  const Row* result() const { return trial_.data() + 2 * P; }
};
} // namespace rlife::llsss::rows
