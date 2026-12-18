// Differential check of projected row search at 10..15 independent bits.
// Independent local oracle: no segment splitting, no implicit transfers,
// no inherited constraints. Rebuild the full-row domains from the last
// two known rows in each phase. Check a sample of real search cuts.
#include "rlife/row_support.hpp"

#include <bitset>
#include <iostream>
#include <numeric>
#include <random>

namespace {
using namespace rlife::llsss;

#ifndef WIDTH
#define WIDTH 12
#endif
#ifndef PERIOD
#define PERIOD 8
#endif
#ifndef JUMP
#define JUMP 3
#endif
constexpr unsigned width = WIDTH, n = 1U << width, period = PERIOD, jump = JUMP;
static_assert((period == 7 || period == 8) && jump > 0 && 2 * jump < period && std::gcd(period, jump) == 1);
#ifdef HIGHLIFE
constexpr bool highlife = true;
#else
constexpr bool highlife = false;
#endif
static_assert(width >= 10 && width <= 15);
using Bits = std::bitset<n>;
using List = std::vector<std::uint16_t>;
using Cycle = rows::ProjectedCycle<n / 64>;
using Word = std::uint64_t;

// Pack a sum of nine cells in a nibble, including the center. The next
// cell is alive at exactly 3, or at 4 if the center was alive. Include
// both blank margins when testing for births outside the strip.
struct Life {
  static constexpr Word step = 0x1111111111111111ULL;
  std::array<Word, n> sums{}, alive{};
  Word outside = width == 15 ? 0 : (Word{1} << (4 * (width + 1)));
  explicit Life(EdgeMode edge) {
    if(edge == EdgeMode::Background)
      outside |= 1;
    for(unsigned r = 0; r < n; ++r) {
      for(unsigned x = 0; x < width; ++x)
        if((r >> x) & 1)
          alive[r] |= Word{1} << (4 * (x + 1));
      sums[r] = alive[r] * 17 + (alive[r] >> 4);
      if(edge == EdgeMode::Odd && (r & 2))
        sums[r] += 16;
      if(edge == EdgeMode::Even && (r & 1))
        sums[r] += 16;
    }
  }
  static Word equal(Word t, unsigned value) {
    t ^= step * value;
    return ~(t | (t >> 1) | (t >> 2) | (t >> 3)) & step;
  }
  unsigned evolve(unsigned a, unsigned b, unsigned c) const {
    const auto t = sums[a] + sums[b] + sums[c];
    auto y = equal(t, 3) | (alive[b] & equal(t, 4));
    if constexpr(highlife)
      y |= equal(t, 6) & ~alive[b];
    // At 15 bits the right exterior lies just beyond the packed
    // word. Its only possible neighbors are the last three strip bits.
    if constexpr(width == 15)
      if(a & b & c & (1U << (width - 1)))
        return n;
    if(y & outside)
      return n;
#if defined(__BMI2__)
    return _pext_u64(y >> 4, step) & (n - 1);
#else
    unsigned out = 0;
    for(unsigned j = 0; j < width; ++j)
      out |= ((y >> (4 * (j + 1))) & 1) << j;
    return out;
#endif
  }
};

// Cache only literal functions of two or three concrete rows. A finite
// direct-mapped cache keeps the memory cost independent of sample size.
struct Oracle {
  struct Images {
    unsigned pair = ~0U;
    Bits values;
  };
  struct Preimages {
    Word key = ~Word{0};
    List values;
  };
  const Life life;
  static constexpr unsigned capacity = 1U << 16;
  std::vector<Images> images;
  std::vector<Preimages> preimages;
  const List all;
  static List universe() {
    List rows(n);
    std::iota(rows.begin(), rows.end(), 0);
    return rows;
  }
  explicit Oracle(EdgeMode edge) : life(edge), images(capacity), preimages(capacity), all(universe()) {}

  const Bits& outputs(unsigned a, unsigned b) {
    const auto key = a * n + b;
    auto& slot = images[(key * 2654435761U) >> 16];
    if(key != slot.pair) {
      slot.pair = key;
      slot.values.reset();
      for(unsigned c = 0; c < n; ++c) {
        const auto y = life.evolve(a, b, c);
        if(y < n)
          slot.values.set(y);
      }
    }
    return slot.values;
  }

  const List& inputs(unsigned a, unsigned b, unsigned y) {
    const auto key = (Word{a} * n + b) * n + y;
    auto& slot = preimages[(key * 0x9e3779b97f4a7c15ULL) >> 48];
    if(key != slot.key) {
      slot.key = key;
      slot.values.clear();
      for(unsigned c = 0; c < n; ++c)
        if(life.evolve(a, b, c) == y)
          slot.values.push_back(c);
    }
    return slot.values;
  }

  using Domains = std::array<List, period>;
  struct Cut {
    // Index of the first unknown of each phase relative to the base.
    std::array<int, period> offset{};
    explicit Cut(bool later) {
      for(unsigned i = 0; i < period; ++i)
        offset[i] = i + ((later && i == 1) ? period : 0);
    }
    bool fixed(unsigned i) const {
      // Does the equation with this last input have a known target?
      return offset[i] + int(jump) - int(period) < offset[(i + jump) % period];
    }
  };

  // At a wrap j -> k, v determines z. A row q below z must be
  // obtainable from v, and (B_k, z, q) must produce a successor m.
  // Use whole triples to prune the three domains in both directions.
  bool triples(const std::uint16_t* t, const Cut& cut, Domains& domains, bool& changed) {
    for(unsigned j = 0; j < period; ++j) {
      if(cut.fixed(j))
        continue;
      const unsigned k = (j + jump) % period, l = (k + jump) % period;
      if(!cut.fixed(k))
        throw std::logic_error("adjacent wraps");
      const auto* r = t + cut.offset[j];
      const auto* s = t + cut.offset[k];
      Bits zs, ms, target;
      for(auto m : domains[l])
        target.set(m);
      auto left = domains[l].size();
      if(std::erase_if(domains[j], [&](auto v) {
        const auto z = life.evolve(r[-2 * int(period)], r[-int(period)], v);
        if(z >= n || !std::binary_search(domains[k].begin(), domains[k].end(), z))
          return true;
        const auto& possible = outputs(r[-int(period)], v);
        bool ok = false;
        auto record = [&](unsigned m) {
          ok = true;
          if(!ms.test(m)) {
            ms.set(m);
            --left;
          }
        };
        // Enumerate from the smaller side when convenient.
        if(domains[l].size() <= 12) {
          for(auto m : domains[l]) {
            if(ok && ms.test(m))
              continue;
            const auto& qs = inputs(s[-int(period)], z, m);
            if(std::ranges::any_of(qs, [&](auto q) { return possible.test(q); })) {
              record(m);
              if(!left)
                break;
            }
          }
        } else {
          for(unsigned q = 0; q < n; ++q) {
            if(!possible.test(q))
              continue;
            const auto m = life.evolve(s[-int(period)], z, q);
            if(m < n && target.test(m)) {
              record(m);
              if(!left)
                break;
            }
          }
        }
        if(ok)
          zs.set(z);
        return !ok;
      }))
        changed = true;
      if(std::erase_if(domains[k], [&](auto z) { return !zs.test(z); }))
        changed = true;
      if(std::erase_if(domains[l], [&](auto m) { return !ms.test(m); }))
        changed = true;
      if(domains[j].empty() || domains[k].empty() || domains[l].empty())
        return false;
    }
    return true;
  }

  // Keep a set of lower rows per first row of each phase. At wraps
  // the first row suffices, so use a single dummy bit. Skipping large
  // products weakens this oracle. Retry without that shortcut before
  // reporting a disagreement.
  bool pairs(const std::uint16_t* t, const Cut& cut, Domains& domains, bool limited) {
    using Block = std::vector<Bits>;
    std::array<Block, period> below;
    for(unsigned j = 0; j < period; ++j) {
      below[j].resize(domains[j].size());
      for(auto& values : below[j]) {
        if(cut.fixed(j))
          values.set();
        else
          values.set(0);
      }
    }
    bool changed;
    do {
      changed = false;
      for(unsigned j = 0; j < period; ++j) {
        const unsigned k = (j + jump) % period;
        const auto* r = t + cut.offset[j];
        const unsigned a = r[-2 * int(period)], b = r[-int(period)];
        const bool fixed = cut.fixed(j), dest_fixed = cut.fixed(k);
        const auto& next = domains[k];
        if(fixed && limited && domains[j].size() * next.size() > 512)
          continue;
        Block support(next.size());
        bool any = false;
        for(unsigned i = 0; i < domains[j].size(); ++i) {
          auto& lower = below[j][i];
          if(lower.none())
            continue;
          const unsigned x = domains[j][i];
          Bits keep;
          if(!fixed) {
            const unsigned y = life.evolve(a, b, x);
            const auto it = std::lower_bound(next.begin(), next.end(), y);
            if(it != next.end() && *it == y) {
              const auto m = it - next.begin();
              const auto reach = outputs(b, x) & below[k][m];
              if(reach.any()) {
                keep.set(0);
                support[m] |= reach;
              }
            }
          } else {
            for(unsigned m = 0; m < next.size(); ++m) {
              if(below[k][m].none())
                continue;
              for(auto u : inputs(b, x, next[m])) {
                if(!lower[u])
                  continue;
                if(!dest_fixed) {
                  support[m].set(0);
                  keep.set(u);
                } else {
                  const auto reach = outputs(x, u) & below[k][m];
                  if(reach.any()) {
                    keep.set(u);
                    support[m] |= reach;
                  }
                }
              }
            }
          }
          if(keep != lower) {
            changed = true;
            lower = keep;
          }
          any |= keep.any();
        }
        if(!any)
          return false;
        if(below[k] != support) {
          changed = true;
          below[k].swap(support);
        }
      }
    } while(changed);
    for(unsigned j = 0; j < period; ++j) {
      unsigned i = 0;
      std::erase_if(domains[j], [&](auto) { return below[j][i++].none(); });
    }
    return true;
  }

  // Forward support to a fixed point gives an upper bound on the lists.
  // Bidirectional consistency on the same or stronger constraints
  // gives a lower bound on the retained rows when nonempty.
  bool solve(const std::uint16_t* t, const Cut& cut, Domains& domains, bool both, unsigned level = 0) {
    for(unsigned j = 0; j < period; ++j) {
      const auto* r = t + cut.offset[j];
      domains[j] = cut.fixed(j) ? inputs(r[-2 * int(period)], r[-int(period)], r[int(jump) - int(period)]) : all;
      if(domains[j].empty())
        return false;
    }
    bool changed;
    do {
      changed = false;
      for(unsigned j = 0; j < period; ++j) {
        const auto* r = t + cut.offset[j];
        auto& next = domains[(j + jump) % period];
        Bits hit, possible;
        if(both)
          for(auto x : next)
            possible.set(x);
        const bool fixed = cut.fixed(j);
        if(std::erase_if(domains[j], [&](auto x) {
          if(fixed) {
            const auto& set = outputs(r[-int(period)], x);
            hit |= set;
            return both && !(set & possible).any();
          }
          const auto y = life.evolve(r[-2 * int(period)], r[-int(period)], x);
          if(y < n)
            hit.set(y);
          return both && (y >= n || !possible.test(y));
        }))
          changed = true;
        if(std::erase_if(next, [&](auto x) { return !hit.test(x); }))
          changed = true;
        if(next.empty() || domains[j].empty())
          return false;
      }
      if(level && !changed && !triples(t, cut, domains, changed))
        return false;
    } while(changed);
    return level < 2 || pairs(t, cut, domains, level == 2);
  }
};

struct Checker {
  const rows::Order order{Geometry::parse(std::to_string(jump) + "c" + std::to_string(period) + "-f2b")};
  const Cycle cycle;
  Oracle oracle;
  Cycle::Payload first;
  std::mt19937 rng{374094};
  // Each restart samples another initial row. A branch that reaches
  // the local sampler's storage limit simply supplies no more samples.
  static constexpr unsigned limit = 1024;
  std::array<std::uint16_t, limit + 1> path{};
  std::vector<Cycle::State> frames{limit + 1};
  unsigned todo, interval, deepest = 0, accepted = 0, rejected = 0;
  Word trials = 0;

  Checker(EdgeMode edge, unsigned count, unsigned stride)
      : cycle(order, RuleTable::parse(highlife ? "B36/S23" : "B3/S23"), edge, width, false),
        oracle(edge), todo(count), interval(stride) {
    if(!cycle.begin(path.data() + 2 * period, first, SIZE_MAX))
      throw std::logic_error("no initial domains");
  }

  unsigned split = 0, narrower = 0, joined = 0;

  void compare(unsigned h, bool ok, bool later) {
    Oracle::Domains upper, lower;
    Oracle::Cut cut(later);
    const auto* t = path.data() + h;
    const bool forward = oracle.solve(t, cut, upper, false);
    bool match = !ok || forward;
    bool same = forward == ok;
    const auto& state = frames[h + unsigned(later)];
    if(match && ok) {
      for(unsigned j = 0; j < period; ++j) {
        auto list = state.lists[(h + j) % period];
        if(!cut.fixed(j)) {
          if(list)
            match = false;
          continue;
        }
        if(!list || list->empty() || !std::includes(upper[j].begin(), upper[j].end(), list->begin(), list->end()))
          match = false;
        if(!list || *list != upper[j])
          same = false;
      }
    }
    // Stop as soon as a weaker oracle accounts for all the trimming.
    // Ordinary one-row support is sufficient outside 3c/8.
    auto missing = [&](unsigned level) {
      if(!oracle.solve(t, cut, lower, true, level))
        return false;
      if(!ok)
        return true;
      for(unsigned j = 0; j < period; ++j) {
        if(!cut.fixed(j))
          continue;
        const auto& list = *state.lists[(h + j) % period];
        if(!std::includes(list.begin(), list.end(), lower[j].begin(), lower[j].end()))
          return true;
      }
      return false;
    };
    if(match && !same && missing(0)) {
      ++joined;
      match = period == 8 && jump == 3 && (!missing(1) || !missing(2) || !missing(3));
    }
    if(!match) {
      std::cerr << "Disagreement at " << h << " later " << later << " forward " << forward
                << " joined " << joined << " ok " << ok << ", window";
      for(unsigned i = h - 2 * period; i < h; ++i)
        std::cerr << ' ' << path[i];
      if(later)
        std::cerr << " _ " << t[1];
      std::cerr << '\n';
      throw std::logic_error("projected extension differs from fresh whole rows");
    }
    deepest = std::max(deepest, h);
    split += later;
    narrower += !same;
    ok ? ++accepted : ++rejected;
    --todo;
  }

  void walk(unsigned h, unsigned& fuel) {
    if(h == limit)
      return;
    auto& at = frames[h];
    const auto root = h % period;
    while(todo && fuel && cycle.pending(at, root)) {
      auto x = cycle.take(at, root);
      if(h == 2 * period && !x)
        continue;
      --fuel;
      const auto ok = cycle.extend(path.data() + h, root, SIZE_MAX, at, frames[h + 1], x);
      path[static_cast<int>(h) + at.offset] = x;
      if(++trials % interval == 0 || h == 2 * period)
        compare(h + (at.offset <= 0), ok, at.offset > 0);
      if(ok) {
        auto& child = frames[h + 1];
        if(child.offset >= 0)
          cycle.prioritize(child, (h + 1) % period, h + 1, SIZE_MAX, 0);
        walk(h + 1, fuel);
      }
    }
  }

  void run() {
    cycle.load(frames[2 * period], first);
    compare(2 * period, true, false);
    while(todo) {
      cycle.load(frames[2 * period], first);
      frames[2 * period].position = rng() % first[0].size();
      unsigned fuel = 20000;
      walk(2 * period, fuel);
    }
    std::cout << "Examined " << trials << " row choices, checked " << accepted << " surviving and "
              << rejected << " rejected prefixes, deepest sampled cut " << deepest
              << " reordered " << split << " tightened " << narrower << " joined " << joined << '\n' << std::flush;
  }
};
} // namespace

int main(int argc, char** argv) {
  const unsigned count = argc > 1 ? std::stoul(argv[1]) : 4096;
  const unsigned stride = argc > 2 ? std::stoul(argv[2]) : 499;
  if(!count || !stride)
    return 2;
  for(auto edge : {EdgeMode::Background, EdgeMode::Odd, EdgeMode::Even}) {
    std::cout << edge_name(edge) << ' ';
    Checker(edge, count, stride).run();
  }
}
