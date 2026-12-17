#pragma once

#include "boundary_relation.hpp"
#include "strip_tables.hpp"

namespace rlife::llsss::experiment {

// The vertex of T is the last 2p+K-1 rows of a pair. Compile every
// admissible walk of length three from it. The three new pairs index
// one bit of the very same word used by the three-row slice sweep.
struct PairWalks {
  using R = BoundaryRelation<3>;
  using State = R::State;
  std::vector<State> allow;
  unsigned length;

  PairWalks(const StripTables& t, unsigned i) : allow(t.vertices), length(t.length - 1) {
    std::array<std::array<State, 16>, 16> fill{};
    for(unsigned ab = 0; ab < R::state_count; ++ab)
      for(unsigned mask = 0; mask < 16; ++mask)
        if(mask & (1U << R::pair(ab, 2)))
          fill[R::pair(ab, 0) * 4 + R::pair(ab, 1)][mask] |= State{1} << ab;

    const auto& table = t.arcs[i];
    for(unsigned z = 0; z < t.vertices; ++z) {
      State all = 0;
      for(unsigned m = table[z]; m; m &= m - 1) {
        const auto a = std::countr_zero(m);
        const auto x = ((z << 2) | a) & (t.vertices - 1);
        for(unsigned n = table[x]; n; n &= n - 1) {
          const auto b = std::countr_zero(n);
          const auto y = ((x << 2) | b) & (t.vertices - 1);
          all |= fill[4 * a + b][table[y]];
        }
      }
      allow[z] = all;
    }
  }
  unsigned prefix_rows() const { return length; }
  State pairs(unsigned key) const { return allow[key]; }
};

} // namespace rlife::llsss::experiment
