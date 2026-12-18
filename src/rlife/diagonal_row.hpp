#pragma once

#include "row_lattice.hpp"

namespace rlife::llsss::rows {

// At a diagonal center the 3x3 inputs occupy five physical rows:
//
//           A
//         B   B
//       C   C   C
//         D   D
//           X
//
// The only bit of X consulted by output i is X[i]. For fixed A..D
// the whole output is thus base ^ (X & change). A birth in the
// exterior, where X is forced dead, invalidates the entire transfer.
class DiagonalRow {
public:
  struct Function {
    Row base, change;
    Row operator()(Row x) const { return base ^ (x & change); }
  };

private:
  // Three consecutive output cells consult 3+4+5+4 bits of history.
  // Lookup the results for an all-zero and an all-one corner row.
  std::array<std::uint8_t, 65536> lookup_;
  std::array<std::vector<unsigned>, 2> expanded_;
  std::array<unsigned, 2> active_, exterior_;
  unsigned paired_, blocks_;
  std::array<std::vector<Function>, 2> direct_;
  unsigned bits_;

public:
  DiagonalRow(const LatticeOrder& order, const RuleTable& rule)
    : paired_(order.paired), blocks_((order.live_bits[0] + 4) / 3), bits_(order.bits) {
    for(unsigned s = 0; s < 2; ++s) {
      const auto live = order.live_bits[s];
      active_[s] = (1U << live) - 1;
      exterior_[s] = (2U << live) | (order.edge == EdgeMode::Background);
      auto& input = expanded_[s];
      input.resize(1U << order.bits);
      for(unsigned x = 0; x < input.size(); ++x) {
        const auto row = (x >> paired_) & active_[s];
        const auto left = paired_ ? (x & 1) : order.odd ? ((row >> (1 - s)) & 1U) : 0U;
        input[x] = (row << 2) | (left << 1);
      }
    }
    for(unsigned key = 0; key < lookup_.size(); ++key) {
      unsigned value = 0;
      for(int j = 0; j < 3; ++j) {
        const auto a = (key >> j) & 1, b = (key >> (3 + j)) & 3;
        const auto c = (key >> (7 + j)) & 7, d = (key >> (12 + j)) & 3;
        const auto mask = a | (b & 2) | (c & 4) | ((b & 1) << 3) | ((c & 2) << 3) |
                          ((d & 2) << 4) | ((c & 1) << 6) | ((d & 1) << 7);
        value |= !rule.accepts(mask) << j;
        value |= !rule.accepts(mask | 256) << (j + 4);
      }
      lookup_[key] = static_cast<std::uint8_t>(value);
    }
    // Up to five bits, two tables for complete four-row contexts
    // fit in 8 MiB. Beyond that the table grows sixteenfold per bit.
    if(bits_ <= 5) {
      for(unsigned s = 0; s < 2; ++s) {
        const unsigned size = 1U << bits_;
        auto& table = direct_[s];
        table.reserve(1U << (4 * bits_));
        for(unsigned a = 0; a < size; ++a)
          for(unsigned b = 0; b < size; ++b)
            for(unsigned c = 0; c < size; ++c)
              for(unsigned d = 0; d < size; ++d)
                table.push_back(compose(s, a, b, c, d));
      }
    }
  }

  Function operator()(unsigned s, Row a, Row b, Row c, Row d) const {
    if(bits_ <= 5)
      return direct_[s][(((((a << bits_) | b) << bits_) | c) << bits_) | d];
    return compose(s, a, b, c, d);
  }

private:
  Function compose(unsigned s, Row a, Row b, Row c, Row d) const {
    const auto& same = expanded_[s];
    const auto& other = expanded_[1 - s];
    const unsigned A = same[a] >> 1, B = other[b] >> s, C = same[c], D = other[d] >> s;
    unsigned zero = 0, one = 0;
    for(unsigned i = 0; i < 3 * blocks_; i += 3) {
      const auto key = ((A >> i) & 7) | (((B >> i) & 15) << 3) |
                       (((C >> i) & 31) << 7) | (((D >> i) & 15) << 12);
      const auto outputs = lookup_[key];
      zero |= (outputs & 7U) << i;
      one |= (outputs >> 4) << i;
    }
    if(zero & exterior_[s])
      return {invalid, 0};
    return {static_cast<Row>(((zero >> 1) & active_[s]) << paired_),
            static_cast<Row>((((zero ^ one) >> 1) & active_[s]) << paired_)};
  }
};

// Materialize a box in row-value space. The low six bits select
// positions within a word. Every selected word has the same pattern.
template <unsigned Words>
Mask<Words> box(unsigned fixed, unsigned free) {
  static constexpr auto subsets = [] {
    std::array<Word, 64> masks{1};
    for(unsigned i = 1; i < masks.size(); ++i) {
      const auto low = i & -i;
      const auto rest = masks[i - low];
      masks[i] = rest | (rest << low);
    }
    return masks;
  }();
  const auto pattern = subsets[free & 63U] << (fixed & 63U);
  if constexpr(Words == 1) {
    return {{pattern}};
  } else {
    Mask<Words> result{};
    for(auto hi = free >> 6;; hi = (hi - 1) & (free >> 6)) {
      result.bits[hi | (fixed >> 6)] = pattern;
      if(!hi)
        break;
    }
    return result;
  }
}

} // namespace rlife::llsss::rows
