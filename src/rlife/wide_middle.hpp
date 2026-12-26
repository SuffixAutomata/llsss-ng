#pragma once

#include "row_cycle.hpp"

namespace rlife::llsss::rows {

// The two exterior groups cover six output cells each. For a wider
// middle, advance one column at a time. A separator has two bits per
// unknown row, independent of the length of the middle. Work right to
// left so the inverse enumerates assignments in increasing row order.
template <unsigned Gap> class WideMiddle {
  static_assert(4 <= Gap && Gap <= 8);
  static constexpr unsigned width = Gap + 2;
  // For each known pair of three-bit neighborhoods, store the image
  // of all eight bottom neighborhoods. A single equation uses four
  // overlap assignments. Two coupled equations use sixteen.
  std::array<std::array<unsigned char, 8>, 64> image_{};
  std::array<std::array<unsigned char, 16>, 128> left_{};
  using Two = std::array<std::uint16_t, 4 * 16>;
  std::vector<Two> both_;

  static unsigned pair(unsigned ab, unsigned j) {
    return (((ab >> (width+j)) & 7U) << 3) | ((ab >> j) & 7U);
  }
  static unsigned goal(unsigned abz, unsigned j) {
    return 2 * pair(abz >> Gap, j) + ((abz >> j) & 1U);
  }

public:
  void build(const RuleTable& rule) {
    for(unsigned ab = 0; ab < 64; ++ab)
      for(unsigned y = 0; y < 8; ++y) {
        const auto z = !rule.accepts((ab >> 3) | ((ab & 7) << 3) | (y << 6));
        image_[ab][y] = z;
        left_[2*ab+z][1U << (y >> 1)] |= 1U << (y & 3);
      }
    for(auto& row : left_)
      for(unsigned m = 1; m < 16; ++m)
        row[m] |= row[m & (m-1)] | row[m & -m];

    // F(M,X,U) = Y, F(A,B,Y) = Z. In the first equation the
    // output is the center bit of the second one's input triple.
    // A state is numbered 4 * U_pair + Y_pair on both separators.
    both_.resize(64 * 128);
    for(unsigned mx = 0; mx < 64; ++mx)
      for(unsigned ab = 0; ab < 64; ++ab)
        for(unsigned u = 0; u < 8; ++u)
          for(unsigned y = 0; y < 8; ++y)
            if(image_[mx][u] == ((y >> 1) & 1U)) {
              auto& row = both_[128*mx + 2*ab + image_[ab][y]];
              row[16*(u >> 1) + (1U << (y >> 1))] |= 1U << (4*(u & 3) + (y & 3));
            }
    for(auto& row : both_)
      for(unsigned i = 0; i < 64; i += 16)
        for(unsigned m = 1; m < 16; ++m)
          row[i+m] |= row[i + (m & (m-1))] | row[i + (m & -m)];
  }

  unsigned image(unsigned ab, unsigned c) const {
    unsigned z = 0;
    for(unsigned j = 0; j < Gap; ++j)
      z |= unsigned{image_[pair(ab,j)][(c >> j) & 7]} << j;
    return z;
  }

  // Sweep a whole domain of X through F(M,X,U) = Y. At a separator
  // after column l-1, keep the unconsumed X starting at bit l-1, the
  // first l outputs of Y, and the two U bits crossing the cut. A step
  // forgets one X bit and appends one Y bit, so the size is constant.
  // The low six Y bits are a mask. U is the only unknown input row.
  using Strip = std::array<Word, 4>;
  void sweep(WideRow m, std::vector<Strip>& rows) const {
    std::vector<Strip> next(rows.size());
    for(unsigned j = 0; j < Gap; ++j) {
      if(j)
        std::fill(next.begin(), next.end(), Strip{});
      const unsigned top = ((m >> (5+j)) & 7) << 3;
      // Append the newest Y bit at the top of the index. The index
      // is [Y middle bits in order, remaining X bits].
      for(unsigned i = 0; i < rows.size(); ++i) {
        const auto& set = rows[i];
        if(!(set[0] | set[1] | set[2] | set[3]))
          continue;
        const auto& output = image_[top | (i & 7)];
        for(unsigned u = 0; u < 8; ++u)
          next[(i >> 1) + output[u] * (rows.size()/2)][u >> 1] |= set[u & 3];
      }
      rows.swap(next);
    }
  }

  unsigned possible(unsigned abz, unsigned right) const {
    for(unsigned j = Gap; j && right; --j)
      right = left_[goal(abz,j-1)][right];
    return right;
  }

  bool join(unsigned mx, unsigned abz, unsigned left, unsigned right) const {
    if(!left)
      return false;
    for(unsigned j = Gap; j && right; --j) {
      const auto& row = both_[128 * pair(mx,j-1) + goal(abz,j-1)];
      right = row[right & 15] | row[16 + ((right >> 4) & 15)] |
              row[32 + ((right >> 8) & 15)] | row[48 + (right >> 12)];
    }
    return (left & right) != 0;
  }

  // One column of join() or of possible(), for a caller that walks the
  // columns itself. Rows are fixed by the triples of M and X, then of
  // A and B with the output bit, or by the output bit alone.
  const Two* column(unsigned m, unsigned j) const { return both_.data() + 1024 * ((m >> j) & 7); }
  static unsigned pull(const Two& row, unsigned right) {
    return row[right & 15] | row[16 + ((right >> 4) & 15)] |
           row[32 + ((right >> 8) & 15)] | row[48 + (right >> 12)];
  }
  using One = std::array<unsigned char, 16>;
  const One* single(unsigned m, unsigned j) const { return left_.data() + 16 * ((m >> j) & 7); }

  // The high two bits are given by the right group. The final bit
  // is common to the left group. Return the subset of its two values
  // compatible with each assignment of the other Gap-1 bits.
  template <class Emit>
  void each(unsigned abz, unsigned right, Emit emit) const {
    auto visit = [&](auto&& self, unsigned j, unsigned high) -> void {
      const auto pairs = left_[goal(abz,j)][1U << (high & 3)];
      const auto low = (pairs >> (2*(high & 1))) & 3U;
      if(!j) {
        if(low)
          emit(high & ((1U << (Gap-1))-1), low);
      } else {
        if(low & 1)
          self(self, j-1, 2*high);
        if(low & 2)
          self(self, j-1, 2*high+1);
      }
    };
    visit(visit, Gap-1, right);
  }
};
} // namespace rlife::llsss::rows
