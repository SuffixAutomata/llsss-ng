#pragma once

#include "geometry.hpp"
#include "rule.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <vector>

#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif

namespace rlife::llsss::rows {

// Internally order the subtiles so that translating a physical cell by
// one row changes its index by exactly p, including when gcd(k,p) > 1.
// The representative of (y,t), 0 <= t < p, has index
//
//      p*y + k*t + floor(t / (p/gcd(k,p))).
//
// Moving to the next physical time adds jump[slot]. Each such jump is
// strictly between 0 and p and the successor is a single cycle.
struct Order {
  static constexpr int row_limit = 8;
  static constexpr int max_period = 9;
  int p, k, tile;
  std::array<int, max_period> jump{}, back{}, next{};

  explicit Order(const Geometry& g) : p(g.period), k(g.displacement), tile(g.subtile_count) {
    if(g.diagonal() || p > max_period || k < 1 || k >= p)
      throw std::invalid_argument("row cycles require orthogonal 0 < k < p <= 9");
    auto slot = [&](int t) { return k * t % p + t / (p / tile); };
    for(int t = 0; t < p; ++t) {
      const int a = slot(t), b = slot((t + 1) % p);
      next[a] = b;
      jump[a] = back[b] = (b - a + p) % p;
    }
  }

  // Recover the ordinary quotient-lattice ordering for output.
  [[nodiscard]] unsigned source_slot(const Geometry& g, std::size_t row) const {
    const auto t = g.to_physical(g.cell(0, row)).t;
    return static_cast<unsigned>(((t % p + p) % p) / (p / tile));
  }
};

using Word = std::uint64_t;
using Row = std::uint16_t;
inline constexpr Row invalid = std::numeric_limits<Row>::max();
// At 16 free bits the all-live row is a legitimate value. Keep the
// sentinel outside the alphabet without doubling ordinary row storage.
using WideRow = std::uint32_t;
template <unsigned Words>
using ProjectedRow = std::conditional_t<(Words > 512), WideRow, Row>;

// Rows-engine-only left edge for --gutter: an odd strip whose axis column
// is always dead. Bit 0 of a row is the first cell beside the axis. Never
// stored or passed outside the rows engine (options keep EdgeMode::Odd).
inline constexpr EdgeMode gutter_edge = static_cast<EdgeMode>(0x80);

inline unsigned left_padding(EdgeMode mode) {
  if(mode == gutter_edge)
    return 1;
  switch(mode) {
    case EdgeMode::Background: return 2;
    case EdgeMode::Even: return 1;
    case EdgeMode::Odd: return 0;
    default: throw std::invalid_argument("row cycles need a background, odd or even left edge");
  }
}

template <unsigned Words> struct Mask {
  // A 20-bit mask is 128 KiB. The finite ending may need several
  // masks at each of three recursive levels on a worker's stack.
  // Ordinary fixed-size masks remain inline and aggregate-initializable.
  struct WideStorage : std::vector<Word> {
    WideStorage() : std::vector<Word>(Words) {}
  };
  std::conditional_t<(Words > 512), WideStorage, Word[Words]> bits;

  void set(unsigned i) { bits[i / 64] |= Word{1} << (i % 64); }
  bool contains(unsigned i) const { return (bits[i / 64] >> (i % 64)) & 1; }

  bool empty() const {
    Word any = 0;
    for(auto x : bits)
      any |= x;
    return !any;
  }

  unsigned count() const {
    unsigned n = 0;
    for(auto x : bits)
      n += std::popcount(x);
    return n;
  }

  bool operator==(const Mask&) const = default;
  Mask& operator&=(const Mask& rhs) {
    for(unsigned i = 0; i < Words; ++i)
      bits[i] &= rhs.bits[i];
    return *this;
  }
  Mask& operator|=(const Mask& rhs) {
    for(unsigned i = 0; i < Words; ++i)
      bits[i] |= rhs.bits[i];
    return *this;
  }
  Mask operator&(const Mask& rhs) const {
    Mask tmp = *this;
    return tmp &= rhs;
  }

  // A true return from visit ends the enumeration.
  template <class Visit> bool each(Visit visit) const {
    for(unsigned i = 0; i < Words; ++i)
      for(auto x = bits[i]; x; x &= x - 1)
        if(visit(i * 64 + std::countr_zero(x)))
          return true;
    return false;
  }

  ProjectedRow<Words> take() {
    for(unsigned i = 0; i < Words; ++i) {
      if(auto& x = bits[i]) {
        const auto r = i * 64 + std::countr_zero(x);
        x &= x - 1;
        return static_cast<ProjectedRow<Words>>(r);
      }
    }
    return std::numeric_limits<ProjectedRow<Words>>::max();
  }
};

// At the incoming cut let X be the row at offset j, and U the row
// directly below X in the same phase. When the next row after U is
// already blank, U is followed across time by E and then W:
//
//       M     X     U     0     0
//             Y     E     0     0
//                   W     0     0
//
// Each successive line is shifted by the corresponding time jump.
// Class 0 is unrestricted. Classes 1..4 allow respectively 3, 2, 1, 0
// of U,E,W to be nonzero. All three must evolve to zero below them.
// If there is room for one more row V, use classes 5..8 for the same
// test one generation later, on D,N,Q in the diagram below.
inline constexpr unsigned ending_classes = 8;
inline unsigned ending_class(const Order& order, int j, int slot, std::size_t remaining) {
  const auto u = static_cast<unsigned>(j + order.p);
  const auto v = u + order.p;
  if(v < remaining) {
    if(v + order.p < remaining)
      return 0;
    const auto d = v + order.jump[slot];
    const auto n = d + order.jump[order.next[slot]];
    const auto q = n + order.jump[order.next[order.next[slot]]];
    return 5 + (q >= remaining) + (n >= remaining) + (d >= remaining);
  }
  const auto e = u + order.jump[slot];
  const auto w = e + order.jump[order.next[slot]];
  return 1 + (w >= remaining) + (e >= remaining) + (u >= remaining);
}

// F(a,b,c) is the entire evolved row, or invalid if a cell outside the
// strip would be born. out(a,b) projects c out. inverse(a,b,y) is the
// complete set of c with F(a,b,c) = y. The small case stores literal tables.
//
// For larger rows, split the output into two groups of cells. Their
// neighborhoods overlap in two input columns. The inverse is an
// intersection of two lifted masks. For the output projection, condition
// both halves on the SAME two bits of c, then union the four products.
// Neon selects the NEON kernels at 13-15 bits (--no-neon picks false).
template <unsigned Words, bool Neon = true> class Projection;
template <unsigned Words> class Table {
  template <unsigned, bool> friend class Projection;

public:
  using Set = Mask<Words>;
  static constexpr unsigned max_bits = 12;
  // At 11 and 12 bits a mask spans 32 or 64 words, but its two segments
  // still fit in a word each. The operations in Factored below work on
  // segments and touch only the words that can matter.
#if defined(__aarch64__) && defined(__ARM_NEON)
  static constexpr bool factored = Words >= 32 && Words <= 64;
#else
  static constexpr bool factored = false;
#endif

private:
  static constexpr bool single = Words == 1;
  static constexpr unsigned lower = single ? 0 : (std::countr_zero(Words) + 7) / 2;
  static constexpr unsigned upper = single ? 0 : std::countr_zero(Words) + 6 - lower;
  static_assert(std::has_single_bit(Words) && lower <= 6 && upper <= 6);
  using Products = std::array<Set, 4>;
  using Images = std::vector<std::array<Word, 4>>;
  using Endings = std::array<Images, ending_classes>;

  struct Segment {
    std::vector<Row> image;
    std::vector<Word> inverse, extra;
    Images output;

    void build(const RuleTable& rule, EdgeMode edge, unsigned width, bool right) {
      const unsigned m = 1U << (width + !single);
      image.assign(m * m * m, invalid);
      inverse.resize((m * m) << width);
      if(m > 64)
        extra.resize(inverse.size());
      output.resize(m * m);
      // For each segment the first output center is at bit 2. The
      // adjoining input cell is at bit 1. Check the outer dead cell too.
      auto expand = [&](unsigned x) {
        if(right)
          return x << 1;
        unsigned neighbor = 0;
        if(edge == EdgeMode::Odd)
          neighbor = (x >> 1) & 1U;
        if(edge == EdgeMode::Even)
          neighbor = x & 1U;
        // Gutter: the neighbor is the dead axis, and beyond it lies the
        // mirror image of bit 0. Checking position -1 below keeps the
        // axis dead under the doubled, symmetric neighbourhood.
        if(edge == gutter_edge)
          return (x << 2) | (x & 1U);
        return (x << 2) | (neighbor << 1);
      };
      // A glide stores its companion's edge neighbor in bit zero.
      // It is an input only. The phase-pair constraint supplies the
      // corresponding bit on every output row.
      const int first = right ? 0 : (edge == EdgeMode::Background || edge == gutter_edge) ? -1 :
                                   (edge == EdgeMode::GlideOdd || edge == EdgeMode::GlideEven);
      const int stop = static_cast<int>(width) + (right || single);
      for(unsigned a = 0; a < m; ++a) {
        for(unsigned b = 0; b < m; ++b) {
          const auto ab = a * m + b;
          for(unsigned c = 0; c < m; ++c) {
#if defined(RLIFE_ODD_DEAD_AXIS)
            // Test oracle for --gutter: odd edge with every axis cell dead.
            if(!right && edge == EdgeMode::Odd && ((a | b | c) & 1U))
              continue;
#endif
            unsigned y = 0;
            for(int j = first; j < stop; ++j) {
              auto read = [&](unsigned r) { return (expand(r) >> (j + 1)) & 7U; };
              if(!rule.accepts(read(a) | (read(b) << 3) | (read(c) << 6))) {
                if(j == -1 || j == static_cast<int>(width)) {
                  y = invalid;
                  break;
                }
                y |= 1U << j;
              }
            }
            if(y == invalid)
              continue;
#if defined(RLIFE_ODD_DEAD_AXIS)
            if(!right && edge == EdgeMode::Odd && (y & 1U))
              continue;
#endif
            const auto overlap = single ? 0 : right ? c & 3U : c >> (width - 1);
            image[ab * m + c] = y;
            // A six-center half can read seven bits of the last
            // input, hence two words of inverse images.
            auto& values = c < 64 ? inverse : extra;
            values[(ab << width) | y] |= Word{1} << (c % 64);
            output[ab][overlap] |= Word{1} << y;
          }
        }
      }
    }

    // Compile the final two or three spatial rows of a phase. On a split
    // segment the outside bit of an evolved row is unknown. Allow
    // either value independently. A later whole-row equation still
    // has to verify the particular choice.
    Endings endings(unsigned width, bool right) const {
      const unsigned n = 1U << width;
      const unsigned m = n << !single;
      auto extend = [&](unsigned row, unsigned extra) {
        if constexpr(single)
          return row;
        return right ? 2 * row + extra : row + n * extra;
      };
      auto centers = [&](unsigned row) {
        if constexpr(single)
          return row;
        return right ? row >> 1 : row & (n - 1);
      };
      auto last = [&](unsigned row) {
        return image[extend(row, 0) * m * m] == 0 || image[extend(row, 1) * m * m] == 0;
      };
      // For each Y,E, how many of the first two classes can admit
      // W = F(Y,E,0)? The second requires W itself to be zero.
      std::vector<std::uint8_t> possible(n * n);
      for(unsigned y = 0; y < n; ++y)
        for(unsigned e = 0; e < n; ++e)
          for(unsigned k = 0; k < 4; ++k) {
            const auto w = image[(extend(y, k & 1) * m + extend(e, k >> 1)) * m];
            auto& limit = possible[y * n + e];
            if(w != invalid && last(w))
              limit = std::max<std::uint8_t>(limit, w ? 1 : 2);
          }

      Endings result;
      for(auto& group : result)
        group.resize(m * m);
      // Also tabulate this same test in reverse, giving the possible
      // top rows for fixed middle and bottom rows.
      std::vector<std::array<Word, 4>> tops(n * n);
      for(unsigned u = 0; u < m; ++u) {
        if(image[u * m * m] != 0)
          continue;
        const auto q = single ? 0 : right ? u & 3U : u >> (width - 1);
        for(unsigned x = 0; x < m; ++x) {
          const auto e = image[(x * m + u) * m];
          if(e == invalid || !last(e))
            continue;
          for(unsigned a = 0; a < m; ++a) {
            const auto ax = a * m + x;
            const auto y = image[ax * m + u];
            if(y == invalid)
              continue;
            unsigned limit = possible[y * n + e];
            if(limit == 2 && !e)
              limit += 1 + !u;
            for(unsigned k = 0; k < limit; ++k) {
              result[k][ax][q] |= Word{1} << y;
              tops[centers(x) * n + centers(u)][k] |= Word{1} << centers(a);
            }
          }
        }
      }
      // With another possibly live row V, evolve to the next time:
      //
      //     A  X  U  V  0  0
      //        Y  E  D  0  0
      //           M  N  0  0
      //              Q  0  0
      //
      // V must leave the row below it blank. The two-row test above
      // applied to (Y,E,D) then constrains D,N,Q. Eliminate V by
      // unioning possible Y sets for the resulting (E,D) pairs.
      std::vector<std::array<Word, 4>> allowed(m * m);
      for(unsigned v = 0; v < m; ++v) {
        if(image[v * m * m] != 0)
          continue;
        for(unsigned u = 0; u < m; ++u) {
          const auto d = image[(u * m + v) * m];
          if(d == invalid)
            continue;
          for(unsigned x = 0; x < m; ++x) {
            const auto xu = x * m + u;
            const auto e = image[xu * m + v];
            if(e != invalid)
              for(unsigned k = 0; k < 4; ++k)
                allowed[xu][k] |= tops[e * n + d][k];
          }
        }
      }
      for(unsigned a = 0; a < m; ++a) {
        for(unsigned x = 0; x < m; ++x) {
          const auto ax = a * m + x;
          for(unsigned u = 0; u < m; ++u) {
            const auto y = image[ax * m + u];
            if(y == invalid)
              continue;
            const auto q = single ? 0 : right ? u & 3U : u >> (width - 1);
            for(unsigned k = 0; k < 4; ++k)
              result[4 + k][ax][q] |= allowed[x * m + u][k] & (Word{1} << y);
          }
        }
      }
      return result;
    }
  };

  unsigned size_;
  Segment left_, right_;
  std::vector<Set> high_;
  std::vector<unsigned> high_index_;
  struct Transfer {
    std::vector<Set> dense;
    std::vector<Products> left, right;
  };
  std::array<Transfer, 1 + ending_classes> outputs_;

  // A row splits into 2^upper lanes of 2^lower low outputs. As the input
  // c it splits into 2^(upper+1) halves: the half index is the right
  // segment's view of c, and its low two bits also reach the left one.
  static constexpr unsigned half_bits = single ? 1 : 1U << (lower - 1);
  using Lane [[gnu::may_alias]] = std::conditional_t<lower == 6, std::uint64_t, std::uint32_t>;
  using Half [[gnu::may_alias]] = std::conditional_t<lower == 6, std::uint32_t, std::uint16_t>;
  static constexpr unsigned lanes = 1U << upper, halves = 2 * lanes;
  static const Lane* as_lanes(const Set& s) { return reinterpret_cast<const Lane*>(&s.bits[0]); }
  static Lane* as_lanes(Set& s) { return reinterpret_cast<Lane*>(&s.bits[0]); }
  static const Half* as_halves(const Set& s) { return reinterpret_cast<const Half*>(&s.bits[0]); }
  static Half* as_halves(Set& s) { return reinterpret_cast<Half*>(&s.bits[0]); }
  std::vector<Word> right_inverse_, right_extra_;
  std::vector<std::uint8_t> low_image_; // left_.image as bytes, 255 if invalid

  void build_factored() {
    low_image_.resize(left_.image.size());
    for(std::size_t i = 0; i < low_image_.size(); ++i)
      low_image_[i] = left_.image[i] == invalid ? 255 : static_cast<std::uint8_t>(left_.image[i]);
  }

  [[nodiscard]] unsigned low(unsigned a, unsigned b) const {
    constexpr unsigned mask = (2U << lower) - 1;
    return ((a & mask) << (lower + 1)) | (b & mask);
  }
  [[nodiscard]] unsigned high(unsigned a, unsigned b) const {
    static_assert(!single);
    return ((a >> (lower - 1)) << (upper + 1)) | (b >> (lower - 1));
  }

  static Word repeat(Word x, unsigned bits) {
    if(bits == 6)
      return x;
    return x * (~Word{0} / ((Word{1} << (1U << bits)) - 1));
  }

  static Set spread(Word x, unsigned bits) {
    Set set{};
    const auto block = bits == 6 ? ~Word{0} : (Word{1} << (1U << bits)) - 1;
    for(; x; x &= x - 1) {
      const unsigned pos = std::countr_zero(x) << bits;
      set.bits[pos / 64] |= block << (pos % 64);
    }
    return set;
  }

  // At 12 bits, expanding every right inverse into its full-width mask
  // would already cost 512 MiB. Store one copy per distinct pair of
  // words, with exact equality on both. The indices depend on the rule.
  void expand_inverses() {
    if constexpr(lower < 6)
      for(auto& x : left_.inverse)
        x = repeat(x, lower + 1);
    if constexpr(Words < 16) {
      high_.reserve(right_.inverse.size());
      for(auto x : right_.inverse)
        high_.push_back(spread(x, lower - 1));
    } else {
      struct Key {
        Word first, second;
        bool operator==(const Key&) const = default;
      };
      struct Hash {
        std::size_t operator()(Key k) const {
          return (k.first * 0x9e3779b97f4a7c15ULL) ^ (k.second * 0xcc169dd29d2f2135ULL);
        }
      };
      std::unordered_map<Key, unsigned, Hash> index;
      high_index_.reserve(right_.inverse.size());
      for(unsigned i = 0; i < right_.inverse.size(); ++i) {
        const Key key{right_.inverse[i], upper == 6 ? right_.extra[i] : 0};
        const auto [it, added] = index.try_emplace(key, static_cast<unsigned>(high_.size()));
        high_index_.push_back(it->second);
        if(!added)
          continue;
        auto mask = spread(key.first, lower - 1);
        if constexpr(upper == 6) {
          const auto second = spread(key.second, lower - 1);
          std::copy_n(second.bits, Words / 2, mask.bits + Words / 2);
        }
        high_.push_back(mask);
      }
    }
    if constexpr(factored) {
      right_inverse_ = std::move(right_.inverse);
      right_extra_ = std::move(right_.extra);
    }
    right_.inverse = {};
    right_.extra = {};
  }

  [[nodiscard]] Set combine(const Transfer& table, unsigned a, unsigned b) const {
    const auto& l = table.left[low(a, b)];
    const auto& r = table.right[high(a, b)];
    Set values{};
    for(unsigned s = 0; s < 4; ++s)
      values |= l[s] & r[s];
    return values;
  }

  void lift(Transfer& table, const Images& left, const Images& right) {
    if constexpr(single) {
      table.dense.resize(left.size());
      for(unsigned i = 0; i < left.size(); ++i)
        table.dense[i].bits[0] = left[i][0];
    } else {
      table.left.resize(left.size());
      table.right.resize(right.size());
      for(unsigned i = 0; i < left.size(); ++i)
        for(unsigned s = 0; s < 4; ++s)
          for(auto& word : table.left[i][s].bits)
            word = repeat(left[i][s], lower);
      for(unsigned i = 0; i < right.size(); ++i)
        for(unsigned s = 0; s < 4; ++s)
          table.right[i][s] = spread(right[i][s], lower);
    }
  }

  Table(const RuleTable& rule, EdgeMode edge, unsigned w, bool expand, bool bounded) {
    if(!w || w > max_bits || Words != ((1U << w) + 63) / 64 || !rule.accepts(0))
      throw std::invalid_argument("invalid row table dimensions or unstable background");
    size_ = 1U << w;
    if constexpr(single) {
      left_.build(rule, edge, w, false);
    } else {
      left_.build(rule, edge, lower, false);
      right_.build(rule, edge, upper, true);
      if(!expand)
        return;
      expand_inverses();
      if constexpr(factored)
        build_factored();
    }
    auto& base = outputs_[0];
    lift(base, left_.output, right_.output);
    // Keep a dense output table only through 9 bits (16 MiB).
    if constexpr(!single && Words <= 8) {
      base.dense.resize(size_ * size_);
      for(unsigned a = 0; a < size_; ++a)
        for(unsigned b = 0; b < size_; ++b)
          base.dense[a * size_ + b] = combine(base, a, b);
      base.left = {};
      base.right = {};
    }
    // Larger dense rings would need eight extra copies of the lifted
    // tables. The projected engine builds compact local tables instead.
    if constexpr(Words <= 8) {
      if(bounded) {
        const auto left = left_.endings(single ? w : lower, false);
        Endings right;
        if constexpr(!single)
          right = right_.endings(upper, true);
        for(unsigned k = 0; k < ending_classes; ++k)
          lift(outputs_[k + 1], left[k], right[k]);
      }
    }
  }

public:
  Table(const RuleTable& rule, EdgeMode edge, unsigned w, bool bounded = false) : Table(rule, edge, w, true, bounded) {}

  [[nodiscard]] Set all() const {
    Set result{};
    for(auto& x : result.bits)
      x = ~Word{0};
    if constexpr(single)
      if(size_ < 64)
        result.bits[0] = (Word{1} << size_) - 1;
    return result;
  }

  [[nodiscard]] Set out(unsigned a, unsigned b, unsigned end = 0) const {
    if constexpr(single) {
      return outputs_[end].dense[a * size_ + b];
    } else if constexpr(Words <= 8) {
      return end ? combine(outputs_[end], a, b) : outputs_[0].dense[a * size_ + b];
    } else {
      return combine(outputs_[0], a, b);
    }
  }

  [[nodiscard]] Set inverse(unsigned a, unsigned b, unsigned y) const {
    if constexpr(single) {
      return Set{{left_.inverse[(a * size_ + b) * size_ + y]}};
    } else {
      auto idx = (high(a, b) << upper) | (y >> lower);
      if constexpr(Words >= 16)
        idx = high_index_[idx];
      auto result = high_[idx];
      const auto key = (low(a, b) << lower) | (y & ((1U << lower) - 1));
      const auto first = left_.inverse[key], second = lower == 6 ? left_.extra[key] : first;
      for(unsigned i = 0; i < Words; i += 2) {
        result.bits[i] &= first;
        result.bits[i + 1] &= second;
      }
      return result;
    }
  }

  // set |= out(a,b)
  void add_out(unsigned a, unsigned b, Set& set) const requires (factored) {
    const auto& l = left_.output[low(a, b)];
    const auto& r = right_.output[high(a, b)];
    auto* to = as_lanes(set);
    for(unsigned s = 0; s < 4; ++s)
      if(const auto value = static_cast<Lane>(l[s]))
        for(auto x = r[s]; x; x &= x - 1)
          to[std::countr_zero(x)] |= value;
  }

  // A set still to be covered, with the union of its lanes and a bit for
  // each nonempty lane. Both may be supersets after covering some values.
  struct Wanted {
    Set rest;
    Word low = 0, high = 0;
    explicit Wanted(const Set& set) : rest(set) { summarize(); }
    void summarize() {
      low = high = 0;
      const auto* in = as_lanes(rest);
      for(unsigned i = 0; i < lanes; ++i) {
        low |= in[i];
        high |= Word{in[i] != 0} << i;
      }
    }
  };
  // Remove out(a,b) from the wanted set.
  void cover(unsigned a, unsigned b, Wanted& set) const requires (factored) {
    const auto& l = left_.output[low(a, b)];
    const auto& r = right_.output[high(a, b)];
    auto* in = as_lanes(set.rest);
    for(unsigned s = 0; s < 4; ++s)
      if(const auto value = static_cast<Lane>(l[s] & set.low))
        for(auto x = r[s] & set.high; x; x &= x - 1)
          in[std::countr_zero(x)] &= ~value;
  }

  // Does out(a,b) meet set?
  bool out_meets(unsigned a, unsigned b, const Set& set) const requires (factored) {
    const auto& l = left_.output[low(a, b)];
    const auto& r = right_.output[high(a, b)];
    const auto* in = as_lanes(set);
    for(unsigned s = 0; s < 4; ++s)
      for(auto x = r[s]; x; x &= x - 1)
        if(in[std::countr_zero(x)] & l[s])
          return true;
    return false;
  }

  // Visit c in within with F(a,b,c) = y in increasing order. A true
  // return from visit ends the enumeration.
  template <class Visit> bool each_inverse(unsigned a, unsigned b, unsigned y, const Set& within, Visit visit) const
      requires (factored) {
    const auto left = (low(a, b) << lower) | (y & ((1U << lower) - 1));
    const Word words[] = {left_.inverse[left], lower == 6 ? left_.extra[left] : 0};
    if(!(words[0] | words[1]))
      return false;
    const auto right = (high(a, b) << upper) | (y >> lower);
    const auto* in = as_halves(within);
    for(unsigned i = 0; i < (upper == 6 ? 2U : 1U); ++i)
      for(auto x = i ? right_extra_[right] : right_inverse_[right]; x; x &= x - 1) {
        const unsigned h = 64 * i + std::countr_zero(x), at = (h & 3) * half_bits;
        for(unsigned bits = static_cast<Half>(words[at / 64] >> (at % 64)) & in[h]; bits; bits &= bits - 1)
          if(visit(h * half_bits + std::countr_zero(bits)))
            return true;
      }
    return false;
  }

  // The set of c with F(a,b,c) in target.
  Set preimage(unsigned a, unsigned b, const Set& target) const requires (factored) {
    Set out;
#if defined(__aarch64__) && defined(__ARM_NEON)
    const auto* map = low_image_.data() + (low(a, b) << (lower + 1));
    const auto* top = right_.image.data() + (high(a, b) << (upper + 1));
    const auto* in = as_lanes(target);
    auto* to = as_halves(out);
    const uint8x16_t bit = {1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128};
    // An invalid entry 255 selects byte 31, which the lookup reads as 0.
    auto test = [&](const std::uint8_t* index, uint8x16_t set) {
      const auto i = vld1q_u8(index);
      return vandq_u8(vtstq_u8(vqtbl1q_u8(set, vshrq_n_u8(i, 3)), vqtbl1q_u8(bit, vandq_u8(i, vdupq_n_u8(7)))), bit);
    };
    // Unpredictable branches cost more here than the lookups they save.
    for(unsigned h = 0; h < halves; ++h) {
      const Word values = top[h] == invalid ? 0 : in[top[h]];
      const auto set = vreinterpretq_u8_u64(vdupq_n_u64(values));
      const auto* index = map + (h & 3) * half_bits;
      auto sum = test(index, set);
      if constexpr(lower == 6)
        sum = vpaddq_u8(sum, test(index + 16, set));
      else
        sum = vpaddq_u8(sum, sum);
      sum = vpaddq_u8(sum, sum);
      sum = vpaddq_u8(sum, sum);
      to[h] = static_cast<Half>(vgetq_lane_u32(vreinterpretq_u32_u8(sum), 0));
    }
#endif
    return out;
  }

  // to |= the set of F(a,b,c) for c in from.
  void add_image(unsigned a, unsigned b, const Set& from, Set& to) const requires (factored) {
    const auto* map = low_image_.data() + (low(a, b) << (lower + 1));
    const auto* top = right_.image.data() + (high(a, b) << (upper + 1));
    const auto* in = as_halves(from);
    auto* out = as_lanes(to);
    for(unsigned h = 0; h < halves; ++h) {
      if(!in[h] || top[h] == invalid)
        continue;
      const auto* index = map + (h & 3) * half_bits;
      Lane sum = 0;
      for(unsigned x = in[h]; x; x &= x - 1)
        if(const auto y = index[std::countr_zero(x)]; y != 255)
          sum |= Lane{1} << y;
      out[top[h]] |= sum;
    }
  }

  [[nodiscard]] Row evolve(unsigned a, unsigned b, unsigned c) const {
    if constexpr(single) {
      return left_.image[(a * size_ + b) * size_ + c];
    } else {
      const auto x = left_.image[(low(a, b) << (lower + 1)) | (c & ((2U << lower) - 1))];
      const auto y = right_.image[(high(a, b) << (upper + 1)) | (c >> (lower - 1))];
      return (x == invalid || y == invalid) ? invalid : static_cast<Row>(x | (y << lower));
    }
  }
};
} // namespace rlife::llsss::rows
