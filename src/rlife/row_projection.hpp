#pragma once

#include "row_cycle.hpp"
#include "wide_middle.hpp"

#include <span>
#include <vector>

#if defined(__AVX2__) || defined(__BMI2__)
#include <immintrin.h>
#endif
#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif

namespace rlife::llsss::rows {

// At 13 to 16 bits split off up to four output cells between the
// outer groups. Each group then has exactly six output cells. A and B
// supply 3 to 6 known inputs each. The U and Y overlap assignments on
// the two cuts are coupled by the middle equation.
#if defined(RLIFE_NEON_CHECK)
inline thread_local std::uint64_t neon_checks = 0;
#endif
template <unsigned Gap, bool Neon = true> class Middle {
  static_assert(Gap >= 1 && Gap <= 4);
  static constexpr unsigned w = 1U << Gap, n = 4 * w;
  // Each end has 16 choices of (Y pair, U pair). With three or four
  // outputs the pairs leave interior Y bits between them. Keep their
  // values separate so both equations use the same bits.
  static constexpr unsigned planes = Gap > 2 ? 1U << (Gap - 2) : 1;
  using Block = std::array<Word, Gap == 1 ? 1 : 4>;
  // The four-cell tables total 4.25 MiB. A replay can have multiple
  // projections alive at once, so keep the tables off the caller's stack.
  std::vector<std::uint8_t> image_;
  std::vector<std::conditional_t<(n > 32), Word, std::uint32_t>> inverse_;
  std::vector<std::array<std::uint8_t, 16>> left_;
  std::vector<std::array<Word, planes>> reverse_;
  std::vector<std::array<Block, planes>> forward_;
  std::array<Word, Gap == 1 ? 256 : 16> spread_{};

public:
  // ab packs the two groups of Gap+2 inputs. The low Gap bits of
  // abz hold the requested output at the middle cells.
  void build(const RuleTable& rule) {
    image_.resize(n * n * n);
    inverse_.resize(n * n * w);
    left_.resize(n * n * w);
    reverse_.resize(n * n * w);
    forward_.resize(n * n);
    for(unsigned mask = 0; mask < spread_.size(); ++mask) {
      // Spread the test on the right pair over all assignments of the
      // other bits. For a one-cell gap each pair shares the center
      // input with the left pair. The high bit of U selects one
      // 32-bit half of the result, with the same layout in each.
      if constexpr(Gap == 1) {
        for(unsigned y = 0; y < n; ++y)
          for(unsigned u = 0; u < n / 2; ++u)
            if(mask & (1U << ((y >> 1) + 4 * (u >> 1))))
              spread_[mask] |= Word{1} << short_bit(y, u);
      } else {
        for(unsigned i = 0; i < 4; ++i)
          if(mask & (1U << i))
            spread_[mask] |= Word{0xffff} << (16 * i);
      }
    }

    for(unsigned ab = 0; ab < n * n; ++ab) {
      const unsigned a = ab / n, b = ab % n;
      for(unsigned c = 0; c < n; ++c) {
        unsigned y = 0;
        for(unsigned j = 0; j < Gap; ++j) {
          const auto mask = ((a >> j) & 7U) | (((b >> j) & 7U) << 3) | (((c >> j) & 7U) << 6);
          if(!rule.accepts(mask))
            y |= 1U << j;
        }
        image_[ab * n + c] = y;
        const auto key = w * ab + y;
        const unsigned lo = c & 3, hi = c >> Gap;
        inverse_[key] |= Word{1} << c;
        for(unsigned d = 1; d < 16; ++d)
          if(d & (1U << hi))
            left_[key][d] |= 1U << lo;

        // In the first equation c corresponds to U and q to Y.
        // In the second c corresponds to Y and q to U. Its mask is
        // independent of U and thus identical in every 64-bit word.
        if constexpr(Gap == 1) {
          for(unsigned q = 0; q < n; ++q) {
            reverse_[key][0] |= Word{1} << short_bit(c, q);
            if(((q >> 1) & (w - 1)) == y)
              forward_[ab][0][0] |= Word{1} << short_bit(q, c);
          }
        } else {
          // A 16-bit lane names all possible left pairs. Consecutive
          // lanes select the right pair of Y, consecutive words the
          // right pair of U. The second equation ignores U entirely.
          const auto inner = (c >> 2) & (planes - 1);
          reverse_[key][inner] |= Word{0x1111} << (16 * hi + lo);
          // The first equation fixes all but the two outer Y bits.
          // The low bit can vary within a lane, the high bit selects
          // between lanes two apart. Union over any interior U bit.
          const auto middle = (y >> 1) & (planes - 1);
          const auto shift = 16 * (y >> (Gap - 1)) + 4 * lo + 2 * (y & 1U);
          forward_[ab][middle][hi] |= Word{0x300000003} << shift;
        }
      }
    }
  }

  unsigned image(unsigned ab, unsigned c) const { return image_[n * ab + c]; }
  // The right overlap fixes two of the Gap+2 bits. Return the set of
  // possible assignments to the other Gap bits, in increasing order.
  unsigned inverse(unsigned abz, unsigned right) const { return (inverse_[abz] >> (w * right)) & ((1U << w) - 1); }
  unsigned possible(unsigned abz, unsigned right_set) const { return left_[abz][right_set]; }

  // The forward images of several M,X merged by union. Joining with the
  // union is necessary for some X to pass and exact for a single X.
  using Image = std::array<Block, planes>;
  void gather(Image& image, unsigned mx) const {
    for(unsigned j = 0; j < planes; ++j)
      for(unsigned d = 0; d < image[j].size(); ++d)
        image[j][d] |= forward_[mx][j][d];
  }

  bool join(unsigned mx, unsigned abz, unsigned left, unsigned right) const {
    return join(forward_[mx], abz, left, right);
  }

  bool join(const Image& forward, unsigned abz, unsigned left, unsigned right) const {
    if constexpr(Gap == 1) {
      const Word mask = left * 0x0001000100010001ULL;
      const auto match = spread_[right & 255] | (spread_[right >> 8] << 32);
      return (mask & match & reverse_[abz][0] & forward[0][0]) != 0;
    } else {
#if defined(__AVX2__)
      const auto bits = _mm256_setr_epi16(1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048,
                                          4096, 8192, 16384, -32768);
      const auto lanes = _mm256_and_si256(_mm256_set1_epi16(right), bits);
      const auto absent = _mm256_cmpeq_epi16(lanes, _mm256_setzero_si256());
      const auto allowed = _mm256_andnot_si256(absent, _mm256_set1_epi16(left));
      auto valid = _mm256_setzero_si256();
      for(unsigned j = 0; j < planes; ++j) {
        const auto f = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(forward[j].data()));
        const auto r = _mm256_set1_epi64x(reverse_[abz][j]);
        valid = _mm256_or_si256(valid, _mm256_and_si256(f, r));
      }
      return !_mm256_testz_si256(valid, allowed);
#else
#if defined(__ARM_NEON)
      if constexpr(Neon) {
      // Same lane layout as the AVX2 path: 16-bit lane i is enabled
      // when bit i of right is set, and then holds the left mask.
      const uint16x8_t low_bits = {1, 2, 4, 8, 16, 32, 64, 128};
      const uint16x8_t high_bits = {256, 512, 1024, 2048, 4096, 8192, 16384, 32768};
      const auto r = vdupq_n_u16(static_cast<std::uint16_t>(right));
      const auto l = vdupq_n_u16(static_cast<std::uint16_t>(left));
      const auto allowed0 = vandq_u16(vtstq_u16(r, low_bits), l);
      const auto allowed1 = vandq_u16(vtstq_u16(r, high_bits), l);
      auto valid0 = vdupq_n_u16(0), valid1 = vdupq_n_u16(0);
      for(unsigned j = 0; j < planes; ++j) {
        const auto* f = forward[j].data();
        const auto rv = vreinterpretq_u16_u64(vdupq_n_u64(reverse_[abz][j]));
        valid0 = vorrq_u16(valid0, vandq_u16(vreinterpretq_u16_u64(vld1q_u64(f)), rv));
        valid1 = vorrq_u16(valid1, vandq_u16(vreinterpretq_u16_u64(vld1q_u64(f + 2)), rv));
      }
      const bool result = vmaxvq_u16(vorrq_u16(vandq_u16(valid0, allowed0), vandq_u16(valid1, allowed1))) != 0;
#if defined(RLIFE_NEON_CHECK)
      Word check = 0;
      for(unsigned j = 0; j < planes; ++j) {
        Word match = 0;
        for(unsigned d = 0; d < 4; ++d)
          match |= spread_[(right >> (4 * d)) & 15] & forward[j][d];
        check |= match & reverse_[abz][j];
      }
      if(result != ((check & (left * 0x0001000100010001ULL)) != 0))
        std::abort();
#endif
      return result;
      }
#endif
      Word valid = 0;
      for(unsigned j = 0; j < planes; ++j) {
        Word match = 0;
        for(unsigned d = 0; d < 4; ++d)
          match |= spread_[(right >> (4 * d)) & 15] & forward[j][d];
        valid |= match & reverse_[abz][j];
      }
      return (valid & (left * 0x0001000100010001ULL)) != 0;
#endif
    }
  }

private:
  // With a one-cell gap the two pairs overlap in the center.
  static unsigned short_bit(unsigned y, unsigned u) {
    return (y & 3) + 4 * (u & 3) + 16 * (y >> 2) + 32 * (u >> 2);
  }
};

// Compose two transfers while quantifying the wide intermediate row Y.
//
//   F(M, X, U) = Y     F(A, B, Y) = Z
//
// M,A,B come from the prefix. For fixed X,Z two adjacent column groups
// communicate through exactly two bits of U and two bits of Y. For each
// of their 16 joint assignments, the outer cells can be solved separately.
// The same split also permits a direct enumeration of Y for fixed Z.
template <unsigned Words, bool Neon> class Projection {
  using Row = ProjectedRow<Words>;
  static constexpr unsigned gap = Words > 64 ? std::countr_zero(Words) - 6 : 0;
  using Base = Table<(Words >> gap)>;
  using Segment = typename Base::Segment;
  static constexpr auto lower = Base::lower, upper = Base::upper;
  static_assert(lower >= 2 && upper >= 2 && lower <= 6 && upper <= 6);
  using Lane = std::conditional_t<lower == 6, std::uint32_t, std::uint16_t>;
  using Choices = std::array<Lane, 4>;
  using HighMask = std::array<Word, 2>;

  // An inverse image in one segment is a set of assignments to w+1
  // inputs. Group these by the two shared bits q. A lane holds the
  // possible 2^(w-1) assignments of the other bits.
  struct Index {
    std::vector<Choices> reverse;
    std::vector<HighMask> allowed;
    std::vector<std::array<Choices, 4>> forward;
    std::vector<std::uint8_t> support;

    static unsigned extract(Word value, Word mask) {
#if defined(__BMI2__)
      return _pext_u64(value, mask);
#else
      unsigned out = 0, i = 0;
      for(; mask; mask &= mask - 1)
        out |= ((value >> std::countr_zero(mask)) & 1U) << i++;
      return out;
#endif
    }

    void build_inverse(const Segment& segment, unsigned w, bool right) {
      const auto bits = 1U << (w - 1);
      const auto mask = (Word{1} << bits) - 1;
      reverse.resize(segment.inverse.size());
      for(unsigned i = 0; i < reverse.size(); ++i) {
        const Word a = segment.inverse[i], b = w == 6 ? segment.extra[i] : 0;
        for(unsigned q = 0; q < 4; ++q) {
          auto& values = reverse[i][q];
          if(right) {
            const Word stripe = 0x1111111111111111ULL << q;
            values = extract(a, stripe) | (extract(b, stripe) << 16);
          } else {
            const auto start = bits * q;
            values = ((start >= 64 ? b : a) >> (start % 64)) & mask;
          }
        }
      }
    }

    void build_forward(const typename Base::Images& output, unsigned w, bool right) {
      const auto bits = 1U << (w - 1);
      const auto mask = (Word{1} << bits) - 1;
      // First index by the U overlap, then by the Y overlap. One
      // of the two Y bits is an output of the other segment.
      forward.resize(output.size());
      if(right) {
        // Each right output of the first transfer is a possible input
        // of the second, with either value of the extra bit on its left.
        // Match the numbering of the inverse table, two bits per output.
        allowed.resize(output.size());
        for(unsigned k = 0; k < output.size(); ++k) {
          auto y = output[k][0] | output[k][1] | output[k][2] | output[k][3];
          for(; y; y &= y - 1) {
            const unsigned i = std::countr_zero(y);
            allowed[k][i / 32] |= Word{3} << (2 * (i % 32));
          }
        }
      }
      support.resize(output.size() << w);
      for(unsigned i = 0; i < forward.size(); ++i) {
        for(unsigned d = 0; d < 4; ++d) {
          const auto out = output[i][d];
          for(auto v = out; v; v &= v - 1)
            support[(i << w) | std::countr_zero(v)] |= 1U << d;
          for(unsigned q = 0; q < 4; ++q) {
            if(right)
              forward[i][d][q] = extract(out, 0x5555555555555555ULL << (q >> 1));
            else
              forward[i][d][q] = (out >> ((q & 1U) * bits)) & mask;
          }
        }
      }
    }
  };
  struct Empty {};
  // Tables cover the middle up to 16 bits. From there on large domains
  // are also swept a column at a time.
  static constexpr bool tabled = gap <= 4;
  using Center = std::conditional_t<!tabled, WideMiddle<gap>, Middle<gap, Neon>>;
  [[no_unique_address]] std::conditional_t<gap != 0, Center, Empty> middle_;
  using Columns = WideMiddle<(gap > 3 ? gap : 4)>;
  [[no_unique_address]] std::conditional_t<gap == 4, Columns, Empty> extra_columns_;
  const Columns& columns() const requires (gap > 3) {
    if constexpr(gap == 4)
      return extra_columns_;
    else
      return middle_;
  }
  Base base_;
  struct Transfers {
    Index left, right;
    // For each possible subset of U overlap values, the union of all
    // corresponding outputs on the left.
    std::vector<std::array<Word, 16>> joint;

    void build(const typename Base::Images& l, const typename Base::Images& r) {
      left.build_forward(l, lower, false);
      right.build_forward(r, upper, true);
      joint.resize(l.size());
      for(unsigned i = 0; i < joint.size(); ++i)
        for(unsigned d = 1; d < 16; ++d)
          joint[i][d] = joint[i][d & (d - 1)] | l[i][std::countr_zero(d)];
    }
  };
  std::array<Transfers, 1 + ending_classes> links_;

  unsigned left_key(Row a, Row b, Row z) const {
    return (base_.low(a, b) << lower) | (z & ((1U << lower) - 1));
  }
  static unsigned center(Row x) { return (x >> (lower - 1)) & ((4U << gap) - 1); }
  static unsigned middle_key(Row a, Row b) { return center(a) * (4U << gap) + center(b); }
  static unsigned middle_key(Row a, Row b, Row z) {
    return (middle_key(a, b) << gap) | ((z >> lower) & ((1U << gap) - 1));
  }
  unsigned right_key(Row a, Row b) const {
    return base_.high(a >> gap, b >> gap);
  }
  unsigned right_key(Row a, Row b, Row z) const {
    return (right_key(a, b) << upper) | (z >> (lower + gap));
  }

  // An emit returning bool ends the enumeration once it returns true.
  template <class Filter, class Emit>
  void inverse_if(Row a, Row b, Row z, Filter keep, Emit emit,
                  const HighMask& permit = {~Word{0}, ~Word{0}}, Word reach = ~Word{0}) const {
    // A word can hold all 2^lower low outputs. Keep the two inverse
    // masks selected by the least significant bit of the high part.
    // For each high part with a matching right segment, its boundary
    // restricts the last low bit to zero, one or both.
    constexpr Word half = (Word{1} << (1U << (lower - 1))) - 1;
    constexpr Word all = half | (half << (1U << (lower - 1)));
    constexpr Word select[] = {0, half, all ^ half, all};
    const auto index = left_key(a, b, z);
    const auto first = base_.left_.inverse[index];
    Word low[] = {first & all, 0};
    if constexpr(lower == 6)
      low[1] = base_.left_.extra[index];
    else
      low[1] = (first >> (1U << lower)) & all;
    low[0] &= reach;
    low[1] &= reach;
    if(!(low[0] | low[1]))
      return;
    constexpr bool stops = std::is_same_v<std::invoke_result_t<Emit&, Row>, bool>;
    auto append = [&](unsigned high, unsigned allowed) {
      auto mask = low[high & 1] & select[allowed];
      if(!mask)
        return false;
      mask &= keep(high);
      for(; mask; mask &= mask - 1) {
        const auto row = static_cast<Row>((high << lower) | std::countr_zero(mask));
        if constexpr(stops) {
          if(emit(row))
            return true;
        } else {
          emit(row);
        }
      }
      return false;
    };
    const auto key = right_key(a, b, z);
    for(unsigned i = 0; i < (upper == 6 ? 2 : 1); ++i) {
      const auto bits = permit[i] & (i ? base_.right_.extra[key] : base_.right_.inverse[key]);
      if constexpr(!gap) {
        // Group the two assignments sharing the same high part.
        for(auto pairs = (bits | (bits >> 1)) & 0x5555555555555555ULL; pairs; pairs &= pairs - 1) {
          const unsigned start = std::countr_zero(pairs);
          if(append(32 * i + start / 2, (bits >> start) & 3))
            return;
        }
      } else {
        // v includes the right overlap. The middle equation determines
        // which assignments of the remaining bits can precede it.
        for(auto r = bits; r; r &= r - 1) {
          const unsigned v = std::countr_zero(r) + 64 * i;
          if constexpr(!tabled) {
            middle_.each(middle_key(a, b, z), v & 3, [&](unsigned j, unsigned allowed) {
              append((v << (gap - 1)) | j, allowed);
            });
          } else {
            const auto choices = middle_.inverse(middle_key(a, b, z), v & 3);
            for(unsigned j = 0; j < (1U << (gap - 1)); ++j)
              if(append((v << (gap - 1)) | j, (choices >> (2 * j)) & 3))
                return;
          }
        }
      }
    }
  }

public:
  Projection(const RuleTable& rule, EdgeMode edge, unsigned bits, bool bounded = false)
      : base_(rule, edge, bits - gap, false, false) {
    if constexpr(gap)
      middle_.build(rule);
    if constexpr(gap == 4)
      extra_columns_.build(rule);
    links_[0].left.build_inverse(base_.left_, lower, false);
    links_[0].right.build_inverse(base_.right_, upper, true);
    links_[0].build(base_.left_.output, base_.right_.output);
    if(bounded) {
      // The middle group always checks the full equation for Y. The
      // optional ending restrictions on later rows use the two outer
      // groups only, so they may admit some extra support.
      const auto l = base_.left_.endings(lower, false);
      const auto r = base_.right_.endings(upper, true);
      for(unsigned i = 0; i < ending_classes; ++i)
        links_[i + 1].build(l[i], r[i]);
    }
  }

  Row evolve(Row a, Row b, Row c) const {
    if constexpr(!gap) {
      return base_.evolve(a, b, c);
    } else {
      const auto l = base_.left_.image[(base_.low(a, b) << (lower + 1)) | (c & ((2U << lower) - 1))];
      const auto r = base_.right_.image[(right_key(a, b) << (upper + 1)) | (c >> (lower + gap - 1))];
      if(l == invalid || r == invalid)
        return std::numeric_limits<Row>::max();
      const auto m = middle_.image(middle_key(a, b), center(c));
      return static_cast<Row>(l | (m << lower) | (r << (lower + gap)));
    }
  }

  template<class Emit>
  void enumerate(Row a, Row b, Row z, Emit emit) const {
    inverse_if(a, b, z, [](unsigned) { return ~Word{0}; }, emit);
  }

  Mask<Words> inverse(Row a, Row b, Row z) const {
    Mask<Words> out{};
    enumerate(a, b, z, [&](Row y) { out.set(y); });
    return out;
  }

  // Count directly in the two existing inverse indexes. Each segment
  // groups inputs by the two overlap bits, with a bit per private
  // assignment. Across a middle strip, each allowed assignment of its
  // gap+2 inputs selects exactly one lane on each side.
  unsigned inverse_count(Row a, Row b, Row z) const requires (Words <= 512) {
    const auto& left = links_[0].left.reverse[left_key(a,b,z)];
    const auto& right = links_[0].right.reverse[right_key(a,b,z)];
    unsigned count = 0;
    for(unsigned q = 0; q < 4; ++q) {
      const unsigned n = std::popcount(right[q]);
      if constexpr(!gap) {
        count += n * std::popcount(left[q]);
      } else if(n) {
        auto bits = middle_.inverse(middle_key(a,b,z), q);
        for(; bits; bits &= bits-1) {
          const auto inputs = (q << gap) | std::countr_zero(bits);
          count += n * std::popcount(left[inputs & 3]);
        }
      }
    }
    return count;
  }

  // A single exact union of images is cheaper than the Cartesian
  // product of two large domains. At the left edge, only X bits 5
  // and up can affect a later column. The right segment consumes the
  // last seven X bits. For each Y the same X must supply both ends.
  std::vector<Word> image_union(Row m, std::span<const Row> xs, unsigned end = 0) const
      requires (gap > 3) {
    const auto& links = links_[end];
    std::vector<typename Columns::Strip> rows(2*Words);
    for(auto x : xs) {
      auto& set = rows[x >> 5];
      const auto& left = links.joint[base_.low(m, x)];
      for(unsigned u = 0; u < 4; ++u)
        set[u] |= left[1U << u];
    }
    columns().sweep(m, rows);
    std::vector<Word> image(Words);
    const auto right = links.right.support.data() + (right_key(m, 0) << 6);
    // Fold the last seven X bits into a contiguous block first. Doing
    // the transpose once avoids scattered writes for each X value.
    for(unsigned j = 0; j < (1U << gap); ++j) {
      Word local[64]{};
      for(unsigned i = 0; i < 128; ++i) {
        const auto& set = rows[(j << 7) + i];
        if(!(set[0] | set[1] | set[2] | set[3]))
          continue;
        const auto* support = right + (i << 6);
        Word union_by_overlap[16] = {};
        for(unsigned d = 1; d < 16; ++d)
          union_by_overlap[d] = union_by_overlap[d & (d-1)] | set[std::countr_zero(d)];
        for(unsigned y = 0; y < 64; ++y)
          local[y] |= union_by_overlap[support[y]];
      }
      for(unsigned y = 0; y < 64; ++y)
        image[(y << gap) | j] = local[y];
    }
    return image;
  }

  // Advance an already materialized image by one deterministic link.
  void map_image(std::vector<Word>& image, Row a, Row b) const requires (gap > 3) {
    std::vector<Word> next(Words);
    // Many full rows use the same middle cells with these fixed A,B.
    std::array<Row, 4U << gap> mid;
    for(unsigned j = 0; j < mid.size(); ++j)
      mid[j] = middle_.image(middle_key(a,b), j);
    const auto* left = base_.left_.image.data() + (base_.low(a,b) << (lower+1));
    const auto* right = base_.right_.image.data() + (right_key(a,b) << (upper+1));
    for(unsigned i = 0; i < Words; ++i)
      for(auto ys = image[i]; ys; ys &= ys-1) {
        const auto y = 64*i + std::countr_zero(ys);
        const auto l = left[y & 127], r = right[y >> (lower+gap-1)];
        if(l != invalid && r != invalid)
          next[(r << gap) | mid[center(y)]] |= Word{1} << l;
      }
    image.swap(next);
  }

  // For a large product of domains, form the image of the entire
  // source once. Each hidden phase then adds a deterministic map.
  // Keep the scalar tests for short lists and forced endings.
  template <class Map>
  bool sweep(Row m, std::span<const Row> xs, std::span<const Row> dest, std::vector<Row>& kept,
             unsigned end, Map map) const requires (gap > 3) {
    if(xs.size() * dest.size() <= 384 * Words)
      return false;
    auto image = image_union(m, xs, end);
    map(image);
    for(auto y : dest)
      if((image[y / 64] >> (y % 64)) & 1U)
        kept.push_back(y);
    return true;
  }

  // Append each target in dest that some X in xs reaches through both
  // links, as in through(). After the columns down to some position only
  // the bits of X and of the target above it matter. Walk both sorted
  // lists by shared high bits, keeping the ranges of X still possible.
  // One test then settles every pair below two prefixes.
  class PrefixJoin {
    struct Range { std::uint32_t begin, end; unsigned state; };
    const Projection& table;
    const Index &left, &right;
    const Row m, a, b;
    const Row* xs;
    std::vector<Row>& out;
    const bool filter;
    const unsigned ab, mm;
    // One list per column. A list is at most as long as xs.
    std::array<std::vector<Range>, gap + 1>& ranges;

    static unsigned overlaps(const std::array<Choices, 4>& f, const Choices& g) {
#if defined(__aarch64__) && defined(__ARM_NEON)
      const uint32x4_t weight = {1, 2, 4, 8};
      const auto v = vld1q_u32(g.data());
      auto acc = vandq_u32(vtstq_u32(vld1q_u32(f[0].data()), v), weight);
      acc = vorrq_u32(acc, vandq_u32(vtstq_u32(vld1q_u32(f[1].data()), v), vshlq_n_u32(weight, 4)));
      acc = vorrq_u32(acc, vandq_u32(vtstq_u32(vld1q_u32(f[2].data()), v), vshlq_n_u32(weight, 8)));
      acc = vorrq_u32(acc, vandq_u32(vtstq_u32(vld1q_u32(f[3].data()), v), vshlq_n_u32(weight, 12)));
      return vaddvq_u32(acc);
#else
      unsigned mask = 0;
      for(unsigned d = 0; d < 4; ++d)
        for(unsigned q = 0; q < 4; ++q)
          mask |= ((f[d][q] & g[q]) != 0) << (4 * d + q);
      return mask;
#endif
    }
    unsigned step(unsigned j, unsigned triple, unsigned bit, unsigned state) const {
      return Columns::pull(table.columns().column(mm, j)[128 * triple + goal(j, bit)], state);
    }
    // The triples of A and B at this column and the requested output.
    unsigned goal(unsigned j, unsigned bit) const {
      return 2 * ((((ab >> (gap + 2 + j)) & 7) << 3) | ((ab >> j) & 7)) + bit;
    }
    // The columns of the lowest group. State already fixes the rest.
    bool finish(Row x, Row z, unsigned state) const {
      return state & overlaps(left.forward[table.base_.low(m, x)], table.links_[0].left.reverse[table.left_key(a, b, z)]);
    }
    // The ranges for column j split further by one bit of X.
    template <class Visit> bool split(const Range& r, unsigned j, Visit visit) const {
      const unsigned at = lower - 1 + j;
      for(auto begin = r.begin; begin != r.end;) {
        auto end = r.end;
        const auto same = [&](std::uint32_t i) { return !(((xs[i] ^ xs[begin]) >> at) & 1); };
        if(!same(end - 1)) {
          auto lo = begin, hi = end - 1;
          while(hi - lo > 1) {
            const auto mid = lo + (hi - lo) / 2;
            (same(mid) ? lo : hi) = mid;
          }
          end = hi;
        }
        if(visit(Range{begin, end, r.state}))
          return true;
        begin = end;
      }
      return false;
    }
    // For a single target stop at the first witness.
    bool any(Range r, unsigned j, Row z) const {
      if(!j) {
        for(auto i = r.begin; i != r.end; ++i)
          if(finish(xs[i], z, r.state))
            return true;
        return false;
      }
      --j;
      return split(r, j, [&](Range next) {
        next.state = step(j, (xs[next.begin] >> (lower - 1 + j)) & 7, (z >> (lower + j)) & 1, r.state);
        return next.state && any(next, j, z);
      });
    }
    void walk(unsigned j, const Row* begin, const Row* end, unsigned allowed) {
      const auto& list = ranges[j];
      if(end - begin == 1 || !j) {
        for(; begin != end; ++begin) {
          const Row z = *begin;
          if(filter && !table.direct(a, b, z))
            continue;
          for(const auto& r : list)
            if(any(r, j, z)) {
              out.push_back(z);
              break;
            }
        }
        return;
      }
      --j;
      const unsigned at = lower + j;
      const auto* middle = std::partition_point(begin, end, [&](Row z) { return !((z >> at) & 1); });
      for(unsigned bit = 0; bit < 2; ++bit) {
        const auto *from = bit ? middle : begin, *to = bit ? end : middle;
        if(from == to)
          continue;
        const auto pass = filter ? table.columns().single(ab >> (gap + 2), j)[2 * ((ab >> j) & 7) + bit][allowed] : 15U;
        if(!pass)
          continue;
        auto& next = ranges[j];
        next.clear();
        for(const auto& r : list)
          split(r, j, [&](Range part) {
            part.state = step(j, (xs[part.begin] >> (lower - 1 + j)) & 7, bit, r.state);
            if(part.state)
              next.push_back(part);
            return false;
          });
        if(!next.empty())
          walk(j, from, to, pass);
      }
    }

  public:
    PrefixJoin(const Projection& table, Row m, std::span<const Row> xs, Row a, Row b,
               std::vector<Row>& out, unsigned end, bool filter, std::array<std::vector<Range>, gap + 1>& ranges)
        : table(table), left(table.links_[end].left), right(table.links_[end].right), m(m), a(a), b(b),
          xs(xs.data()), out(out), filter(filter), ab(middle_key(a, b)), mm(center(m)), ranges(ranges) {}
    static auto& storage() {
      static thread_local std::array<std::vector<Range>, gap + 1> store;
      return store;
    }
    void run(std::size_t count, std::span<const Row> targets) {
      constexpr unsigned top = lower + gap;
      auto& list = ranges[gap];
      const auto *z = targets.data(), *last = z + targets.size();
      while(z != last) {
        const auto high = *z >> top;
        auto* stop = z + 1;
        while(stop != last && *stop >> top == high)
          ++stop;
        const auto allowed = filter ? unsigned{table.links_[0].right.support[table.right_key(a, b, *z)]} : 15U;
        if(allowed) {
          list.clear();
          for(std::size_t i = 0; i < count;) {
            const auto prefix = xs[i] >> (top - 1);
            auto k = i + 1;
            while(k < count && xs[k] >> (top - 1) == prefix)
              ++k;
            const auto state = overlaps(right.forward[table.right_key(m, xs[i])],
                                        table.links_[0].right.reverse[table.right_key(a, b, *z)]);
            if(state)
              list.push_back({static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(k), state});
            i = k;
          }
          if(!list.empty())
            walk(gap, z, stop, allowed);
        }
        z = stop;
      }
    }
  };
  void through_all(Row m, std::span<const Row> xs, Row a, Row b, std::span<const Row> dest,
                   std::vector<Row>& out, unsigned end, bool filter) const requires (gap > 3) {
    PrefixJoin(*this, m, xs, a, b, out, end, filter, PrefixJoin::storage()).run(xs.size(), dest);
  }

  // Is there a U producing the requested Y?
  bool direct(Row m, Row x, Row y, unsigned end = 0) const {
    const auto l = links_[end].left.support[left_key(m, x, y)];
    const auto r = links_[end].right.support[right_key(m, x, y)];
    if constexpr(gap > 3)
      if(!l || !r)
        return false;
    if constexpr(gap)
      return l & middle_.possible(middle_key(m, x, y), r);
    return l & r;
  }

  // Does some Y satisfy BOTH transfers for fixed X,Z?
  bool through(Row m, Row x, Row a, Row b, Row z, unsigned end = 0) const {
    const auto& l = links_[end].left.forward[base_.low(m, x)];
    const auto& r = links_[end].right.forward[right_key(m, x)];
    const auto& u = links_[0].left.reverse[left_key(a, b, z)];
    const auto& v = links_[0].right.reverse[right_key(a, b, z)];
#if defined(__aarch64__) && defined(__ARM_NEON)
    if constexpr(!gap && Neon) {
      // Each nonzero test is one choice of the two shared V bits.
      // Intersect both halves before reducing over U or V.
      if constexpr(sizeof(Lane) == 4) {
        const auto low = std::bit_cast<uint32x4_t>(u), high = std::bit_cast<uint32x4_t>(v);
        auto hits = vdupq_n_u32(0);
        for(int i = 0; i < 4; ++i) {
          const auto left = vtstq_u32(std::bit_cast<uint32x4_t>(l[i]), low);
          const auto right = vtstq_u32(std::bit_cast<uint32x4_t>(r[i]), high);
          hits = vorrq_u32(hits, vandq_u32(left, right));
        }
        return vmaxvq_u32(hits) != 0;
      } else {
        const auto low = std::bit_cast<uint16x4_t>(u), high = std::bit_cast<uint16x4_t>(v);
        auto hits = vdup_n_u16(0);
        for(int i = 0; i < 4; ++i) {
          const auto left = vtst_u16(std::bit_cast<uint16x4_t>(l[i]), low);
          const auto right = vtst_u16(std::bit_cast<uint16x4_t>(r[i]), high);
          hits = vorr_u16(hits, vand_u16(left, right));
        }
        return vmaxv_u16(hits) != 0;
      }
    }
#endif
#if defined(__AVX2__)
    // Each lane represents a particular (U overlap, Y overlap).
    // A lane is impossible if EITHER segment has no matching output.
    // With 32-bit lanes, compare the two groups of eight in parallel.
    auto repeat = [](const Choices& c) {
      if constexpr(sizeof(Lane) == 4)
        return _mm256_broadcastsi128_si256(std::bit_cast<__m128i>(c));
      else
        return _mm256_set1_epi64x(std::bit_cast<std::int64_t>(c));
    };
    auto empty = [](const Choices* choices, __m256i allowed) {
      const auto f = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(choices));
      const auto matched = _mm256_and_si256(f, allowed);
      if constexpr(sizeof(Lane) == 4)
        return _mm256_cmpeq_epi32(matched, _mm256_setzero_si256());
      else
        return _mm256_cmpeq_epi16(matched, _mm256_setzero_si256());
    };
    const auto us = repeat(u), vs = repeat(v);
    if constexpr(gap) {
      // For separated groups the middle cells need both masks.
      static_assert(sizeof(Lane) == 4);
      auto overlaps = [&](const Choices* choices, __m256i allowed) {
        auto missing = [&](unsigned start) {
          const auto z = empty(choices + start, allowed);
          return _mm256_movemask_ps(_mm256_castsi256_ps(z));
        };
        return 65535U ^ (missing(0) | (missing(2) << 8));
      };
      // The background edge frequently rules out every overlap.
      const auto right = overlaps(r.data(), vs);
      if(!right)
        return false;
      return middle_.join(middle_key(m, x), middle_key(a, b, z), overlaps(l.data(), us), right);
    }
    auto blocked = [&](unsigned start) {
      return _mm256_or_si256(empty(l.data() + start, us), empty(r.data() + start, vs));
    };
    auto absent = blocked(0);
    if constexpr(sizeof(Lane) == 4)
      absent = _mm256_and_si256(absent, blocked(2));
    return _mm256_movemask_epi8(absent) != -1;
#else
#if defined(__ARM_NEON)
    // 13 bits and up (middle cells). Narrower rows returned above.
    if constexpr(gap && Neon) {
    // Bit 4d+q is set when forward[d][q] & reverse[q] is nonzero,
    // exactly as in the portable code below.
    auto overlaps = [](const std::array<Choices, 4>& forward, const Choices& reverse) -> unsigned {
      if constexpr(sizeof(Lane) == 4) {
        const auto rv = vld1q_u32(reverse.data());
        const uint32x4_t weight = {1, 2, 4, 8};
        auto acc = vandq_u32(vtstq_u32(vld1q_u32(forward[0].data()), rv), weight);
        acc = vorrq_u32(acc, vandq_u32(vtstq_u32(vld1q_u32(forward[1].data()), rv), vshlq_n_u32(weight, 4)));
        acc = vorrq_u32(acc, vandq_u32(vtstq_u32(vld1q_u32(forward[2].data()), rv), vshlq_n_u32(weight, 8)));
        acc = vorrq_u32(acc, vandq_u32(vtstq_u32(vld1q_u32(forward[3].data()), rv), vshlq_n_u32(weight, 12)));
        return vaddvq_u32(acc);
      } else {
        const auto rv = vld1_u16(reverse.data());
        const auto both = vcombine_u16(rv, rv);
        const uint16x8_t weight = {1, 2, 4, 8, 16, 32, 64, 128};
        const auto a = vandq_u16(vtstq_u16(vcombine_u16(vld1_u16(forward[0].data()), vld1_u16(forward[1].data())), both), weight);
        const auto b = vandq_u16(vtstq_u16(vcombine_u16(vld1_u16(forward[2].data()), vld1_u16(forward[3].data())), both), weight);
        return vaddvq_u16(a) | (static_cast<unsigned>(vaddvq_u16(b)) << 8);
      }
    };
    const auto right = overlaps(r, v);
#if defined(RLIFE_NEON_CHECK)
    auto scalar = [](const auto& forward, const auto& reverse) {
      unsigned mask = 0;
      for(unsigned d = 0; d < 4; ++d)
        for(unsigned q = 0; q < 4; ++q)
          mask |= ((forward[d][q] & reverse[q]) != 0) << (4 * d + q);
      return mask;
    };
    if(right != scalar(r, v) || overlaps(l, u) != scalar(l, u))
      std::abort();
    ++neon_checks;
#endif
    if(!right)
      return false;
    const auto left = overlaps(l, u);
    return middle_.join(middle_key(m, x), middle_key(a, b, z), left, right);
    }
#endif
    auto overlaps = [](const auto& forward, const auto& reverse) {
      unsigned mask = 0;
      for(unsigned d = 0; d < 4; ++d)
        for(unsigned q = 0; q < 4; ++q)
          mask |= ((forward[d][q] & reverse[q]) != 0) << (4 * d + q);
      return mask;
    };
    const auto left = overlaps(l, u), right = overlaps(r, v);
    if constexpr(gap)
      return middle_.join(middle_key(m, x), middle_key(a, b, z), left, right);
    return left & right;
#endif
  }

  // Everything any X in a list can produce, projected separately to the
  // low outputs and to the right segment. Siblings share their source
  // list, so a parent computes this once.
  struct Reach {
    Word low;
    HighMask permit;
  };
  Reach reach(Row m, std::span<const Row> xs, unsigned end) const {
    Reach out{};
    for(auto x : xs) {
      out.low |= links_[end].joint[base_.low(m, x)][15];
      const auto& mask = links_[end].right.allowed[right_key(m, x)];
      out.permit[0] |= mask[0];
      out.permit[1] |= mask[1];
    }
    return out;
  }

  // Append each Z in dest passing through() with the UNION of the masks of
  // all X. This is necessary for some X to work and exact for a single X.
  // Most targets of a changed link fail here, at the cost of one test.
#if defined(__aarch64__) && defined(__ARM_NEON)
  static constexpr bool batched = Neon && tabled;
#else
  static constexpr bool batched = false;
#endif
  void candidates(Row m, std::span<const Row> xs, Row a, Row b, std::span<const Row> dest,
                  std::vector<Row>& out, unsigned end) const requires (batched) {
#if defined(__aarch64__) && defined(__ARM_NEON)
    using Vector = std::conditional_t<sizeof(Lane) == 4, uint32x4_t, uint16x4_t>;
    Vector l[4]{}, r[4]{};
    for(auto x : xs) {
      const auto& f = links_[end].left.forward[base_.low(m, x)];
      const auto& g = links_[end].right.forward[right_key(m, x)];
      for(int i = 0; i < 4; ++i) {
        l[i] |= std::bit_cast<Vector>(f[i]);
        r[i] |= std::bit_cast<Vector>(g[i]);
      }
    }
    const auto* us = links_[0].left.reverse.data() + left_key(a, b, 0);
    const auto* vs = links_[0].right.reverse.data() + right_key(a, b, 0);
    constexpr unsigned low = (1U << lower) - 1;
    if constexpr(!gap) {
      for(auto z : dest) {
        const auto u = std::bit_cast<Vector>(us[z & low]), v = std::bit_cast<Vector>(vs[z >> lower]);
        if constexpr(sizeof(Lane) == 4) {
          auto hits = vandq_u32(vtstq_u32(l[0], u), vtstq_u32(r[0], v));
          for(int i = 1; i < 4; ++i)
            hits = vorrq_u32(hits, vandq_u32(vtstq_u32(l[i], u), vtstq_u32(r[i], v)));
          if(vmaxvq_u32(hits))
            out.push_back(z);
        } else {
          auto hits = vand_u16(vtst_u16(l[0], u), vtst_u16(r[0], v));
          for(int i = 1; i < 4; ++i)
            hits = vorr_u16(hits, vand_u16(vtst_u16(l[i], u), vtst_u16(r[i], v)));
          if(vmaxv_u16(hits))
            out.push_back(z);
        }
      }
    } else {
      static_assert(sizeof(Lane) == 4);
      const uint32x4_t weight = {1, 2, 4, 8};
      auto overlaps = [&](const Vector* f, Vector g) -> unsigned {
        auto acc = vandq_u32(vtstq_u32(f[0], g), weight);
        acc = vorrq_u32(acc, vandq_u32(vtstq_u32(f[1], g), vshlq_n_u32(weight, 4)));
        acc = vorrq_u32(acc, vandq_u32(vtstq_u32(f[2], g), vshlq_n_u32(weight, 8)));
        acc = vorrq_u32(acc, vandq_u32(vtstq_u32(f[3], g), vshlq_n_u32(weight, 12)));
        return vaddvq_u32(acc);
      };
      typename Center::Image image{};
      bool gathered = false;
      // The lists are sorted. Runs of Z share their right segment.
      unsigned high = ~0U, right = 0;
      const auto middle = middle_key(a, b, 0);
      for(auto z : dest) {
        if(const unsigned next = z >> (lower + gap); next != high) {
          high = next;
          right = overlaps(r, std::bit_cast<Vector>(vs[high]));
        }
        if(!right)
          continue;
        const auto left = overlaps(l, std::bit_cast<Vector>(us[z & low]));
        if(!left)
          continue;
        if(!gathered) {
          gathered = true;
          for(auto x : xs)
            middle_.gather(image, middle_key(m, x));
        }
        if(middle_.join(image, middle | ((z >> lower) & ((1U << gap) - 1)), left, right))
          out.push_back(z);
      }
    }
#endif
  }

  // The merged masks of a source list, to test single targets later.
#if defined(__aarch64__) && defined(__ARM_NEON)
  struct Sources {
    using Vector = std::conditional_t<sizeof(Lane) == 4, uint32x4_t, uint16x4_t>;
    Vector l[4], r[4];
    std::conditional_t<gap != 0, typename Middle<gap ? (tabled ? gap : 4) : 1>::Image, Empty> image;
  };
  Sources sources(Row m, std::span<const Row> xs) const requires (batched) {
    using Vector = typename Sources::Vector;
    Sources out{};
    for(auto x : xs) {
      const auto& f = links_[0].left.forward[base_.low(m, x)];
      const auto& g = links_[0].right.forward[right_key(m, x)];
      for(int i = 0; i < 4; ++i) {
        out.l[i] |= std::bit_cast<Vector>(f[i]);
        out.r[i] |= std::bit_cast<Vector>(g[i]);
      }
      if constexpr(gap)
        middle_.gather(out.image, middle_key(m, x));
    }
    return out;
  }
  // through() for the union of the sources. Exact for a single source.
  bool meets(const Sources& s, Row a, Row b, Row z) const requires (batched) {
    using Vector = typename Sources::Vector;
    const auto u = std::bit_cast<Vector>(links_[0].left.reverse[left_key(a, b, z)]);
    const auto v = std::bit_cast<Vector>(links_[0].right.reverse[right_key(a, b, z)]);
    if constexpr(gap) {
      const uint32x4_t weight = {1, 2, 4, 8};
      auto overlaps = [&](const Vector* f, Vector g) -> unsigned {
        auto acc = vandq_u32(vtstq_u32(f[0], g), weight);
        acc = vorrq_u32(acc, vandq_u32(vtstq_u32(f[1], g), vshlq_n_u32(weight, 4)));
        acc = vorrq_u32(acc, vandq_u32(vtstq_u32(f[2], g), vshlq_n_u32(weight, 8)));
        acc = vorrq_u32(acc, vandq_u32(vtstq_u32(f[3], g), vshlq_n_u32(weight, 12)));
        return vaddvq_u32(acc);
      };
      const auto right = overlaps(s.r, v);
      return right && middle_.join(s.image, middle_key(a, b, z), overlaps(s.l, u), right);
    } else if constexpr(sizeof(Lane) == 4) {
      auto hits = vandq_u32(vtstq_u32(s.l[0], u), vtstq_u32(s.r[0], v));
      for(int i = 1; i < 4; ++i)
        hits = vorrq_u32(hits, vandq_u32(vtstq_u32(s.l[i], u), vtstq_u32(s.r[i], v)));
      return vmaxvq_u32(hits) != 0;
    } else {
      auto hits = vand_u16(vtst_u16(s.l[0], u), vtst_u16(s.r[0], v));
      for(int i = 1; i < 4; ++i)
        hits = vorr_u16(hits, vand_u16(vtst_u16(s.l[i], u), vtst_u16(s.r[i], v)));
      return vmaxv_u16(hits) != 0;
    }
  }
#endif

  // Three consecutive links with two hidden outputs. The six shared
  // bits at the split belong to U, V and W, two bits per row.
  //
  // F(a,b,U) = V, F(c,d,V) = W, F(e,f,W) = z, for some b in bs.
  //
  // Fix the W overlap. On each side independently, pull the allowed
  // W segments back to a union of V segments, indexed by V overlap.
  // The first transfer supplies U overlap and the SAME b to both sides.
  // This avoids enumerating the product of left and right W segments.
  bool triple(Row a, std::span<const Row> bs, Row c, Row d, Row e, Row f, Row z) const {
    if constexpr(gap) {
      // A separate middle segment must also agree. Materialize only
      // W supported by the two last equations, with exact middle bits.
      bool found = false;
      materialize(c, {&d, 1}, e, f, z, [&](Row w) {
        if(!found)
          found = std::ranges::any_of(bs, [&](Row b) { return through(a, b, c, d, w); });
      });
      return found;
    } else {
      const auto& rel = links_[0];
      const auto& low = rel.left.reverse[left_key(e, f, z)];
      const auto& high = rel.right.reverse[right_key(e, f, z)];
      const auto* l = rel.left.reverse.data() + left_key(c, d, 0);
      const auto* r = rel.right.reverse.data() + right_key(c, d, 0);
      for(unsigned w = 0; w < 4; ++w) {
        if(!low[w] || !high[w])
          continue;
#if defined(__AVX2__)
        if constexpr(Words == 16) {
          static_assert(sizeof(Lane) == 2);
          // For this W overlap, pull each half of the compatible W
          // values back to V. Each inverse has four 16-bit lanes, one
          // per V overlap. Keep the U overlap until both sides agree.
          Word vl = 0, vr = 0;
          for(unsigned x = low[w]; x; x &= x-1)
            vl |= std::bit_cast<Word>(l[std::countr_zero(x) + ((w&1) << (lower-1))]);
          if(!vl)
            continue;
          for(unsigned x = high[w]; x; x &= x-1)
            vr |= std::bit_cast<Word>(r[2*std::countr_zero(x) + (w>>1)]);
          if(!vr)
            continue;
          const auto blocked = [](const auto& rows, Word bits) {
            const auto f = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(rows.data()));
            return _mm256_cmpeq_epi16(_mm256_and_si256(f, _mm256_set1_epi64x(bits)), _mm256_setzero_si256());
          };
          for(auto b : bs) {
            const auto left = blocked(rel.left.forward[base_.low(a, b)], vl);
            const auto right = blocked(rel.right.forward[right_key(a, b)], vr);
            if(_mm256_movemask_epi8(_mm256_or_si256(left, right)) != -1)
              return true;
          }
          continue;
        }
#endif
        Choices vl{}, vr{};
        for(auto x = low[w]; x; x &= x-1) {
          const auto& mask = l[std::countr_zero(x) + ((w&1) << (lower-1))];
          for(unsigned q = 0; q < 4; ++q)
            vl[q] |= mask[q];
        }
        for(auto x = high[w]; x; x &= x-1) {
          const auto& mask = r[2*std::countr_zero(x) + (w>>1)];
          for(unsigned q = 0; q < 4; ++q)
            vr[q] |= mask[q];
        }
        for(auto b : bs) {
          const auto& lf = rel.left.forward[base_.low(a, b)];
          const auto& rf = rel.right.forward[right_key(a, b)];
          for(unsigned u = 0; u < 4; ++u)
            for(unsigned v = 0; v < 4; ++v)
              if((lf[u][v] & vl[v]) && (rf[u][v] & vr[v]))
                return true;
        }
      }
      return false;
    }
  }

  bool chain(Row a, std::span<const Row> bs, Row c, Row d, Row e, Row f,
             std::span<const Row> targets) const {
    for(auto z : targets)
      if(triple(a, bs, c, d, e, f, z))
        return true;
    return false;
  }

  // When Z is committed we need the surviving Y rows themselves.
  // For fixed right Y, first determine which U overlaps work there,
  // then collect every matching left output before emitting a row.
  template <class Emit>
  void materialize(Row m, std::span<const Row> xs, Row a, Row b, Row z, Emit emit, unsigned end = 0,
                   std::vector<Word>* image_cache = nullptr, const Reach* shared = nullptr) const {
    if constexpr(gap > 3) {
      if(image_cache && !image_cache->empty()) {
        inverse_if(a, b, z, [&](unsigned high) { return (*image_cache)[high]; }, emit);
        return;
      }
    }
    const auto& links = links_[end];
    auto support = [&](unsigned pair, unsigned middle, unsigned high) {
      auto d = links.right.support[(pair << upper) | (high >> gap)];
      if constexpr(gap)
        d = middle_.possible((middle << gap) | (high & ((1U << gap) - 1)), d);
      return d;
    };
    if(xs.size() == 1) {
      const auto x = xs[0];
      const auto& low = links.joint[base_.low(m, x)];
      const auto pair = right_key(m, x), middle = middle_key(m, x);
      inverse_if(a, b, z, [&](unsigned high) { return low[support(pair, middle, high)]; },
                 emit, links.right.allowed[pair], low[15]);
      return;
    }
    // With middle cells, a single right input can lead to several
    // middle assignments. Skip it if no source X can produce it.
    // The test below still requires both sides to use the same X.
    HighMask permit{~Word{0}, ~Word{0}};
    if(shared) {
      permit = shared->permit;
    } else if constexpr(gap) {
      permit = {};
      for(auto x : xs) {
        const auto& mask = links.right.allowed[right_key(m, x)];
        permit[0] |= mask[0];
        permit[1] |= mask[1];
      }
    }
    if constexpr(gap > 3) {
      if(xs.size() > 256) {
        // Count compatible high parts without enumerating the low
        // assignments. A sparse inverse still favors direct lookup.
        std::size_t groups = 0;
        inverse_if(a, b, z, [&](unsigned) { ++groups; return Word{0}; }, [](Row) {}, permit);
        if(!groups)
          return;
        if(groups * xs.size() > 8 * Words) {
          auto image = image_union(m, xs, end);
          inverse_if(a, b, z, [&](unsigned high) { return image[high]; }, emit, permit);
          if(image_cache)
            image_cache->swap(image);
          return;
        }
      }
    }
    inverse_if(a, b, z, [&](unsigned high) {
      Word ok = 0;
      for(auto x : xs)
        ok |= links.joint[base_.low(m, x)][support(right_key(m, x), middle_key(m, x), high)];
      return ok;
    }, emit, permit, shared ? shared->low : ~Word{0});
  }
};

// One-word domains also allow the projected algorithm to be checked
// on tiny problems whose complete physical boards can be enumerated.
template <bool Neon> class Projection<1, Neon> : public Table<1> {
public:
  static constexpr bool batched = false;
  using Table<1>::Table;

  unsigned inverse_count(Row a, Row b, Row z) const { return inverse(a,b,z).count(); }

  template <class Emit>
  void enumerate(Row a, Row b, Row z, Emit emit) const {
    inverse(a, b, z).each([&](Row y) {
      emit(y);
      return false;
    });
  }

  bool direct(Row m, Row x, Row y, unsigned end = 0) const {
    return out(m, x, end).contains(y);
  }

  bool through(Row m, Row x, Row a, Row b, Row z, unsigned end = 0) const {
    return !(out(m, x, end) & inverse(a, b, z)).empty();
  }

  bool triple(Row a, std::span<const Row> bs, Row c, Row d, Row e, Row f, Row z) const {
    return inverse(e, f, z).each([&](Row w) {
      return std::ranges::any_of(bs, [&](Row b) { return through(a, b, c, d, w); });
    });
  }

  template <class Emit>
  void materialize(Row m, std::span<const Row> xs, Row a, Row b, Row z, Emit emit, unsigned end = 0) const {
    Mask<1> image{};
    for(auto x : xs)
      image |= out(m, x, end);
    (image & inverse(a, b, z)).each([&](Row y) {
      emit(y);
      return false;
    });
  }
};

} // namespace rlife::llsss::rows
