#pragma once

#include "row_cycle.hpp"
#include "wide_middle.hpp"

#include <span>

#if defined(__AVX2__) || defined(__BMI2__)
#include <immintrin.h>
#endif
#if defined(__aarch64__) && defined(__ARM_NEON)
#include <arm_neon.h>
#endif

namespace rlife::llsss::rows {

// At 13 to 15 bits split off up to three output cells between the
// outer groups. Each group then has exactly six output cells. A and B
// supply 3 to 5 known inputs each. The U and Y overlap assignments on
// the two cuts are coupled by the middle equation.
template <unsigned Gap> class Middle {
  static_assert(Gap >= 1 && Gap <= 3);
  static constexpr unsigned w = 1U << Gap, n = 4 * w;
  // Each end has 16 choices of (Y pair, U pair). With three
  // outputs the pairs leave one interior Y bit between them. Keep
  // the two values separate so both equations use the same bit.
  static constexpr unsigned planes = Gap == 3 ? 2 : 1;
  using Block = std::array<Word, Gap == 1 ? 1 : 4>;
  std::array<std::uint8_t, n * n * n> image_{};
  std::array<std::uint32_t, n * n * w> inverse_{};
  std::array<std::array<std::uint8_t, 16>, n * n * w> left_{};
  std::array<std::array<Word, planes>, n * n * w> reverse_{};
  alignas(32) std::array<std::array<Block, planes>, n * n> forward_{};
  std::array<Word, Gap == 1 ? 256 : 16> spread_{};

public:
  // ab packs the two groups of Gap+2 inputs. The low Gap bits of
  // abz hold the requested output at the middle cells.
  void build(const RuleTable& rule) {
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
        inverse_[key] |= 1U << c;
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
          const auto inner = Gap == 3 ? (c >> 2) & 1U : 0;
          reverse_[key][inner] |= Word{0x1111} << (16 * hi + lo);
          // The first equation fixes all but the two outer Y bits.
          // The low bit can vary within a lane, the high bit selects
          // between lanes two apart. Union over any interior U bit.
          const auto middle = Gap == 3 ? (y >> 1) & 1U : 0;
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

  bool join(unsigned mx, unsigned abz, unsigned left, unsigned right) const {
    if constexpr(Gap == 1) {
      const Word mask = left * 0x0001000100010001ULL;
      const auto match = spread_[right & 255] | (spread_[right >> 8] << 32);
      return (mask & match & reverse_[abz][0] & forward_[mx][0][0]) != 0;
    } else {
#if defined(__AVX2__)
      const auto bits = _mm256_setr_epi16(1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048,
                                          4096, 8192, 16384, -32768);
      const auto lanes = _mm256_and_si256(_mm256_set1_epi16(right), bits);
      const auto absent = _mm256_cmpeq_epi16(lanes, _mm256_setzero_si256());
      const auto allowed = _mm256_andnot_si256(absent, _mm256_set1_epi16(left));
      auto valid = _mm256_setzero_si256();
      for(unsigned j = 0; j < planes; ++j) {
        const auto f = _mm256_load_si256(reinterpret_cast<const __m256i*>(forward_[mx][j].data()));
        const auto r = _mm256_set1_epi64x(reverse_[abz][j]);
        valid = _mm256_or_si256(valid, _mm256_and_si256(f, r));
      }
      return !_mm256_testz_si256(valid, allowed);
#else
      Word valid = 0;
      for(unsigned j = 0; j < planes; ++j) {
        Word match = 0;
        for(unsigned d = 0; d < 4; ++d)
          match |= spread_[(right >> (4 * d)) & 15] & forward_[mx][j][d];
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
template <unsigned Words> class Projection {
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
  using Center = std::conditional_t<(gap > 3), WideMiddle<gap>, Middle<gap>>;
  [[no_unique_address]] std::conditional_t<gap != 0, Center, Empty> middle_;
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

  template <class Filter, class Emit>
  void inverse_if(Row a, Row b, Row z, Filter keep, Emit emit,
                  const HighMask& permit = {~Word{0}, ~Word{0}}) const {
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
    if(!(low[0] | low[1]))
      return;
    auto append = [&](unsigned high, unsigned allowed) {
      auto mask = low[high & 1] & select[allowed];
      if(!mask)
        return;
      mask &= keep(high);
      for(; mask; mask &= mask - 1)
        emit(static_cast<Row>((high << lower) | std::countr_zero(mask)));
    };
    const auto key = right_key(a, b, z);
    for(unsigned i = 0; i < (upper == 6 ? 2 : 1); ++i) {
      const auto bits = permit[i] & (i ? base_.right_.extra[key] : base_.right_.inverse[key]);
      if constexpr(!gap) {
        // Group the two assignments sharing the same high part.
        for(auto pairs = (bits | (bits >> 1)) & 0x5555555555555555ULL; pairs; pairs &= pairs - 1) {
          const unsigned start = std::countr_zero(pairs);
          append(32 * i + start / 2, (bits >> start) & 3);
        }
      } else {
        // v includes the right overlap. The middle equation determines
        // which assignments of the remaining bits can precede it.
        for(auto r = bits; r; r &= r - 1) {
          const unsigned v = std::countr_zero(r) + 64 * i;
          if constexpr(gap > 3) {
            middle_.each(middle_key(a, b, z), v & 3, [&](unsigned j, unsigned allowed) {
              append((v << (gap - 1)) | j, allowed);
            });
          } else {
            const auto choices = middle_.inverse(middle_key(a, b, z), v & 3);
            for(unsigned j = 0; j < (1U << (gap - 1)); ++j)
              append((v << (gap - 1)) | j, (choices >> (2 * j)) & 3);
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

  // A single exact union of images is cheaper than the Cartesian
  // product of two large domains. At the left edge, only X bits 5
  // and up can affect a later column. The right segment consumes the
  // last seven X bits. For each Y the same X must supply both ends.
  std::vector<Word> image_union(Row m, std::span<const Row> xs, unsigned end = 0) const
      requires (gap > 3) {
    const auto& links = links_[end];
    std::vector<typename Center::Strip> rows(2*Words);
    for(auto x : xs) {
      auto& set = rows[x >> 5];
      const auto& left = links.joint[base_.low(m, x)];
      for(unsigned u = 0; u < 4; ++u)
        set[u] |= left[1U << u];
    }
    middle_.sweep(m, rows);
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
    if constexpr(!gap) {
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
                   std::vector<Word>* image_cache = nullptr) const {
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
                 emit, links.right.allowed[pair]);
      return;
    }
    // With middle cells, a single right input can lead to several
    // middle assignments. Skip it if no source X can produce it.
    // The test below still requires both sides to use the same X.
    HighMask permit{~Word{0}, ~Word{0}};
    if constexpr(gap) {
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
    }, emit, permit);
  }
};

// One-word domains also allow the projected algorithm to be checked
// on tiny problems whose complete physical boards can be enumerated.
template <> class Projection<1> : public Table<1> {
public:
  using Table<1>::Table;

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
