#pragma once

#include "geometry_acceptance.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#if defined(__AVX2__) || defined(__BMI2__)
#include <immintrin.h>
#endif

namespace rlife::llsss {

// A column symbol holds one bit per selected flattened row, oldest first.
// A cut between adjacent columns carries a *set* of pairs ab. On an edge
// between two old slice leaves, bit abc permits the step ab -> bc. For
// three rows these are a 64-bit state set and a 512-bit relation.
template <unsigned K> class BoundaryRelation {
  static_assert(K >= 1 && K <= 3);

public:
  static constexpr unsigned radix = 1U << K;
  static constexpr unsigned state_count = radix * radix;
  static constexpr unsigned edge_count = state_count * radix;
  using State = std::conditional_t<K == 1, std::uint8_t, std::conditional_t<K == 2, std::uint16_t, std::uint64_t>>;
  using Rows = std::array<std::size_t, K>;

  static constexpr unsigned pair(unsigned ab, unsigned row) {
    const auto a = ab >> (K - 1 - row);
    return ((a >> (K - 1)) & 2U) | (a & 1U);
  }

  // Numeric triple in left-to-right DFS order. GeometryAcceptance uses
  // geometry_pair_triple_order[triple] when storing this triple in history.
  static constexpr unsigned triple(unsigned abc, unsigned row) {
    return (pair(abc >> K, row) << 1) | ((abc >> (K - 1 - row)) & 1U);
  }

  // Broadcast each ab bit over all choices of c for this value of a.
  static inline State spread(State states, unsigned a) noexcept {
    auto bits = states >> (radix * a);
    if constexpr(K == 1)
      return (bits & 1U) * 3 + (bits & 2U) * 6;
#if defined(__BMI2__)
    if constexpr(K == 3)
      return _pdep_u64(bits, 0x0101010101010101ULL) * 255;
    else
      return static_cast<State>(_pdep_u32(bits, 0x1111U) * 15);
#else
    static constexpr auto table = [] {
      std::array<State, 1U << radix> out{};
      for(unsigned x = 0; x < out.size(); ++x)
        for(unsigned j = 0; j < radix; ++j)
          if(x & (1U << j))
            out[x] |= State{(1U << radix) - 1} << (j * radix);
      return out;
    }();
    return table[bits & (table.size() - 1)];
#endif
  }

  struct Edges {
    std::array<State, radix> bits{};

    constexpr void set(unsigned i) { bits[i / state_count] |= State{1} << (i % state_count); }
    constexpr bool get(unsigned i) const { return (bits[i / state_count] >> (i % state_count)) & 1U; }
    void operator&=(const Edges& rhs) {
      for(unsigned i = 0; i < radix; ++i)
        bits[i] &= rhs.bits[i];
    }

    [[nodiscard]] State backward(State right) const noexcept {
      State out = 0;
#if defined(__AVX2__)
      if constexpr(K == 3) {
        const auto input = _mm256_set1_epi64x(right);
        for(unsigned i = 0; i < 2; ++i) {
          const auto word = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(bits.data() + 4 * i));
          const auto empty = _mm256_cmpeq_epi8(_mm256_and_si256(word, input), _mm256_setzero_si256());
          out |= State{~static_cast<std::uint32_t>(_mm256_movemask_epi8(empty))} << (32 * i);
        }
        return out;
      }
#endif
#if defined(__BMI2__)
      if constexpr(K == 2 && std::endian::native == std::endian::little) {
        auto x = std::bit_cast<std::uint64_t>(bits) & (std::uint64_t{right} * 0x0001000100010001ULL);
        x |= x >> 1;
        x |= x >> 2;
        return static_cast<State>(_pext_u64(x, 0x1111111111111111ULL));
      }
#endif
      for(unsigned a = 0; a < radix; ++a) {
        const auto x = bits[a] & right;
        if constexpr(K == 3) {
          // Map the high bit of each nonempty byte to its output bit.
          constexpr auto low = 0x7f7f7f7f7f7f7f7fULL;
          const auto high = (((x & low) + low) | x) & ~low;
          out |= ((high * 0x0002040810204081ULL) >> 56) << (8 * a);
        } else {
          for(unsigned b = 0; b < radix; ++b)
            if(x & (((1U << radix) - 1) << (radix * b)))
              out |= State{1} << (radix * a + b);
        }
      }
      return out;
    }
  };

  // Offsets are relative to the first unknown row. Unknown intervening
  // inputs are eliminated separately inside each geometry projection. This
  // is exact for consecutive rows, and a necessary test for gapped rows.
  // The first selected row's interior mask is supplied by the caller.
  void build(const GeometryAcceptance& ca, std::size_t phase, const Rows& rows, EdgeMode left, EdgeMode right) {
    for(unsigned j = 1; j < K; ++j)
      if(rows[j] <= rows[j - 1])
        throw std::invalid_argument("boundary offsets must increase");
    interior_.clear();
    for(auto& end : ends_)
      end.clear();
    for(unsigned j = 0; j < K; ++j) {
      const auto p = (phase + rows[j]) % ca.subtile_count_;
      if(j != 0)
        for(const auto& projection : ca.interior_acceptance_[p])
          compile_interior(projection, rows, j);
      for(unsigned side = 0; side < 2; ++side) {
        const auto mode = side == 0 ? left : right;
        if(mode == EdgeMode::Background)
          continue;
        for(const auto& projection : ca.boundary_acceptance_[ca.edge_index(mode)][side][p])
          compile_end(projection, rows, j, side);
      }
    }
  }

  [[nodiscard]] static const Edges& lift_triples(unsigned row, unsigned mask) {
    // Table construction takes place once, even with many subtile phases.
    static const auto lift = [] {
      std::array<std::array<Edges, 256>, K> out{};
      for(unsigned j = 0; j < K; ++j)
        for(unsigned m = 0; m < 256; ++m)
          for(unsigned i = 0; i < edge_count; ++i)
            if((m >> triple(i, j)) & 1U)
              out[j][m].set(i);
      return out;
    }();
    return lift[row][mask];
  }

  [[nodiscard]] Edges mask(unsigned active, const std::uint8_t* end, std::optional<std::uint64_t> packed = {}) const noexcept {
    auto result = lift_triples(0, active);
    for(const auto& factor : interior_)
      result &= factor.lookup(end, packed);
    return result;
  }

  [[nodiscard]] State end_mask(EdgeMode edge, Side side, const std::uint8_t* end) const {
    if(edge == EdgeMode::Background)
      return 1;
    State result = K == 1 ? State{15} : static_cast<State>(~State{0});
    for(const auto& factor : ends_[side == Side::Left ? 0 : 1]) {
      unsigned key = 0;
      for(unsigned i = 0; i < factor.reads.size(); ++i) {
        const auto [offset, bit] = factor.reads[i];
        key |= ((end[-std::ptrdiff_t(offset)] >> bit) & 1U) << i;
      }
      result &= factor.masks[key];
    }
    return result;
  }

private:
  struct InteriorFactor {
    std::vector<std::size_t> offsets;
    std::vector<std::uint16_t> codes;
    std::vector<Edges> tables;

    // The indexed walk keeps the newest 21 triples in one register.
    // One older triple can be read separately, e.g. for diagonal c6.
    std::uint64_t gather = 0;
    std::size_t tail = 0;
    unsigned tail_shift = 0;

    [[nodiscard]] const Edges& lookup(const std::uint8_t* end, [[maybe_unused]] std::optional<std::uint64_t> packed) const noexcept {
#if defined(__BMI2__)
      if(packed && gather) {
        auto key = _pext_u64(*packed, gather);
        if(tail)
          key |= end[-std::ptrdiff_t(tail)] << tail_shift;
        return tables[codes[key]];
      }
#endif
      unsigned key = 0;
      for(unsigned i = 0; i < offsets.size(); ++i)
        key |= end[-std::ptrdiff_t(offsets[i])] << (3 * i);
      return tables[codes[key]];
    }
  };

  struct EndFactor {
    std::vector<std::pair<std::size_t, unsigned>> reads;
    std::vector<State> masks;
  };

  std::vector<InteriorFactor> interior_;
  std::array<std::vector<EndFactor>, 2> ends_;

  // Given the distance of a geometry input from row j, return the
  // corresponding selected row, or K if we are projecting it away.
  static unsigned selected_row(const Rows& rows, unsigned j, std::size_t distance) {
    for(unsigned i = 0; i < j; ++i)
      if(rows[i] + distance == rows[j])
        return i;
    return K;
  }

  template <class Projection> void compile_interior(const Projection& projection, const Rows& rows, unsigned j) {
    auto& factor = interior_.emplace_back();
    std::vector<unsigned> selected;
    for(const auto distance : projection.history_offsets) {
      if(distance > rows[j])
        factor.offsets.push_back(distance - rows[j]);
      else if(auto i = selected_row(rows, j, distance); i != K)
        selected.push_back(i);
    }
    // PEXT returns bits in increasing offset order. Build the scalar
    // table in that same order, irrespective of the geometry's layout.
    std::sort(factor.offsets.begin(), factor.offsets.end());
    std::vector<unsigned> shifts;
    for(auto distance : projection.history_offsets) {
      if(distance > rows[j]) {
        const auto it = std::lower_bound(factor.offsets.begin(), factor.offsets.end(), distance - rows[j]);
        shifts.push_back(3 * (it - factor.offsets.begin()));
      }
    }
#if defined(__BMI2__)
    const auto& offsets = factor.offsets;
    if(!offsets.empty() && (offsets.size() == 1 || offsets[offsets.size() - 2] <= 21)) {
      if(offsets.back() > 21) {
        factor.tail = offsets.back();
        factor.tail_shift = 3 * (offsets.size() - 1);
      }
      for(auto off : offsets)
        if(off <= 21)
          factor.gather |= std::uint64_t{7} << (3 * (off - 1));
    }
#endif

    // At most five triples form a key. First group the raw masks by old
    // triples and by new, selected triples, OR-ing over skipped inputs.
    const auto n = 1U << (3 * factor.offsets.size());
    const auto stride = 1U << (3 * selected.size());
    std::vector<std::vector<std::uint8_t>> functions(n, std::vector<std::uint8_t>(stride));
    for(unsigned key = 0; key < projection.candidate_masks.size(); ++key) {
      unsigned past = 0, known = 0, p = 0, k = 0;
      for(unsigned r = 0; r < projection.history_offsets.size(); ++r) {
        const auto distance = projection.history_offsets[r];
        const auto triple_bits = (key >> (3 * r)) & 7U;
        if(distance > rows[j]) {
          past |= triple_bits << shifts[p++];
        } else if(selected_row(rows, j, distance) != K) {
          known |= triple_bits << k;
          k += 3;
        }
      }
      functions[past][known] |= projection.candidate_masks[key];
    }

    // Equal functions have identical actions on *every* incoming set, so
    // expand only one representative into the much larger transition table.
    std::map<std::vector<std::uint8_t>, std::uint16_t> ids;
    factor.codes.reserve(n);
    for(auto& function : functions) {
      auto [it, inserted] = ids.try_emplace(std::move(function), static_cast<std::uint16_t>(factor.tables.size()));
      factor.codes.push_back(it->second);
      if(inserted) {
        auto& table = factor.tables.emplace_back();
        for(unsigned i = 0; i < edge_count; ++i) {
          unsigned known = 0;
          for(unsigned r = 0; r < selected.size(); ++r)
            known |= geometry_pair_triple_order[triple(i, selected[r])] << (3 * r);
          if((it->first[known] >> triple(i, j)) & 1U)
            table.set(i);
        }
      }
    }
  }

  template <class Projection> void compile_end(const Projection& projection, const Rows& rows, unsigned j, unsigned side) {
    auto& factor = ends_[side].emplace_back();
    std::vector<std::pair<unsigned, unsigned>> selected;
    for(const auto& read : projection.history_bits) {
      if(read.offset > rows[j])
        factor.reads.emplace_back(read.offset - rows[j], 1 - read.column);
      else if(auto i = selected_row(rows, j, read.offset); i != K)
        selected.emplace_back(i, 1 - read.column);
    }
    const auto n = 1U << factor.reads.size();
    const auto stride = 1U << selected.size();
    std::vector<std::uint8_t> functions(n * stride);
    for(unsigned key = 0; key < projection.candidate_masks.size(); ++key) {
      unsigned past = 0, known = 0, p = 0, k = 0;
      for(unsigned r = 0; r < projection.history_bits.size(); ++r) {
        const auto distance = projection.history_bits[r].offset;
        const auto value = (key >> r) & 1U;
        if(distance > rows[j])
          past |= value << p++;
        else if(selected_row(rows, j, distance) != K)
          known |= value << k++;
      }
      functions[past * stride + known] |= projection.candidate_masks[key];
    }
    factor.masks.resize(n);
    for(unsigned past = 0; past < n; ++past) {
      for(unsigned i = 0; i < state_count; ++i) {
        unsigned known = 0;
        for(unsigned r = 0; r < selected.size(); ++r) {
          const auto [row, bit] = selected[r];
          known |= ((pair(i, row) >> bit) & 1U) << r;
        }
        if((functions[past * stride + known] >> pair(i, j)) & 1U)
          factor.masks[past] |= State{1} << i;
      }
    }
  }
};

} // namespace rlife::llsss
