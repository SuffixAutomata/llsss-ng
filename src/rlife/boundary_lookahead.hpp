#pragma once

#include "boundary_storage.hpp"

namespace rlife::llsss {

// Additional necessary tests on (j, j + gap). Each pair carries only
// sixteen states, sharing the j triple with the real K-row relation on
// every old edge, and the j pair at a vertex. Different tests may have
// different witnesses. Only the real K rows become part of the frontier.
template <unsigned K> class BoundaryLookahead {
  using Pair = BoundaryRelation<2>;
  using Real = BoundaryRelation<K>;
  using State = typename Real::State;
  using Word = std::uint64_t;

  std::array<Pair, K> checks_;

  static constexpr auto lift = [] {
    std::array<std::array<State, 16>, K> out{};
    for(unsigned j = 0; j < K; ++j)
      for(unsigned m = 0; m < 16; ++m)
        for(unsigned i = 0; i < Real::state_count; ++i)
          if((m >> Real::pair(i, j)) & 1U)
            out[j][m] |= State{1} << i;
    return out;
  }();

  static constexpr auto lift_extra = [] {
    std::array<Word, 16> out{};
    for(unsigned m = 0; m < 16; ++m)
      for(unsigned i = 0; i < Pair::state_count; ++i)
        if((m >> Pair::pair(i, 0)) & 1U)
          out[m] |= Word{1} << i;
    return out;
  }();

  template <unsigned Rows> static unsigned project(Word v, unsigned j) {
    constexpr unsigned n = 1U << Rows;
    const auto bit = 1U << (Rows - 1 - j);
    for(unsigned b = 1; b < n; b <<= 1) {
      if(b != bit) {
        v |= v >> b;
        v |= v >> (n * b);
      }
    }
#if defined(__BMI2__)
    return _pext_u64(v, (1ULL | (1ULL << bit)) * (1ULL | (1ULL << (n * bit))));
#else
    return unsigned(v & 1) | unsigned(v >> bit & 1) * 2 | unsigned(v >> (n * bit) & 1) * 4 | unsigned(v >> ((n + 1) * bit) & 1) * 8;
#endif
  }

  static unsigned triple_mask(Pair::Edges edges) {
    if constexpr(std::endian::native == std::endian::little) {
      auto e = std::bit_cast<Word>(edges.bits);
      e |= e >> 1;
      e |= e >> 4;
      e |= e >> 16;
#if defined(__BMI2__)
      return _pext_u64(e, 0x50500000505ULL);
#else
      unsigned out = 0;
      for(unsigned i = 0; i < 8; ++i)
        out |= ((e >> ((i & 1) * 2 + (i & 2) * 4 + (i & 4) * 8)) & 1U) << i;
      return out;
#endif
    } else {
      unsigned out = 0;
      for(unsigned i = 0; i < Pair::edge_count; ++i)
        if(edges.get(i))
          out |= 1U << Pair::triple(i, 0);
      return out;
    }
  }

public:
  void build(const GeometryAcceptance& ca, std::size_t phase, std::size_t gap, EdgeMode right) {
    for(unsigned j = 0; j < K; ++j)
      checks_[j].build(ca, phase, {j, gap + j}, EdgeMode::Background, right);
  }

  [[nodiscard]] Word right_end(EdgeMode edge, const std::uint8_t* end) const {
    Word out = 0;
    for(unsigned j = 0; j < K; ++j)
      out |= Word{checks_[j].end_mask(edge, Side::Right, end)} << (16 * j);
    return out;
  }

  // Semijoin at a vertex. In particular R must be restricted *before*
  // passing its values to the next adjacency on the left.
  static void filter(BoundaryReach<K>& real, Word& extra) {
    for(unsigned j = 0; j < K; ++j)
      real.normal &= lift[j][project<2>(static_cast<std::uint16_t>(extra >> (16 * j)), 0)];
    real.witness &= real.normal;
    Word allowed = 0;
    for(unsigned j = 0; j < K; ++j)
      allowed |= lift_extra[project<K>(real.normal, j)] << (16 * j);
    extra &= allowed;
  }

  // Restrict only the *right reach* test on this real edge. The final
  // left sweep and historical clauses use the ordinary CA-compatible
  // edges induced by the surviving vertices.
  [[nodiscard]] Word restrict_edges(typename Real::Edges& edges, Word extra, const std::uint8_t* end, unsigned active,
                                    std::optional<Word> packed = {}) const {
    Word gathered = 0;
    for(unsigned j = 0; j < K; ++j) {
      const auto right = static_cast<std::uint16_t>(extra >> (16 * j));
      auto arcs = checks_[j].mask(j ? 255 : active, end, packed);
      for(auto& a : arcs.bits)
        a &= right;
      edges &= Real::lift_triples(j, triple_mask(arcs));
      gathered |= Word{arcs.backward(0xffff)} << (16 * j);
    }
    return gathered;
  }
};

} // namespace rlife::llsss
