#pragma once

#include "boundary_relation.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace rlife::llsss {

// Can this strip ever return to zero? Retain exactly 2p rows in a small
// reverse automaton. The exterior towards the rest of the ship is free
// independently in every equation. Every genuine continuation projects
// to a walk here, though the converse need not hold.
class ReturnStrip {
  using Word = std::uint64_t;
  using Relation = BoundaryRelation<3>;

  unsigned prefix_rows_ = 0;
  std::vector<Word> bits_;

  template <unsigned M> struct Build {
    static constexpr unsigned count = 1U << M;
    static constexpr unsigned mask = count - 1;
    static constexpr Word low = ~Word{0} / ((1U << count) - 1);
    unsigned p, k;
    // Store raw row symbols in the same order as the solver. A pair
    // label has its left cell high, a history triple has it low.
    bool flip;
    EdgeMode mode;
    std::array<std::uint8_t, count * count * count> next{};

    unsigned bit(unsigned row, unsigned pos) const {
      return (row >> (flip ? M - 1 - pos : pos)) & 1U;
    }

    // The real edge is at M-1. x = -1 is the unconstrained interior.
    // At a background edge also require the first blank column to
    // stay dead. At an even axis the next column duplicates M-1.
    bool legal(const RuleTable& rule, unsigned top, unsigned mid, unsigned bottom, unsigned target) const {
      for(unsigned x = 0; x < M + (mode == EdgeMode::Background); ++x) {
        unsigned value = x < M ? bit(target, x) << 9 : 0;
        for(unsigned j = 0; j < 3; ++j) {
          if(!x && !j)
            continue;
          auto pos = x + j - 1;
          if(pos >= M) {
            if(mode == EdgeMode::Background)
              continue;
            pos = mode == EdgeMode::Odd ? M - 2 : M - 1;
          }
          value |= (bit(top, pos) | (bit(mid, pos) << 3) | (bit(bottom, pos) << 6)) << j;
        }
        if(x) {
          if(!rule.accepts(value))
            return false;
        } else {
          // The rule's partial table may have been released. Only three
          // missing bits are needed for the innermost column.
          bool possible = false;
          for(unsigned outside = 0; outside < 8; ++outside)
            possible |= rule.accepts(value | ((outside & 1) | ((outside & 2) << 2) | ((outside & 4) << 4)));
          if(!possible)
            return false;
        }
      }
      return true;
    }

    Build(const Geometry& g, const RuleTable& rule, Side side, EdgeMode edge)
        : p(g.period), k(g.displacement), flip((side == Side::Left) == (M == 3)), mode(edge) {
      for(unsigned mid = 0; mid < count; ++mid)
        for(unsigned target = 0; target < count; ++target)
          for(unsigned top = 0; top < count; ++top)
            for(unsigned bottom = 0; bottom < count; ++bottom)
              if(legal(rule, top, mid, bottom, target))
                next[(mid * count + target) * count + top] |= 1U << bottom;
    }

    // Existentially project the newest row out of 64 state bits.
    static Word fold(Word x) {
#if defined(__BMI2__)
      x |= x >> 1;
      x |= x >> 2;
      if constexpr(M == 3)
        x |= x >> 4;
      return _pext_u64(x, low);
#else
      Word result = 0;
      for(unsigned j = 0; j < 64 / count; ++j)
        if(x & (((Word{1} << count) - 1) << (j * count)))
          result |= Word{1} << j;
      return result;
#endif
    }

    std::vector<Word> reverse() const {
      const unsigned bits = 2 * M * p;
      const unsigned words = 1U << (bits - 6);
      const unsigned mid_offset = p * M, target_offset = (p - k) * M;
      std::vector<Word> seen(words), pending(words);
      seen[0] = pending[0] = 1;
      bool changed;
      do {
        changed = false;
        auto insert = [&](unsigned i, Word add) {
          add &= ~seen[i];
          if(add) {
            changed = true;
            seen[i] |= add;
            pending[i] |= add;
          }
        };
        for(unsigned i = 0; i < words; ++i) {
          auto part = std::exchange(pending[i], 0);
          if(!part)
            continue;
          // z contains bottom at offset zero, mid at p and target
          // at p-k. Drop bottom and prepend each possible top row.
          auto choices = [&](unsigned z) {
            return next.data() + (((z >> mid_offset) & mask) * count + ((z >> target_offset) & mask)) * count;
          };
          if(target_offset >= 6) {
            // A whole word agrees on mid and target. Update up to 64
            // predecessors at once without enumerating the transitions.
            const auto allowed = choices(i << 6);
            for(unsigned a = 0; a < count; ++a) {
              auto projected = fold(part & (low * allowed[a]));
              insert((a * words + i) >> M, projected << ((i & mask) * (64 / count)));
            }
          } else {
            for(; part; part &= part - 1) {
              const unsigned z = (i << 6) + std::countr_zero(part);
              const auto allowed = choices(z);
              for(unsigned a = 0; a < count; ++a)
                if((allowed[a] >> (z & mask)) & 1U) {
                  const auto pred = (a << (bits - M)) | (z >> M);
                  insert(pred >> 6, Word{1} << (pred & 63));
                }
            }
          }
        }
      } while(changed);
      return seen;
    }

    // Keep the earlier rows chronological. Transpose the last three
    // into one pair mask or one triple relation per old prefix.
    static void transpose(std::vector<Word>& table) {
      constexpr auto size = 1U << (3 * M);
      constexpr auto order = [] {
        std::array<unsigned, size> result{};
        for(unsigned i = 0; i < size; ++i) {
          unsigned key = 0;
          for(unsigned j = 0; j < 3; ++j) {
            const auto row = M == 2 ? Relation::pair(i, j) : geometry_pair_triple_order[Relation::triple(i, j)];
            key = (key << M) | row;
          }
          result[key] = i;
        }
        return result;
      }();
      for(unsigned base = 0; base < table.size(); base += size / 64) {
        std::array<Word, size / 64> converted{};
        for(unsigned j = 0; j < converted.size(); ++j)
          for(auto v = table[base + j]; v; v &= v - 1) {
            const auto dest = order[64 * j + std::countr_zero(v)];
            converted[dest >> 6] |= Word{1} << (dest & 63);
          }
        std::copy(converted.begin(), converted.end(), table.begin() + base);
      }
    }
  };

public:
  template <unsigned M> std::size_t add(const Geometry& g, const RuleTable& rule, Side side, EdgeMode edge) {
    static_assert(M == 2 || M == 3);
    if(g.diagonal() || g.subtile_count != 1 || g.displacement <= 0 || g.displacement >= g.period ||
       g.period > static_cast<int>(28 / (2 * M)) || !rule.accepts(0) ||
       (edge != EdgeMode::Background && edge != EdgeMode::Odd && edge != EdgeMode::Even))
      throw std::runtime_error("--return-strip needs a stable zero background, coprime orthogonal 0 < k < p and 2*p*strip <= 28");

    prefix_rows_ = 2 * g.period - 3;
    auto table = Build<M>(g, rule, side, edge).reverse();
    std::size_t accepted = 0;
    for(auto v : table)
      accepted += std::popcount(v);
    if(accepted != table.size() * 64) {
      Build<M>::transpose(table);
      if(bits_.empty()) {
        bits_ = std::move(table);
      } else {
        // The two strips coincide on a narrow board.
        if(bits_.size() != table.size())
          throw std::logic_error("mismatched strip dimensions");
        for(std::size_t j = 0; j < table.size(); ++j)
          bits_[j] &= table[j];
      }
    }
    return accepted;
  }

  [[nodiscard]] bool active() const { return !bits_.empty(); }
  [[nodiscard]] unsigned prefix_rows() const { return prefix_rows_; }
  [[nodiscard]] Word pairs(unsigned prefix) const { return bits_[prefix]; }

  void restrict(Relation::Edges& arcs, const std::uint8_t* end, std::optional<Word> packed) const {
    unsigned key = 0;
    if(packed) {
      key = *packed & ((1U << (3 * prefix_rows_)) - 1);
    } else {
      for(auto i = prefix_rows_; i; --i)
        key = (key << 3) | *(end - i);
    }
    for(unsigned i = 0; i < 8; ++i)
      arcs.bits[i] &= bits_[key * 8 + i];
  }
};

} // namespace rlife::llsss
