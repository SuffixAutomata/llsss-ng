#pragma once

#include "geometry_acceptance.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace rlife::llsss::experiment {

// A row can be the top, middle, bottom or successor of a rule equation.
// Adding a row checks all four roles, including equations for which only
// part of the input is present. The last assignment to an equation sees
// every argument. Only the coprime orthogonal lattice is used here.
class RowOrder {
  using Byte = std::uint8_t;
  using Word = std::uint64_t;
  static constexpr unsigned missing = std::numeric_limits<unsigned>::max();

  // Source of each temporal row in the table key. -1 means not assigned.
  using Layout = std::array<int, 4>;
  struct Term {
    const Byte* masks;
    std::array<unsigned, 3> offset;
    unsigned count;
    Word gather;
  };
  std::array<Term, 4> terms_{};
  unsigned count_ = 0;
  std::array<std::map<Layout, std::vector<Byte>>, 4> cache_;
  std::array<int, 4> offsets_;
  unsigned begin_ = 0;
  std::vector<unsigned> rows_, positions_;

  static Byte allowed(const RuleTable& rule, unsigned role, const Layout& source, unsigned key) {
    unsigned result = 255;
    std::array<unsigned, 4> triples{};
    for(unsigned j = 0; j < 4; ++j)
      if(source[j] >= 0)
        triples[j] = (key >> (3 * source[j])) & 7U;
    for(unsigned candidate = 0; candidate < 8; ++candidate) {
      triples[role] = geometry_pair_triple_order[candidate];
      // The strip occupies x=0..2. Even a center just outside the strip
      // can have an impossible partial neighborhood.
      for(int x = role == 3 ? 0 : -1; x <= (role == 3 ? 2 : 3); ++x) {
        std::uint16_t known = 0, values = 0;
        for(unsigned j = 0; j < 4; ++j) {
          if(source[j] < 0 && j != role)
            continue;
          for(int c = 0; c < 3; ++c) {
            if(j < 3 ? c < x - 1 || c > x + 1 : c != x)
              continue;
            const unsigned bit = 1U << (j < 3 ? 3 * j + c - x + 1 : 9);
            known |= bit;
            if((triples[j] >> c) & 1U)
              values |= bit;
          }
        }
        if(!rule.accepts_partial(known, values)) {
          result &= ~(1U << candidate);
          break;
        }
      }
    }
    return result;
  }

  [[nodiscard]] unsigned position(unsigned row) const {
    return row - begin_ < positions_.size() ? positions_[row - begin_] : row;
  }

  static unsigned distance(unsigned h, unsigned pos) {
    if(pos >= h || h - pos > 32)
      throw std::runtime_error("row order exceeds 32 retained labels");
    return h - 1 - pos;
  }

public:
  // A profile enumerates subsets by push/pop. A run supplies a fixed
  // permutation using the same interface. Outside the block use identity.
  void start(const Geometry& geom, EdgeMode left, unsigned begin, unsigned length) {
    if(geom.diagonal() || geom.subtile_count != 1 || (left != EdgeMode::Odd && left != EdgeMode::Background) ||
       geom.displacement == 0 || geom.displacement == geom.period)
      throw std::runtime_error("row order requires coprime 0 < k < p, orthogonal motion and left bg or odd");
    if(begin < geom.long_window() || !length || length > missing - begin)
      throw std::runtime_error("put the permutation after the first active row");
    offsets_ = {-geom.period, 0, geom.period, geom.displacement};
    begin_ = begin;
    rows_.assign(length, missing);
    positions_.assign(length, missing);
  }

  void push(unsigned h, unsigned row) {
    if(positions_.at(row - begin_) != missing)
      throw std::runtime_error("row occurs twice in the permutation");
    rows_.at(h - begin_) = row;
    positions_[row - begin_] = h;
  }

  void pop(unsigned h) {
    positions_[rows_[h - begin_] - begin_] = missing;
    rows_[h - begin_] = missing;
  }

  void set(const Geometry& geom, EdgeMode left, unsigned begin, std::string_view digits) {
    if(digits.size() > 36)
      throw std::runtime_error("permutations use digits 0..9 and a..z");
    start(geom, left, begin, digits.size());
    auto h = begin;
    for(auto c : digits) {
      auto offset = std::string_view("0123456789abcdefghijklmnopqrstuvwxyz").find(c);
      if(offset >= digits.size())
        throw std::runtime_error("invalid permutation digit");
      push(h++, begin + offset);
    }
  }

  [[nodiscard]] unsigned logical(unsigned depth) const {
    return depth - begin_ < rows_.size() ? rows_[depth - begin_] : depth;
  }

  // At a hole in the assignment there is no chronological end test.
  // At the next aligned cut, a shorter ship is still present, padded by
  // zeros. Return a bit mask in assignment order for the last S rows.
  [[nodiscard]] Word closing_mask(unsigned h, unsigned window) const {
    if(rows_.empty() || h <= begin_ || h - begin_ >= rows_.size() + window)
      return (Word{1} << window) - 1;
    for(auto d = begin_; d < h && d - begin_ < rows_.size(); ++d)
      if(logical(d) >= h)
        return 0;
    Word result = 0;
    for(auto j = h - window; j < h; ++j)
      result |= Word{1} << distance(h, position(j));
    return result;
  }

  // Compile the at most four projections for the next assignment. Return
  // false once this step and its whole lookback are chronological again.
  bool prepare(const RuleTable& rule, unsigned h) {
    if(rows_.empty() || h < begin_ || h - begin_ >= rows_.size() + 2 * offsets_[2])
      return false;
    count_ = 0;
    for(unsigned role = 0; role < 4; ++role) {
      const std::int64_t center = std::int64_t{logical(h)} - offsets_[role];
      Layout source{-1, -1, -1, -1};
      std::vector<std::pair<unsigned, unsigned>> known;
      for(unsigned j = 0; j < 4; ++j) {
        const auto row = center + offsets_[j];
        if(row > missing)
          continue;
        const auto index = position(static_cast<unsigned>(row));
        if(index < h)
          known.emplace_back(distance(h, index), j);
      }
      std::sort(known.begin(), known.end());
      Term term{};
      for(auto [d, j] : known) {
        source[j] = term.count;
        term.offset[term.count++] = d;
        if(d < 21)
          term.gather |= Word{7} << (3 * d);
        else
          term.gather = 0;
      }
      auto [it, added] = cache_[role].try_emplace(source);
      auto& values = it->second;
      if(added) {
        values.resize(1U << (3 * term.count));
        for(unsigned i = 0; i < values.size(); ++i)
          values[i] = allowed(rule, role, source, i);
        if(std::ranges::all_of(values, [](auto mask) { return mask == 255; }))
          values.clear();
      }
      if(!values.empty()) {
        term.masks = values.data();
        terms_[count_++] = term;
      }
    }
    return true;
  }

  [[nodiscard]] Byte mask(unsigned a, unsigned b, unsigned c) const {
    unsigned result = 255;
#if defined(__BMI2__)
    constexpr Word low = 0x1249249249249249ULL;
    const auto packed = _pdep_u64(a, low) | _pdep_u64(b, low << 1) | _pdep_u64(c, low << 2);
#endif
    for(unsigned i = 0; i < count_; ++i) {
      const auto& term = terms_[i];
      unsigned key = 0;
#if defined(__BMI2__)
      if(term.gather)
        key = _pext_u64(packed, term.gather);
      else
#endif
        for(unsigned j = 0; j < term.count; ++j) {
          const auto d = term.offset[j];
          key |= (((a >> d) & 1U) | (((b >> d) & 1U) << 1) | (((c >> d) & 1U) << 2)) << (3 * j);
        }
      result &= term.masks[key];
    }
    return result;
  }
};

} // namespace rlife::llsss::experiment

