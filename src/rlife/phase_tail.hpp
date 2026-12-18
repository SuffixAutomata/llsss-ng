#pragma once

#include "geometry_acceptance.hpp"

#include <array>
#include <bit>
#include <cstdint>
#include <cstring>
#include <type_traits>
#include <vector>

namespace rlife::llsss {

// Work from the right across a bounded, zero-terminated strip. A, B, C
// denote three consecutive columns. For fixed B,C the complete equations
// centered at B constrain disjoint sets of A bits, one set for each
// physical time t modulo p. Each byte represents up to eight assignments
// to up to three bits. At earlier cuts use a 16-bit set per phase, with
// a 16 x 16 transfer matrix. Keep the small, single-word case separate
// since it is also used in the original fixed schedule.
//
// A partial geometry projection is only a necessary test. We use the full
// CA equations here, including those formed during the trailing zero rows.
// The ordinary geometry checks run again on the recovered complete board.
struct PhaseLimit {};
template <unsigned Bits> class PhaseProduct {
  static_assert(Bits == 3 || Bits == 4);
  static constexpr unsigned alphabet = 1U << Bits;
  static constexpr bool wide = Bits == 4;
  using Values = std::conditional_t<wide, std::uint16_t, std::uint8_t>;
public:
  using Word = std::uint64_t;
  using Product = std::conditional_t<wide, std::array<Values, 8>, Word>;
  using Link = std::conditional_t<wide, std::array<Values, alphabet>, Word>;
  using Links = std::array<Link, 8>;
  static constexpr Product zero_column = [] {
    if constexpr(wide)
      return Product{1, 1, 1, 1, 1, 1, 1, 1};
    else
      return Word{0x0101010101010101ULL};
  }();

  static unsigned values(const Product& domain, unsigned t) {
    if constexpr(wide)
      return domain[t];
    else
      return (domain >> (8 * t)) & 255U;
  }

  // A limit requests a later cut or a return to the chronological solver.
  using Limit = PhaseLimit;

  struct Prefix {
    std::array<unsigned, 8> abc{};
    std::array<unsigned, 8> ab{};
    // One selector per time phase in the incoming old column.
    std::uint32_t signature = 0;
  };

private:
  static bool empty(const Link& link) {
    if constexpr(wide) {
      unsigned any = 0;
      for(auto x : link)
        any |= x;
      return !any;
    } else {
      return !link;
    }
  }
  static void merge(Link& a, const Link& b) {
    if constexpr(wide) {
      for(unsigned i = 0; i < alphabet; ++i)
        a[i] |= b[i];
    } else {
      a |= b;
    }
  }
  static unsigned successors(const Link& link, unsigned value) {
    if constexpr(wide)
      return link[value];
    else
      return (link >> (8 * value)) & 255U;
  }

  // Filter several candidate links by the same pair of phase sets.
  // The small matrix can be tested one word at a time. For the wide
  // matrix, visit just the admissible source rows. The cycle walk also
  // applies the phase sets, so a supported matrix can be merged as is.
  struct Selection {
    Word rows, cols;
    Selection(unsigned from, unsigned to) {
      if constexpr(wide) {
        rows = from;
        cols = to;
      } else {
#if defined(__BMI2__)
        rows = _pdep_u64(from, zero_column) * 255;
#else
        rows = 0;
        for(auto v = from; v; v &= v - 1)
          rows |= Word{255} << (8 * std::countr_zero(v));
#endif
        cols = to * zero_column;
      }
    }

    bool add(Link& dst, const Link& candidate) const {
      if constexpr(wide) {
        unsigned enabled = 0;
        for(auto v = rows; v; v &= v - 1)
          enabled |= candidate[std::countr_zero(v)];
        if(!(enabled & cols))
          return false;
        merge(dst, candidate);
        return true;
      } else {
        const Word allowed = candidate & rows & cols;
        dst |= allowed;
        return allowed != 0;
      }
    }
  };

  struct Input {
    unsigned column;
    int row; // relative to the cut
    unsigned index;
  };
  using Equation = std::array<Input, 10>;

  struct Factor {
    unsigned old_a = 0, free = 0;
    Word old_bc = 0, new_bc = 0; // B in the low half, C in the high half
    unsigned a_count = 0, bc_count = 0, old_count = 0;
    std::array<unsigned, alphabet> pack{};
    std::vector<Equation> equations;
    // permits[old A,B,C and new B,C] gives all choices for A[t].
    // support[old A,B,C and new C] gives the matrix for B[t], B[t+1]
    // after existentially eliminating A[t].
    std::vector<Values> permits;
    std::vector<Link> support;
  };

  unsigned period_, lookback_, rows_;
  std::array<Factor, 8> factors_;

  static unsigned extract(Word source, Word mask) {
#if defined(__BMI2__)
    return _pext_u64(source, mask);
#else
    unsigned out = 0, pos = 0;
    for(; mask; mask &= mask - 1)
      out |= ((source >> std::countr_zero(mask)) & 1U) << pos++;
    return out;
#endif
  }
  static unsigned scatter(unsigned bits, unsigned mask) {
#if defined(__BMI2__)
    return _pdep_u32(bits, mask);
#else
    unsigned out = 0;
    for(; mask; mask &= mask - 1, bits >>= 1)
      out |= (bits & 1U) << std::countr_zero(mask);
    return out;
#endif
  }
  static unsigned position(Word mask, unsigned index) {
    return std::popcount(mask & ((Word{1} << index) - 1));
  }

  static unsigned time(const Geometry& geometry, std::int64_t row) {
    const auto t = geometry.to_physical(geometry.cell(1, row)).t;
    return (t % geometry.period + geometry.period) % geometry.period;
  }

  static const GeometryAcceptance::Equation& full_equation(const GeometryAcceptance& ca, unsigned phase) {
    const GeometryAcceptance::Equation* found = nullptr;
    for(const auto& group : ca.interior_acceptance_[phase]) {
      for(const auto& eq : group.equations) {
        if(std::ranges::any_of(eq, [](auto read) { return read.kind == GeometryAcceptance::Read::Kind::Unknown; }))
          continue;
        if(found || eq[4].column != 1 || eq[9].column != 1)
          throw Limit{};
        found = &eq;
      }
    }
    if(!found)
      throw Limit{};
    return *found;
  }

  void compile(Factor& f, const Factor& next, const RuleTable& rule) {
    for(const auto& eq : f.equations) {
      for(auto v : eq) {
        if(v.row < 0) {
          if(v.column == 0)
            f.old_a |= 1U << (lookback_ + v.row);
          else
            f.old_bc |= Word{1} << (lookback_ + v.row + 32 * (v.column - 1));
        } else if(v.row < static_cast<int>(rows_) && v.column) {
          f.new_bc |= Word{1} << (v.row + 32 * (v.column - 1));
        }
      }
    }
    f.a_count = std::popcount(f.old_a);
    f.bc_count = std::popcount(f.old_bc);
    f.old_count = f.a_count + f.bc_count;
    const auto fixed = f.old_count + std::popcount(f.new_bc);
    const auto b_mask = static_cast<unsigned>(f.new_bc);
    if(fixed > 22 || f.a_count > 3 || (b_mask & ~(f.free | next.free)))
      throw Limit{};
    const auto limit = 1U << std::popcount(f.free);
    for(unsigned val = 0; val < limit; ++val)
      f.pack[val] = scatter(val, f.free);

    // Index a row of the table by old A, old BC, new BC. Append the
    // choice of new A for the truth-table evaluation. Bit 31 is zero.
    f.permits.resize(1U << fixed, static_cast<Values>((1U << limit) - 1));
    for(auto& eq : f.equations) {
      unsigned reads = 0;
      for(auto& v : eq) {
        if(v.row < 0) {
          if(v.column == 0)
            v.index = position(f.old_a, lookback_ + v.row);
          else
            v.index = f.a_count + position(f.old_bc, lookback_ + v.row + 32 * (v.column - 1));
        } else if(v.row >= static_cast<int>(rows_)) {
          v.index = 31;
        } else if(v.column == 0) {
          if(!(f.free & (1U << v.row)))
            throw Limit{};
          v.index = fixed + position(f.free, v.row);
        } else {
          v.index = f.old_count + position(f.new_bc, v.row + 32 * (v.column - 1));
        }
        if(v.index < fixed)
          reads |= 1U << v.index;
      }
      std::array<Values, 1024> table{};
      for(unsigned x = 0; x < (1U << std::popcount(reads)); ++x) {
        const auto input = scatter(x, reads);
        for(unsigned a = 0; a < limit; ++a) {
          const auto raw = input | (a << fixed);
          unsigned code = 0;
          for(unsigned i = 0; i < eq.size(); ++i)
            code |= ((raw >> eq[i].index) & 1U) << i;
          if(rule.accepts(code))
            table[x] |= 1U << a;
        }
      }
      for(unsigned key = 0; key < f.permits.size(); ++key)
        f.permits[key] &= table[extract(key, reads)];
    }

    f.support.resize(1U << (f.old_count + std::popcount(f.new_bc >> 32)));
    const unsigned missing = (f.free | next.free) & ~b_mask;
    for(unsigned key = 0; key < f.permits.size(); ++key) {
      if(!f.permits[key])
        continue;
      const auto old = key & ((1U << f.old_count) - 1);
      const auto c = key >> (f.old_count + std::popcount(b_mask));
      auto& link = f.support[old | (c << f.old_count)];
      const auto present = scatter(key >> f.old_count, b_mask);
      // Some bits in the two phases need not occur in these equations.
      for(unsigned t = missing;; t = (t - 1) & missing) {
        const auto u = extract(present | t, f.free);
        const auto v = extract(present | t, next.free);
        if constexpr(wide)
          link[u] |= 1U << v;
        else
          link |= Word{1} << (8 * u + v);
        if(!t)
          break;
      }
    }
  }

  // Optional one-column probe. For the next triple D,A,B, compute all
  // still-possible old D bits given the full old A,B pair. In each phase
  // an eight-bit automaton tracks the last three D bits. A wider history
  // simply disables the probe's history refinement.
  struct Earlier {
    Word mask = 0;
    std::vector<std::uint8_t> advance;
  };
  std::vector<Earlier> before_;
  std::vector<unsigned> steps_;
  std::array<std::array<std::uint8_t, 256>, 8> projection_{};

  bool compile_history(const GeometryAcceptance& ca, const Geometry& geom, const RuleTable& rule, std::size_t h) {
    if(geom.long_window() > 32 || h > 1000000)
      return false;
    const auto start = geom.short_window();
    before_.resize(geom.subtile_count);
    for(unsigned row = start; row < start + geom.subtile_count; ++row) {
      const auto phase = geom.subtile_position(row);
      const auto& eq = full_equation(ca, phase);
      const auto t = time(geom, row);
      if(t != time(geom, row - eq[4].offset))
        return false;
      auto& part = before_[phase];
      for(auto v : eq)
        if(v.column)
          part.mask |= Word{1} << (2 * v.offset + (v.column - 1));
      const unsigned width = std::popcount(part.mask);
      std::array<unsigned, 10> indexes{};
      for(unsigned j = 0; j < eq.size(); ++j) {
        auto v = eq[j];
        if(v.column) {
          indexes[j] = position(part.mask, 2 * v.offset + (v.column - 1));
        } else {
          int rank = 3;
          for(unsigned k = 1; k <= v.offset; ++k)
            if(time(geom, static_cast<std::int64_t>(row) - k) == t)
              --rank;
          if(rank < 0)
            return false;
          indexes[j] = width + rank;
        }
      }
      part.advance.resize(256U << width);
      for(unsigned key = 0; key < (1U << width); ++key) {
        auto* table = part.advance.data() + (key << 8);
        std::array<unsigned, 8> moves{};
        for(unsigned d = 0; d < 16; ++d) {
          const auto raw = key | (d << width);
          unsigned code = 0;
          for(unsigned u = 0; u < eq.size(); ++u)
            code |= ((raw >> indexes[u]) & 1U) << u;
          if(rule.accepts(code))
            moves[d & 7] |= 1U << (d >> 1);
        }
        for(unsigned x = 1; x < 256; ++x)
          table[x] = table[x & (x - 1)] | moves[std::countr_zero(x)];
      }
    }
    for(unsigned j = 0; j < period_; ++j) {
      const auto mask = factors_[j].old_a;
      unsigned reads = 0;
      int rank = 3;
      for(unsigned k = 1; k <= lookback_; ++k) {
        if(time(geom, h - k) != j)
          continue;
        --rank;
        if((mask >> (lookback_ - k)) & 1U) {
          if(rank < 0)
            return false;
          reads |= 1U << rank;
        }
      }
      if(std::popcount(reads) != std::popcount(mask))
        return false;
      for(unsigned q = 1; q < 256; ++q)
        projection_[j][q] = projection_[j][q & (q - 1)] | (1U << extract(std::countr_zero(q), reads));
    }
    for(auto row = start; row < h; ++row)
      steps_.push_back(8 * geom.subtile_position(row) + time(geom, row));
    return true;
  }

public:
  PhaseProduct(const GeometryAcceptance& ca, const Geometry& geom, const RuleTable& rule, std::size_t h, unsigned rows)
      : period_(geom.period), lookback_(geom.history_window(geom.subtile_position(h))), rows_(rows) {
    if(period_ < 2 || period_ > 8 || rows_ > Bits * period_ || lookback_ > 32 || h < geom.long_window())
      throw Limit{};
    for(unsigned j = 0; j < rows_; ++j)
      factors_[time(geom, h + j)].free |= 1U << j;
    for(unsigned j = 0; j < period_; ++j)
      if(std::popcount(factors_[j].free) > static_cast<int>(Bits))
        throw Limit{};
    for(unsigned j = 0; j < rows_ + geom.short_window(); ++j) {
      const auto& eq = full_equation(ca, geom.subtile_position(h + j));
      const auto t = time(geom, h + j - eq[4].offset);
      auto& out = factors_[t].equations.emplace_back();
      for(unsigned i = 0; i < eq.size(); ++i) {
        const int row = static_cast<int>(j) - static_cast<int>(eq[i].offset);
        if(static_cast<int>(lookback_) + row < 0 || time(geom, h + j - eq[i].offset) != (t + (i == 9)) % period_)
          throw Limit{};
        out[i] = {eq[i].column, row, 0};
      }
    }
    for(unsigned j = 0; j < period_; ++j)
      compile(factors_[j], factors_[(j + 1) % period_], rule);
    if(!compile_history(ca, geom, rule, h))
      before_.clear();
  }

  // Triple bytes put A in bit 0, B in bit 1, and C in bit 2. Chronological
  // column words put the oldest row in the least significant bit.
  template <bool Filter = false> [[nodiscard]] Prefix prefix(const std::uint8_t* end) const {
    unsigned a = 0, b = 0, c = 0;
    const auto* bytes = end - lookback_;
    unsigned j = 0;
#if defined(__BMI2__)
    if constexpr(std::endian::native == std::endian::little) {
      for(; j + 8 <= lookback_; j += 8) {
        Word x;
        std::memcpy(&x, bytes + j, 8);
        a |= extract(x, 0x0101010101010101ULL) << j;
        b |= extract(x, 0x0202020202020202ULL) << j;
        c |= extract(x, 0x0404040404040404ULL) << j;
      }
    }
#endif
    for(; j < lookback_; ++j) {
      const auto x = bytes[j];
      a |= (x & 1U) << j;
      b |= ((x >> 1) & 1U) << j;
      c |= ((x >> 2) & 1U) << j;
    }
    Prefix result;
    for(unsigned t = 0; t < period_; ++t) {
      const auto& f = factors_[t];
      result.abc[t] = extract(a, f.old_a) | (extract((Word{c} << 32) | b, f.old_bc) << f.a_count);
      if constexpr(Filter)
        result.signature |= 1U << (4 * t + (extract(a, f.old_a) & 3U));
      result.ab[t] = extract((Word{b} << 32) | a, f.old_bc);
    }
    return result;
  }

  [[nodiscard]] Word history(const std::uint8_t* end) const {
    if(before_.empty())
      return ~Word{0};
    std::array<unsigned, 8> possible;
    possible.fill(1); // fresh @bg has only the all-zero D history
    const auto* ptr = end - steps_.size();
    Word past = 0;
    for(auto op : steps_) {
      past = (past << 2) | (*ptr++ & 3U);
      const auto& step = before_[op >> 3];
      auto& state = possible[op & 7];
      state = step.advance[(extract(past, step.mask) << 8) + state];
    }
    Word out = 0;
    for(unsigned t = 0; t < period_; ++t)
      out |= Word{projection_[t][possible[t]]} << (8 * t);
    return out;
  }

  // Enumerate a cyclic join of p small relations, starting in the phase
  // with the fewest alternatives. The callback can stop at the first hit.
  struct Unrestricted {
    void operator()() const {}
  };
  template <class Emit, class Guard = Unrestricted>
  bool cycle(const Product& domain, const Links& link, Emit emit, Guard guard = {}) const {
    unsigned first = 0, best = alphabet + 1;
    for(unsigned t = 0; t < period_; ++t) {
      const unsigned n = std::popcount(values(domain, t));
      if(n < best) {
        first = t;
        best = n;
      }
    }
    auto walk = [&](auto& self, unsigned t, unsigned choices, unsigned column, unsigned root) -> bool {
      const auto next = t + 1 == period_ ? 0 : t + 1;
      for(; choices; choices &= choices - 1) {
        guard();
        const unsigned val = std::countr_zero(choices);
        const unsigned available = successors(link[t], val) & values(domain, next);
        if(!available)
          continue;
        const auto x = column | factors_[t].pack[val];
        if(next == first) {
          if(((available >> root) & 1U) && emit(x))
            return true;
        } else if(self(self, next, available, x, t == first ? val : root)) {
          return true;
        }
      }
      return false;
    };
    return walk(walk, first, values(domain, first), 0, 0);
  }

  template <class Emit> bool enumerate(const Product& domain, Emit emit) const {
    Links any;
    if constexpr(wide) {
      for(auto& link : any)
        link.fill(65535U);
    } else {
      any.fill(~Word{0});
    }
    return cycle(domain, any, emit);
  }

  // A suffix supplies C exactly, B by phase sets. For each supported B,
  // compute a complete product for A. The optional lookahead only asks if
  // some D could work, leaving the product for A itself unchanged.
  template <bool Filter = false, class History, class Emit, class Guard = Unrestricted>
  void extend(const Prefix& old, const Product& choice_b, unsigned c, bool border, History histories, Emit emit,
              Guard guard = {}) const {
    Links link{};
    for(unsigned t = 0; t < period_; ++t) {
      const auto& f = factors_[t];
      const auto key = old.abc[t] | (extract(c, f.new_bc >> 32) << f.old_count);
      link[t] = f.support[key];
      if(empty(link[t]))
        return;
    }
    cycle(choice_b, link, [&](unsigned b) {
      Product choice_a{};
      for(unsigned t = 0; t < period_; ++t) {
        const auto& f = factors_[t];
        const auto key = old.abc[t] | (extract((Word{c} << 32) | b, f.new_bc) << f.old_count);
        const auto bits = f.permits[key];
        if(!bits)
          return false;
        if constexpr(wide)
          choice_a[t] = bits;
        else
          choice_a |= Word{bits} << (8 * t);
      }
      std::uint32_t compatible = 0;
      if(!border) {
        Links ahead{};
        const auto earlier = histories();
        for(unsigned t = 0; t < period_; ++t) {
          const auto& f = factors_[t];
          const auto key = old.ab[t] | (extract(b, f.new_bc >> 32) << f.bc_count);
          unsigned masks = (earlier >> (8 * t)) & ((1U << (1U << f.a_count)) - 1);
          if constexpr(Filter) {
            // An actual D,A,B continuation must support at least one
            // allowed A[t] -> A[t+1] link at every phase. Cache the
            // corresponding old D choices on the message. Projecting
            // to two bits can only add choices. A later incoming edge
            // still has to pass the full equations.
            const auto next = t + 1 == period_ ? 0 : t + 1;
            const Selection selected(values(choice_a, t), values(choice_a, next));
            for(; masks; masks &= masks - 1) {
              const auto d = std::countr_zero(masks);
              const bool allowed = selected.add(ahead[t], f.support[(key << f.a_count) | d]);
              compatible |= static_cast<unsigned>(allowed) << (4 * t + (d & 3));
            }
          } else {
            for(; masks; masks &= masks - 1)
              merge(ahead[t], f.support[(key << f.a_count) | std::countr_zero(masks)]);
          }
          if(empty(ahead[t]))
            return false;
        }
        if(!cycle(choice_a, ahead, [](unsigned) { return true; }, guard))
          return false;
      }
      if constexpr(Filter)
        return emit(choice_a, b, compatible);
      else
        return emit(choice_a, b);
    }, guard);
  }
};

using PhaseTail = PhaseProduct<3>;
using WidePhaseTail = PhaseProduct<4>;

} // namespace rlife::llsss
