#pragma once

#include "geometry.hpp"
#include "rule.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

#if defined(__BMI2__)
#include <immintrin.h>
#endif

namespace rlife::llsss::experiment {

// A strip assignment consists of L = 2p+K rows of an adjacent pair.
// Think of this as an arc from its first L-1 rows to its last L-1.
// Any finite ship padded by zeros must survive BOTH projections:
//   1. a path across the width, consistent over this whole window,
//   2. a path down this pair of columns, from blank back to blank.
// Intersect to a fixed point, or stop early with a weaker test.
class StripTables {
public:
  using Word = std::uint64_t;
  using Id = std::uint32_t;
  using Byte = std::uint8_t;
  using Table = std::vector<Byte>;

  unsigned period, displacement, pairs, block, length, columns, vertices, classes;
  EdgeMode left;

  // Each vertex uses one chronological pair word, newest two bits low,
  // with left cell high in each pair. Its four outgoing arcs fit in a nibble.
  std::vector<Table> arcs;
  std::vector<unsigned> category;
  std::vector<Word> allow;

  StripTables(const RuleTable& rule, const Geometry& g, unsigned width, EdgeMode edge, unsigned rows, bool reverse = false)
      : period(g.period), displacement(g.displacement), pairs(width - 1), block(rows), length(2 * period + rows), left(edge) {
    if(g.diagonal() || g.subtile_count != 1 || !displacement || displacement >= period || !block ||
       block > std::min(period, 3U) || width < 3 || width > 256 || period > 7 || length > 15 || !rule.accepts(0) ||
       (edge != EdgeMode::Odd && edge != EdgeMode::Even && edge != EdgeMode::Background))
      throw std::invalid_argument("need coprime orthogonal 0 < k < p <= 7, stable blank, "
                                  "1..min(p,3) rows, 2p+K <= 15, left bg, odd or even");
    columns = 1U << length;
    vertices = 1U << (2 * (length - 1));
    classes = 1U << (2 * block);
    if(Word{vertices} * (pairs + 5) > (Word{6} << 30))
      throw std::invalid_argument("strip tables exceed 6 GiB");
    compile(rule, reverse);
    arcs.resize(pairs);
    for(auto& a : arcs)
      a.assign(vertices, 15);
    auto blank = [](Table& t) {
      std::fill(t.begin(), t.end(), 0);
      t[0] = 1;
    };
    blank(arcs.back());
    if(left == EdgeMode::Background) {
      blank(arcs.front());
    } else {
      // Even reflection duplicates the first two columns. Odd reflection
      // has a complete equation at the first column with inputs B,A,B.
      for(Id z = 0; z < 4 * vertices; ++z) {
        const auto a = column(z >> 1), b = column(z);
        if(left == EdgeMode::Even ? a != b : !permitted(b, a, b))
          arcs.front()[z >> 2] &= ~(1U << (z & 3));
      }
    }
    mark_.resize(vertices);
  }

  bool permitted(Id a, Id b, Id c) const {
    return allow[b * classes + category[a]] & (Word{1} << category[c]);
  }

  Word total() const {
    Word sum = 0;
    for(const auto& t : arcs)
      for(auto cell : t)
        sum += std::popcount(cell);
    return sum;
  }

  void refine(unsigned passes, bool trace) {
    const auto start = std::chrono::steady_clock::now();
    // Once a layer has been checked vertically, recheck it only if
    // a horizontal pass removed something from it.
    std::vector<Byte> dirty(pairs, 1);
    for(unsigned i = 0; i < passes; ++i) {
      horizontal<true>(dirty);
      horizontal<false>(dirty);
      const auto middle = trace ? total() : 0;
      bool changed = false;
      for(unsigned j = 0; j < pairs; ++j) {
        if(dirty[j]) {
          changed |= vertical(arcs[j]);
          dirty[j] = 0;
        }
      }
      if(trace) {
        const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::cerr << "pass," << i + 1 << ',' << middle << ',' << total() << ',' << seconds << '\n';
      }
      // The two horizontal sweeps already retain exactly the projections
      // of all valid width paths for this window. If no vertical reduction
      // followed, no further pass can help.
      if(!changed)
        break;
    }
  }

  // Optionally remember vertical paths at each *triple* of columns.
  // A word is 2p+1 rows, with a 2p-row history indexing eight bits.
  // Overlap between neighboring triples is a complete pair word.
  std::vector<Table> triples;

  unsigned consecutive(unsigned i, Id a, Id b, Id c) const {
    if(triples.empty())
      return 255;
    auto key = spread(a) << 2 | spread(b) << 1 | spread(c);
    return triples[i][key];
  }

  void tighten(const RuleTable& rule, unsigned limit, bool reverse, bool trace) {
    if(!limit)
      return;
    if(block != 1 || period > 4)
      throw std::invalid_argument("triple refinement needs K=1 and p <= 4");
    const auto start = std::chrono::steady_clock::now();
    const auto count = 1U << (6 * period);
    const unsigned d = reverse ? period + displacement : period - displacement;
    // mask triples are ordered ABC with A high. A totalistic rule
    // agrees with its left-right reflection.
    std::array<Byte, 128> valid{};
    for(unsigned key = 0; key < 128; ++key)
      for(unsigned bot = 0; bot < 8; ++bot)
        if(rule.accepts((key & 63) | (bot << 6) | ((key >> 6) << 9)))
          valid[key] |= 1U << bot;
    std::array<Byte, 16> lift_ab{}, lift_bc{};
    std::array<Byte, 256> fold_ab{}, fold_bc{};
    for(unsigned mask = 0; mask < 256; ++mask) {
      for(unsigned j = 0; j < 8; ++j) {
        if(mask < 16) {
          if(mask & (1U << (j >> 1)))
            lift_ab[mask] |= 1U << j;
          if(mask & (1U << (j & 3)))
            lift_bc[mask] |= 1U << j;
        }
        if(mask & (1U << j)) {
          fold_ab[mask] |= 1U << (j >> 1);
          fold_bc[mask] |= 1U << (j & 3);
        }
      }
    }

    triples.resize(pairs - 1);
    std::vector<Table> old_ab(pairs - 1), old_bc(pairs - 1);
    std::vector<Id> queue;
    Table mark(count), active(count);
    for(unsigned pass = 0; pass < limit; ++pass) {
      unsigned built = 0;
      for(Id j = 0; j + 1 < pairs; ++j) {
        const Id i = (pass & 1) ? j : pairs - 2 - j;
        auto& ab = arcs[i];
        auto& bc = arcs[i + 1];
        if(ab == old_ab[i] && bc == old_bc[i])
          continue;
        ++built;
        // Generate the transitions on first visit. An arc needs both
        // neighboring pair histories and the exact equation centered at B.
        queue.assign(1, 0);
        std::fill(mark.begin(), mark.end(), 0);
        mark[0] = 1;
        for(Id k = 0; k < queue.size(); ++k) {
          const auto v = queue[k];
          const auto top = v >> (6 * period - 3);
          const auto mid = (v >> (3 * (period - 1))) & 7;
          const auto y = (v >> (3 * (d - 1) + 1)) & 1;
          unsigned bits = valid[top | (mid << 3) | (y << 6)] & lift_ab[ab[project(v >> 1)]] & lift_bc[bc[project(v)]];
          active[v] = bits;
          for(; bits; bits &= bits - 1) {
            const Id w = ((v << 3) | std::countr_zero(bits)) & (count - 1);
            if(!mark[w]) {
              mark[w] = 1;
              queue.push_back(w);
            }
          }
        }

        // Walk back within the forward set. At each predecessor
        // record all the exits that can return to zero.
        auto& exits = triples[i];
        exits.assign(count, 0);
        mark[0] = 2;
        queue.assign(1, 0);
        for(Id k = 0; k < queue.size(); ++k) {
          const auto v = queue[k];
          const unsigned bit = 1U << (v & 7);
          for(unsigned a = 0; a < 8; ++a) {
            const auto u = (v >> 3) | (a * (count >> 3));
            if(mark[u] && (active[u] & bit)) {
              exits[u] |= bit;
              if(mark[u] == 1) {
                mark[u] = 2;
                queue.push_back(u);
              }
            }
          }
        }
        std::fill(ab.begin(), ab.end(), 0);
        std::fill(bc.begin(), bc.end(), 0);
        for(Id v : queue) {
          ab[project(v >> 1)] |= fold_ab[exits[v]];
          bc[project(v)] |= fold_bc[exits[v]];
        }
        // Repeating this projection on exactly its own output is
        // idempotent. Revisit only after a neighbor deletes a word.
        old_ab[i] = ab;
        old_bc[i] = bc;
      }
      if(trace) {
        const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        std::cerr << "triple," << pass + 1 << ',' << built << ',' << total() << ',' << seconds << '\n';
      }
      if(!built)
        break;
    }
  }

private:
  static Id spread(Id v) {
#if defined(__BMI2__)
    return _pdep_u32(v, 0x49249249U);
#else
    Id out = 0;
    for(unsigned i = 0; v; v >>= 1, i += 3)
      out |= (v & 1) << i;
    return out;
#endif
  }

  static Id project(Id v) {
#if defined(__BMI2__)
    return _pext_u32(v, 0xdb6db6dbU);
#else
    Id out = 0;
    for(unsigned i = 0; v; v >>= 3, i += 2)
      out |= (v & 3) << i;
    return out;
#endif
  }


  std::vector<Id> queue_;
  Table mark_;

  static Id column(Id x) {
#if defined(__BMI2__)
    return _pext_u32(x, 0x55555555U);
#else
    x &= 0x55555555U;
    x = (x | (x >> 1)) & 0x33333333U;
    x = (x | (x >> 2)) & 0x0f0f0f0fU;
    x = (x | (x >> 4)) & 0x00ff00ffU;
    return (x | (x >> 8)) & 65535U;
#endif
  }

  // An outer column influences a centered totalistic equation only
  // through the number of live cells in three rows. K counts in 0..3
  // give at most 64 equivalence classes, even when L is much larger.
  void compile(const RuleTable& rule, bool reverse) {
    std::array<std::array<int, 9>, 2> answer;
    for(auto& row : answer)
      row.fill(-1);
    for(unsigned i = 0; i < 512; ++i) {
      auto& v = answer[(i >> 4) & 1][std::popcount(i & ~16U)];
      auto b = rule.accepts(i | 512);
      if(v != -1 && v != b)
        throw std::invalid_argument("strip tables require a totalistic rule");
      v = b;
    }
    category.resize(columns);
    unsigned triple = 1U | (1U << period) | (1U << (2 * period));
    for(unsigned v = 0; v < columns; ++v)
      for(unsigned j = 0; j < block; ++j)
        category[v] |= std::popcount((v >> j) & triple) << (2 * j);

    allow.resize(columns * classes);
    for(unsigned v = 0; v < columns; ++v)
      for(unsigned x = 0; x < classes; ++x)
        for(unsigned y = 0; y < classes; ++y) {
          bool ok = true;
          for(unsigned j = 0; j < block; ++j) {
            const auto center = (v >> (period + j)) & 1;
            const auto expected = (v >> ((reverse ? period + displacement : period - displacement) + j)) & 1;
            auto count = [j](unsigned code) { return (code >> (2 * j)) & 3; };
            const auto n = count(x) + count(y) + count(category[v]) - center;
            if(static_cast<unsigned>(answer[center][n]) != expected) {
              ok = false;
              break;
            }
          }
          if(ok)
            allow[v * classes + x] |= Word{1} << y;
        }
  }

  // Hold the shared column v fixed. The neighboring column on the
  // processed side can be summarized exactly by its set of categories.
  template <bool FromRight>
  void horizontal(std::vector<Byte>& dirty) {
    std::vector<Word> src(columns), dst(columns);
    for(unsigned pos = 0; pos < pairs; ++pos) {
      const auto i = FromRight ? pairs - 1 - pos : pos;
      auto& t = arcs[i];
      std::fill(dst.begin(), dst.end(), 0);
      for(Id old = 0; old < vertices; ++old) {
        for(auto ext = t[old]; ext; ext &= ext - 1) {
          const auto pair = std::countr_zero(ext);
          const Id z = (old << 2) | pair;
          const auto u = column(z >> FromRight), v = column(z >> !FromRight);
          if(pos && !(allow[v * classes + category[u]] & src[v])) {
            t[old] &= ~(1U << pair);
            dirty[i] = 1;
          } else {
            dst[u] |= Word{1} << category[v];
          }
        }
      }
      src.swap(dst);
    }
  }

  // Forward from blank, then backward to blank within that reachable set.
  bool vertical(Table& t) {
    std::fill(mark_.begin(), mark_.end(), 0);
    queue_.assign(1, 0);
    mark_[0] = 1;
    for(unsigned i = 0; i < queue_.size(); ++i) {
      const auto v = queue_[i];
      for(auto m = t[v]; m; m &= m - 1) {
        const Id w = ((v << 2) | std::countr_zero(m)) & (vertices - 1);
        if(!mark_[w]) {
          mark_[w] = 1;
          queue_.push_back(w);
        }
      }
    }
    queue_.assign(1, 0);
    mark_[0] = 2;
    for(unsigned i = 0; i < queue_.size(); ++i) {
      const auto v = queue_[i];
      for(unsigned a = 0; a < 4; ++a) {
        auto u = (v >> 2) + a * (vertices >> 2);
        if(mark_[u] == 1 && ((t[u] >> (v & 3)) & 1)) {
          mark_[u] = 2;
          queue_.push_back(u);
        }
      }
    }
    bool changed = false;
    for(Id v = 0; v < vertices; ++v) {
      auto before = t[v];
      if(!before)
        continue;
      if(mark_[v] != 2) {
        t[v] = 0;
      } else {
        for(auto m = before; m; m &= m - 1) {
          const auto a = std::countr_zero(m);
          if(mark_[((v << 2) | a) & (vertices - 1)] != 2)
            t[v] &= ~(1U << a);
        }
      }
      changed |= t[v] != before;
    }
    return changed;
  }
};

} // namespace rlife::llsss::experiment
