#pragma once

// One explicit graph shared across all width positions.
#include "geometry_acceptance.hpp"
#include "geometry_render.hpp"
#include "row_order.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
using namespace rlife::llsss;

using Id = std::uint32_t;
using Word = std::uint64_t;
using Byte = std::uint8_t;
constexpr Id nil = std::numeric_limits<Id>::max();

// Each vertex still denotes one exact history. Its two 32-bit fields
// cache only the recent cells for computing future geometry masks.
struct Vertex {
  Id a, b;
  Id first = 0;
  Id reverse = 0; // incoming offset, or ID of the mirror vertex
  bool left = false, witness = false;
};

struct Arc {
  Id data;
  Arc(Id dest = 0, Byte mask = 0) : data((dest << 8) | mask) {}
  [[nodiscard]] Id to() const { return data >> 8; }
  [[nodiscard]] Byte mask() const { return data & 255; }
};

struct Graph {
  std::vector<Vertex> vertices;
  std::vector<Arc> out, in;

  [[nodiscard]] Id end(Id v, bool reverse = false) const {
    if(reverse)
      return v + 1 == vertices.size() ? in.size() : vertices[v + 1].reverse;
    return v + 1 == vertices.size() ? out.size() : vertices[v + 1].first;
  }

  void transpose() {
    for(const auto edge : out)
      ++vertices[edge.to()].reverse;
    Id total = 0;
    for(auto& v : vertices) {
      total += v.reverse;
      v.reverse = total;
    }
    in.resize(total);
    for(Id v = 0; v < vertices.size(); ++v)
      for(Id i = vertices[v].first; i < end(v); ++i)
        in[--vertices[out[i].to()].reverse] = Arc(v, out[i].mask());
  }
};

// A search step extends every old pair by four possible new labels.
// The low nibble is ordinary reach, the high nibble is reach having
// witnessed a live cell in the first tile. Move both across one old arc.
template <bool Reverse> const auto& transfers() {
  static const auto table = [] {
    std::array<Byte, 65536> values{};
    for(unsigned m = 1; m < 256; ++m) {
      std::array<Byte, 4> to{};
      for(unsigned t = 0; t < 8; ++t)
        if(m & (1U << t))
          to[Reverse ? t % 4 : t / 2] |= 1U << (Reverse ? t / 2 : t % 4);
      for(unsigned x = 1; x < 256; ++x) {
        const unsigned bit = std::countr_zero(x);
        values[256 * m + x] = values[256 * m + (x & (x - 1))] | (to[bit & 3] << (bit & 4));
      }
    }
    return values;
  }();
  return table;
}

struct Distance {
  Byte left = 255, right = 255;
  Byte left_hit = 255, right_hit = 255;
  bool source = false, witness = false;

  [[nodiscard]] unsigned joined(const Distance& other, bool require_hit) const {
    if(require_hit)
      return std::min(left + other.right_hit, left_hit + other.right);
    return left + other.right;
  }
};

struct Capacity : std::runtime_error {
  using std::runtime_error::runtime_error;
};

struct Horizontal {
  experiment::RowOrder order;
  bool varied = false, positions = false;
  std::pair<Word, Word> counts{};
  Geometry geometry;
  RuleTable rule;
  GeometryAcceptance ca;
  EdgeMode left;
  bool symmetric;
  unsigned limit, start, tile;
  Graph old;
  std::vector<std::vector<Id>> parents;
  unsigned h;
  Id cap;

  Horizontal(const std::string& r, const std::string& g, unsigned width, const std::string& edge, Id cap)
      : geometry(Geometry::parse(g)), rule(RuleTable::parse(r)), left(parse_edge(edge)),
        symmetric(!geometry.diagonal() && left == EdgeMode::Background),
        limit(width - 2), start(geometry.short_window()), tile(geometry.subtile_count), h(start), cap(cap) {
    if(width < 3 || width > 251 || geometry.long_window() > 33 || !rule.accepts(0) || !cap || cap == nil)
      throw std::runtime_error("need width 3..251, lookback <= 32 bits, stable zero and a positive 32-bit arc cap");
    geometry.validate_edges(left, EdgeMode::Background);
    ca.build(geometry, rule, left, EdgeMode::Background);
    old.vertices.push_back({0, 0, 0, 0, true, false});
    old.out.emplace_back(0, active(old.vertices[0], old.vertices[0], h));
    if(!symmetric)
      old.transpose();
  }

  [[nodiscard]] Byte active(const Vertex& a, const Vertex& b, unsigned row) const {
    if(varied)
      return order.mask(a.a, a.b, b.b);
#if defined(__BMI2__)
    if(auto mask = ca.packed_history_mask()) {
      constexpr Word low = 0x1249249249249249ULL;
      const auto triple = _pdep_u64(a.a, low) | _pdep_u64(a.b, low << 1) | _pdep_u64(b.b, low << 2);
      return ca.packed_history_table()[_pext_u64(triple, mask)];
    }
#endif
    Byte bytes[32];
    const auto depth = start + row % tile;
    for(unsigned j = 0; j < depth; ++j)
      bytes[depth - j - 1] = ((a.a >> j) & 1U) | (((a.b >> j) & 1U) << 1) | (((b.b >> j) & 1U) << 2);
    return ca.interior_mask(bytes, depth);
  }

  [[nodiscard]] bool supports(const Vertex& v, unsigned ab) const {
    if(varied) {
      // On the odd axis, the reflected triple is B,A,B.
      return (order.mask(v.b, v.a, v.b) >> (ab | ((ab & 1U) << 2))) & 1U;
    }
    Byte bytes[32];
    const auto depth = start + h % tile;
    for(unsigned j = 0; j < depth; ++j)
      bytes[depth - j - 1] = (((v.a >> j) & 1U) << 1) | ((v.b >> j) & 1U);
    return ca.boundary_step(bytes, depth, left, Side::Left, ab).accepted;
  }

  // A BFS layer is a horizontal distance. Combine all newly reached
  // labels at one old vertex before scanning its adjacency list.
  template <bool Reverse> void bfs(std::vector<Distance>& data) const {
    const auto& table = transfers<Reverse>();
    const auto& arcs = Reverse ? old.in : old.out;
    const auto n = old.vertices.size();
    std::vector<Byte> pending(n), done(n), witness(n);
    std::vector<Id> queue, layer;
    auto stage = [&](Id v, Byte mask) {
      mask &= ~done[v];
      if(!mask)
        return;
      if(!pending[v])
        queue.push_back(v);
      pending[v] |= mask;
    };
    for(Id v = 0; v < n; ++v) {
      unsigned seeds = 0;
      for(unsigned j = 0; j < 4; ++j) {
        const auto& x = data[4 * v + j];
        witness[v] |= x.witness << j;
        seeds |= x.source << j;
      }
      if constexpr(!Reverse)
        stage(v, seeds);
    }
    if constexpr(Reverse)
      stage(0, 1); // the right pair has the all-zero history
    for(unsigned d = 0; d <= limit && !queue.empty(); ++d) {
      layer.clear();
      for(auto v : queue) {
        Byte mask = pending[v];
        pending[v] = 0;
        mask |= (mask & witness[v]) << 4;
        mask &= ~done[v];
        done[v] |= mask;
        for(unsigned bits = mask; bits; bits &= bits - 1) {
          const auto bit = std::countr_zero(bits);
          auto& state = data[4 * v + (bit & 3)];
          if constexpr(Reverse)
            (bit < 4 ? state.right : state.right_hit) = d;
          else
            (bit < 4 ? state.left : state.left_hit) = d;
        }
        layer.push_back((v << 8) | mask);
      }
      queue.clear();
      if(d == limit)
        break;
      for(const auto state : layer) {
        const auto v = state >> 8;
        const auto end = old.end(v, Reverse);
        for(auto i = Reverse ? old.vertices[v].reverse : old.vertices[v].first; i < end; ++i) {
          const auto arc = arcs[i];
          stage(arc.to(), table[256 * arc.mask() + (state & 255)]);
        }
      }
    }
  }

  [[nodiscard]] Id mirror(Id x) const {
    const auto id = old.vertices[x >> 2].reverse;
    return 4 * id + ((x & 1U) << 1) + ((x >> 1) & 1U);
  }

  // The backward half of a two-ended search permits a blank run-in.
  // The forward half and ordinary searches enforce the first active tile.
  template <bool Profiling = false, bool RequireWitness = true> bool step() {
    const auto n = old.vertices.size();
    const bool enforce = RequireWitness && h + 1 >= start + tile;
    std::vector<Distance> data(n * 4);
    for(Id v = 0; v < n; ++v) {
      const auto& parent = old.vertices[v];
      for(unsigned j = 0; j < 4; ++j) {
        auto& child = data[4 * v + j];
        child.witness = parent.witness || (h < start + tile && j);
        child.source = parent.left && (left == EdgeMode::Background ? v == 0 && !j : supports(parent, j));
      }
    }
    bfs<false>(data);
    if(symmetric) {
      // Only for orthogonal background/background, reflection reverses
      // arcs by swapping the two columns of every pair, without a shift.
      for(Id x = 0; x < data.size(); ++x) {
        const auto& reflected = data[mirror(x)];
        data[x].right = reflected.left;
        data[x].right_hit = reflected.left_hit;
      }
    } else {
      bfs<true>(data);
    }

    Graph next;
    std::vector<Id> number(n * 4, nil);
    auto& parent = parents.emplace_back();
    for(Id x = 0; x < data.size(); ++x) {
      const auto& v = data[x];
      if(v.joined(v, enforce) > limit)
        continue;
      if(next.vertices.size() >= (1U << 24))
        throw Capacity("width graph exceeds 24-bit vertex IDs");
      number[x] = next.vertices.size();
      const auto& prev = old.vertices[x >> 2];
      next.vertices.push_back({(prev.a << 1) | ((x >> 1) & 1U), (prev.b << 1) | (x & 1U), 0, 0, v.source, v.witness});
      parent.push_back(x);
    }
    if(next.vertices.empty())
      return false;
    if(number[0] != 0)
      throw std::logic_error("missing right background");

    if constexpr(!Profiling)
      varied = order.prepare(rule, h + 1);
    next.out.reserve(std::min<std::size_t>(old.out.size() * 2 + 10, cap));
    for(Id i = 0; i < parent.size(); ++i) {
      auto& current = next.vertices[i];
      current.first = next.out.size();
      const Id x = parent[i];
      if(symmetric) {
        current.reverse = number[mirror(x)];
        if(current.reverse == nil)
          throw std::logic_error("missing reflected vertex");
      }
      const auto end = old.end(x >> 2);
      for(Id k = old.vertices[x >> 2].first; k < end; ++k) {
        const auto edge = old.out[k];
        unsigned bits = (edge.mask() >> (2 * (x & 3U))) & 3U;
        for(; bits; bits &= bits - 1) {
          const auto y = 4 * edge.to() + ((x & 1U) << 1) + std::countr_zero(bits);
          if(number[y] == nil || data[x].joined(data[y], enforce) >= limit)
            continue;
          if(next.out.size() >= cap)
            throw Capacity("width graph arc cap");
          if constexpr(Profiling)
            next.out.emplace_back(number[y]);
          else
            next.out.emplace_back(number[y], active(current, next.vertices[number[y]], h + 1));
        }
      }
    }
    if(!symmetric && !Profiling)
      next.transpose();
    if(positions)
      count_positions(next, parent, data, enforce);
    old = std::move(next);
    ++h;
    return true;
  }

  // Recover the number of appearances across *individual* columns for
  // comparison with the native solver. Prefix lengths need not form an
  // interval at a mirror. Track each length separately. On the right a
  // shortest suffix suffices because the last pair can always be padded.
  void count_positions(const Graph& graph, const std::vector<Id>& parent, const std::vector<Distance>& data, bool enforce) {
    counts = {};
    std::vector<Byte> current(parent.size()), next(parent.size());
    std::vector<Id> active, queued;
    for(Id v = 0; v < parent.size(); ++v) {
      if(graph.vertices[v].left) {
        current[v] = 1;
        active.push_back(v);
      }
    }
    auto fits = [&](Id v, unsigned used, bool hit) {
      const auto& d = data[parent[v]];
      return used + (hit || !enforce ? d.right : d.right_hit) <= limit;
    };
    for(unsigned d = 0; d <= limit && !active.empty(); ++d) {
      for(auto v : active) {
        const auto& vertex = graph.vertices[v];
        const bool hit = current[v] == 2 || vertex.witness;
        current[v] = 0;
        if(!fits(v, d, hit))
          continue;
        ++counts.first;
        for(auto j = vertex.first; j < graph.end(v); ++j) {
          const auto w = graph.out[j].to();
          if(!fits(w, d + 1, hit))
            continue;
          ++counts.second;
          if(!next[w])
            queued.push_back(w);
          next[w] = std::max(next[w], static_cast<Byte>(1 + hit));
        }
      }
      current.swap(next);
      active.swap(queued);
      queued.clear();
    }
  }

  // The old arcs store the transfer mask for a particular next row.
  // When comparing orders, change only that mask on the same graph.
  void choose(unsigned row) {
    order.push(h, row);
    varied = order.prepare(rule, h);
    for(Id v = 0; v < old.vertices.size(); ++v) {
      for(auto j = old.vertices[v].first; j < old.end(v); ++j) {
        auto& arc = old.out[j];
        arc = Arc(arc.to(), active(old.vertices[v], old.vertices[arc.to()], h));
      }
      if(!symmetric)
        old.vertices[v].reverse = 0;
    }
    if(!symmetric)
      old.transpose();
  }

  // Each nonempty subset is explored once, by adding its largest
  // element last. The supported histories depend only on the subset.
  // A capacity stop here leaves some costs unknown and is reported.
  void profile(unsigned begin, unsigned length) {
    order.start(geometry, left, begin, length);
    auto report = [&](unsigned set) {
      std::cout << "subset," << set << ',' << old.vertices.size() << ',' << old.out.size()
                << ',' << counts.first << ',' << counts.second << '\n';
    };
    report(0);
    auto dfs = [&](auto& self, unsigned mask, unsigned j) -> void {
      for(unsigned r = j; r < length; ++r) {
        const auto subset = mask | (1U << r);
        auto saved = old;
        const auto depth = h;
        choose(begin + r);
        bool any = false;
        try {
          any = step<true>();
          if(!any)
            std::cout << "empty," << subset << '\n';
        } catch(const Capacity&) {
          std::cout << "capacity," << subset << '\n';
        }
        if(any) {
          report(subset);
          self(self, subset, r + 1);
        }
        old = std::move(saved);
        h = depth;
        parents.resize(h - start);
        order.pop(h);
      }
    };
    dfs(dfs, 0, 0);
  }


  // At each complete tile test for a path whose last S rows are zero.
  // The first possible return has a live cell in the preceding tile.
  bool finish() const {
    if(h < 2 * start + tile || h % tile)
      return false;
    const auto tail = order.closing_mask(h, start);
    if(!tail)
      return false;
    std::vector<Id> pred(old.vertices.size() * 2, nil), queue;
    auto add = [&](Id v, bool witnessed, Id prev) {
      const auto& x = old.vertices[v];
      if((x.a | x.b) & tail)
        return;
      Id i = 2 * v + (witnessed || x.witness);
      if(pred[i] == nil) {
        pred[i] = prev;
        queue.push_back(i);
      }
    };
    for(Id i = 0; i < old.vertices.size(); ++i)
      if(old.vertices[i].left)
        add(i, false, nil - 1);
    std::size_t first = 0;
    for(unsigned dist = 0; dist < limit && first < queue.size(); ++dist) {
      const auto end = queue.size();
      for(auto j = first; j < end; ++j) {
        const auto k = queue[j];
        for(auto e = old.vertices[k >> 1].first; e < old.end(k >> 1); ++e)
          add(old.out[e].to(), k & 1U, k);
      }
      if(pred[1] != nil) {
        std::vector<Id> path;
        for(auto x = 1U; x != nil - 1; x = pred[x])
          path.push_back(x >> 1);
        std::reverse(path.begin(), path.end());
        if(path.size() > limit + 1)
          throw std::logic_error("path exceeds width");
        Board board(h, std::vector<Byte>(limit + 2));
        for(unsigned pos = 0; pos < path.size(); ++pos) {
          Id v = path[pos];
          for(unsigned row = h; row > start; --row) {
            const auto x = parents[row - 1 - start][v];
            if(!pos)
              board[order.logical(row - 1)][pos] = (x >> 1) & 1U;
            else if(board[order.logical(row - 1)][pos] != ((x >> 1) & 1U))
              throw std::logic_error("inconsistent column");
            board[order.logical(row - 1)][pos + 1] = x & 1U;
            v = x >> 2;
          }
        }
        // An earlier solution may have been padded through a permutation.
        while(std::ranges::all_of(board.back(), [](auto x) { return !x; }))
          board.pop_back();
        board.resize(((board.size() + tile - 1) / tile) * tile + start, std::vector<Byte>(limit + 2));
        if(board.size() > h)
          throw std::logic_error("return outside the ordered bound");
        const auto image = render_phase_montage(geometry, board, left, EdgeMode::Background);
        std::cout << "completion " << board.size() << '\n';
        for(const auto& row : image) {
          for(auto x : row)
            std::cout << (x ? '#' : '.');
          std::cout << '\n';
        }
        return true;
      }
      first = end;
    }
    return false;
  }
};

unsigned number(std::string_view arg) {
  unsigned result = 0;
  const auto end = arg.data() + arg.size();
  const auto parsed = std::from_chars(arg.data(), end, result);
  if(parsed.ec != std::errc{} || parsed.ptr != end)
    throw std::runtime_error("expected an unsigned integer");
  return result;
}

} // namespace
