#pragma once

#include "geometry_render.hpp"
#include "row_cycle.hpp"

#include <optional>

namespace rlife::llsss::rows {

inline bool glide(EdgeMode edge) {
  return edge == EdgeMode::GlideOdd || edge == EdgeMode::GlideEven;
}

// At fixed t let q be y (orthogonal) or x+y (diagonal). Within a
// longitudinal tile order the rows by p*q + speed*t + rank(t). The
// last term breaks ties between phases at equal W.
// A spatial step in q costs exactly p slots. Two such steps restore
// diagonal parity. A glide pairs phases t and t+p/2 at the SAME W.
struct LatticeOrder {
  static constexpr int max_period = Order::max_period;
  const int p, tile, scale, stride;
  const EdgeMode edge;
  const bool paired, odd;
  const unsigned first, bits;
  std::array<int, max_period> jump{}, next{}, previous{};
  std::array<unsigned, max_period> parity{};
  std::array<int, max_period> rank{};
  std::array<unsigned, 2> live_bits{};
  struct Symmetry {
    std::array<unsigned, 2 * max_period> from{};
    bool reverse;
  };
  std::vector<Symmetry> symmetries;
  std::vector<Row> mirror;
  const int ties;

  static unsigned left(bool diagonal, EdgeMode edge) {
    if(edge == EdgeMode::Background)
      return diagonal ? 4 : 2;
    return (diagonal ? 1 : 0) + (edge == EdgeMode::GlideEven);
  }

  static std::size_t width(const Geometry& g, EdgeMode edge, std::size_t n, bool trim_diagonal = false) {
    const unsigned scale = g.diagonal() ? 2 : 1;
    const auto padding = 2 + (left(g.diagonal(), edge) + trim_diagonal) / scale;
    return n > padding ? n - padding : 0;
  }

  LatticeOrder(const Geometry& g, EdgeMode mode, std::size_t n, bool trim_diagonal = false)
      : p(g.period), tile(g.subtile_count), scale(g.diagonal() ? 2 : 1), stride(p * scale),
        edge(mode), paired(glide(edge)), odd(mode == EdgeMode::Odd || mode == EdgeMode::GlideOdd),
        first(left(g.diagonal(), mode)), bits(width(g, mode, n, trim_diagonal) + paired), ties(std::gcd(scale * g.displacement, p)) {
    g.validate_edge(mode);
    if(p > max_period || !g.displacement || g.displacement >= p || (!g.diagonal() && !paired) ||
       !width(g, mode, n, trim_diagonal) || bits > Table<1>::max_bits)
      throw std::invalid_argument("invalid diagonal or glide row dimensions");
    const int speed = scale * g.displacement;
    for(int t = 0; t < p; ++t) {
      const int r = t / (p / ties);
      rank[t] = paired ? (2 * r) % ties + (r >= ties / 2) : r;
    }
    auto slot = [&](int t) { return speed * t % p + rank[t]; };
    for(int t = 0; t < p; ++t) {
      const int u = (t + 1) % p, a = slot(t), b = slot(u);
      next[a] = b;
      previous[b] = a;
      jump[a] = speed + rank[u] - rank[t];
      // At flattened index a, q = -floor(speed*t/p). Transverse
      // coordinates start at first, so active bits have parity q-first.
      parity[a] = ((speed * t / p) ^ first) & (scale - 1);
    }
    // The second parity is shorter exactly when the active interval
    // starts and ends (exclusive) on different parities.
    live_bits[0] = bits - paired;
    live_bits[1] = live_bits[0] - (g.diagonal() && (odd != trim_diagonal));

    // Shift time by m*p/ties and q by -m*speed/ties. This fixes W.
    // A diagonal shift by an odd number of rows must also change the
    // parity of x-y. With two dead edges, reflecting the entire strip
    // does just that. It maps u to 2*N-1-u and reverses the row bits.
    for(int m = 1; m < ties; ++m) {
      const bool reverse = g.diagonal() && ((m * speed / ties) & 1);
      if(reverse && (mode != EdgeMode::Background || trim_diagonal))
        continue;
      if(reverse && mirror.empty()) {
        mirror.resize(1U << bits);
        for(unsigned x = 1; x < mirror.size(); ++x)
          mirror[x] = (mirror[x >> 1] >> 1) | ((x & 1U) << (bits - 1));
      }
      auto& transform = symmetries.emplace_back();
      transform.reverse = reverse;
      for(int a = 0; a < stride; a += ties)
        for(int r = 0; r < ties; ++r)
          transform.from[a + rank[r * (p / ties)]] = a + rank[((r + m) % ties) * (p / ties)];
    }
  }

  unsigned side(std::size_t h) const { return parity[h % p] ^ ((h / p) & (scale - 1)); }

  struct Seed {
    int offset;
    unsigned cells;
  };

  // Count actual cells, omitting ghosts and the shared axis. At a
  // partial last layer some phases have one fewer row than the rest.
  static constexpr int seed_rows = 4;
  std::optional<Seed> seed(std::size_t remaining) const {
    if(remaining >= static_cast<unsigned>((seed_rows + 1) * p))
      return {};
    std::optional<Seed> best;
    const int step = 1 + paired;
    for(int j = 0; j < p; j += step) {
      if(remaining > static_cast<unsigned>(j + seed_rows * p))
        continue;
      unsigned cells = 0;
      for(auto i = static_cast<unsigned>(j); i < remaining; i += p) {
        const auto s = side(i);
        cells += step * live_bits[s] - (paired && odd && !s);
      }
      if(cells <= 20 && (!best || cells < best->cells))
        best = Seed{j, cells};
    }
    return best;
  }

  bool prefer_rows(std::size_t height) const {
    const auto period = static_cast<unsigned>(p);
    const auto windows = static_cast<unsigned>(4 * stride);
    if(height && height <= windows)
      return true;
    const bool small_phase = height && seed(height - windows).has_value();
    // For short diagonal strips a slice join can use the blank end
    // immediately. For long ones the extra history costs more in slices.
    if(scale == 2) {
      // An odd glide shares the axis on one parity and has one
      // fewer active cell on the other.
      const unsigned narrow = 4 + (paired && odd);
      return small_phase || bits <= narrow || (bits <= 6 && (!height || height > 13 * period));
    }
    // Avoid large split tables and wide, shallow orthogonal searches.
    return bits <= 7 || (bits <= 9 && (small_phase || !height || height >= 8 * period));
  }

  // Glide codes carry one extra bit below the live strip. It is the
  // neighbor supplied by the companion row. Reflection through a cell
  // also identifies the two axis bits at parity zero.
  unsigned signature(unsigned x, unsigned s) const {
    const bool axis = odd && !s;
    return (x & 1U) | (((x >> (1 + axis)) & 1U) << 1) | (axis ? (x & 2U) << 1 : 0);
  }
  static unsigned partner(unsigned key) {
    return ((key & 1U) << 1) | ((key & 2U) >> 1) | (key & 4U);
  }

  // Require a lexicographically maximal representative only through
  // the first stride. Each complete group at equal W maps to itself.
  bool canonical(const Row* start, unsigned length) const {
    if(symmetries.empty() || length % ties)
      return true;
    for(const auto& symmetry : symmetries) {
      for(unsigned i = 0; i < length; ++i) {
        const auto x = start[symmetry.from[i]];
        const auto y = symmetry.reverse ? mirror[x] : x;
        if(start[i] != y) {
          if(start[i] < y)
            return false;
          break;
        }
      }
    }
    return true;
  }

  // A tile step can advance physical time. Resolve each subtile at
  // its actual depth before converting from the internal row order.
  std::size_t source(const Geometry& g, std::size_t j) const {
    const auto c = g.cell(0, j);
    const auto t = g.to_physical(c).t;
    return c.w + rank[(t % p + p) % p];
  }

  void render(const Geometry& g, const std::vector<Row>& path, Board& result) const {
    for(std::size_t j = 0; j < result.size(); ++j) {
      const auto h = source(g, j);
      const auto x = path[h];
      const auto s = side(h), pad = (first + s) / scale;
      for(unsigned i = 0; i < live_bits[s]; ++i)
        result[j][i + pad] = (x >> (i + paired)) & 1U;
      // For an ordinary odd diagonal reflection, parity one starts
      // just beyond the axis. Its duplicate is its own first bit.
      if(pad == 1)
        result[j][0] = x & 1U;
    }
  }
};

} // namespace rlife::llsss::rows
