#include "rlife/lattice_cycle.hpp"

#include <iostream>
#include <random>
#include <set>

using namespace rlife::llsss;
using namespace rlife::llsss::rows;

static void require(bool condition, const char* what) {
  if(!condition)
    throw std::logic_error(what);
}

// Resolve offsets through the quotient geometry, independently of the
// phase permutation used by the search.
static void order_test() {
  for(bool diagonal : {false, true})
    for(int p = 2; p <= LatticeOrder::max_period; ++p)
      for(int k = 1; k < p; ++k) {
        const auto g = Geometry::parse(std::to_string(k) + "c" + std::to_string(p) + (diagonal ? "d-f2b" : "-f2b"));
        for(auto edge : {EdgeMode::Background, EdgeMode::Odd, EdgeMode::GlideOdd, EdgeMode::GlideEven}) {
          if(!g.edge_compatible(edge) || (!diagonal && !glide(edge)))
            continue;
          LatticeOrder order(g, edge, 8);
          auto index = [&](Geometry::Coordinate c) {
            auto t = g.to_physical(c).t;
            return c.w + order.rank[(t % p + p) % p];
          };
          // Advance by p tiles, including the wrap of every possible
          // physical phase of the first subtile.
          for(int a = 0; a <= p; ++a) {
            unsigned seen = 0;
            for(int i = 0; i < order.tile; ++i) {
              const int row = a * order.tile + i;
              auto c = g.cell(0, row);
              const auto h = order.source(g, row);
              require(h / order.tile == static_cast<unsigned>(a), "row outside tile");
              seen |= 1U << (h % order.tile);
              const int slot = h % p;
              const auto delta = order.jump[slot];
              require(delta > 0 && delta < order.stride, "noncausal jump");
              require(static_cast<std::size_t>(index(g.shift(c, 0, 0, 1))) == h + delta, "time step");
              require(order.next[slot] == (slot + delta) % p && order.previous[order.next[slot]] == slot, "phase cycle");
              require(static_cast<std::size_t>(index(g.shift(c, 0, 1, 0))) == h + p, "spatial step");
              if(diagonal) {
                auto cell = g.to_physical(c);
                require((order.first + order.side(h)) % 2 == cell.x - cell.y, "transverse parity");
              }
              if(order.paired) {
                auto other = g.reflect(c, edge, Side::Left);
                require(static_cast<std::size_t>(index(other)) == (h ^ 1), "phase mate");
                require(order.side(h ^ 1) == (order.side(h) ^ (diagonal && (k & 1))), "glide parity");
              }
            }
            require(seen == (1U << order.tile) - 1, "subtile permutation");
          }
        }
      }
}

// Evaluate each Moore neighborhood in physical dx,dy coordinates. Check
// the adjacent exterior as well as the cells inside the strip.
static Row diagonal_reference(const RuleTable& rule, const LatticeOrder& order, int s, const std::array<Row, 5>& x) {
  const int n = order.live_bits[s];
  Row answer = 0;
  for(int i = -(order.edge == EdgeMode::Background); i <= n; ++i) {
    unsigned mask = 0;
    for(int dy = -1; dy <= 1; ++dy)
      for(int dx = -1; dx <= 1; ++dx) {
        const int q = dx + dy + 2;
        const int side = s ^ (q & 1);
        const int u = s + 2 * i + dx - dy;
        int col = (u - side) / 2;
        if(col < 0 && order.edge == EdgeMode::Odd)
          col = (-u - side) / 2;
        const int bit = col + order.paired;
        if(bit >= 0 && col < static_cast<int>(order.live_bits[side]) && ((x[q] >> bit) & 1))
          mask |= 1U << (3 * (dy + 1) + dx + 1);
      }
    if(!rule.accepts(mask)) {
      if(i == n || i < 0)
        return invalid;
      answer |= 1U << (i + order.paired);
    }
  }
  return answer;
}

static void diagonal_test(const RuleTable& rule, std::mt19937& rng) {
  for(auto edge : {EdgeMode::Background, EdgeMode::Odd, EdgeMode::GlideOdd, EdgeMode::GlideEven}) {
    const auto g = Geometry::parse(edge == EdgeMode::GlideOdd ? "2c8d-f2b" : "c4d-f2b");
    const auto padding = 2 + LatticeOrder::left(true, edge) / 2;
    for(unsigned width = 1; width + glide(edge) <= 12; ++width) {
      LatticeOrder order(g, edge, width + padding);
      DiagonalRow table(order, rule);
      for(int s : {0, 1})
        for(int i = 0; i < 1200; ++i) {
          std::array<Row, 5> x;
          for(int j = 0; j < 5; ++j)
            x[j] = rng() & ((1U << (order.live_bits[s ^ (j & 1)] + order.paired)) - 1);
          const auto f = table(s, x[0], x[1], x[2], x[3]);
          require(f(x[4]) == diagonal_reference(rule, order, s, x), "diagonal transfer");
        }
    }
  }
}

template <unsigned Words>
static void orthogonal_test(const RuleTable& rule, std::mt19937& rng, unsigned width) {
  const unsigned size = 1U << width;
  Table<Words> table(rule, EdgeMode::GlideOdd, width);
  for(unsigned i = 0; i < 100; ++i) {
    const unsigned a = rng() % size, b = rng() % size, y = (rng() % size) & ~1U;
    Mask<Words> inverse{}, image{};
    for(unsigned x = 0; x < size; ++x) {
      Row answer = 0;
      for(unsigned j = 1; j <= width; ++j) {
        auto read = [j](unsigned row) { return (row >> (j - 1)) & 7U; };
        if(!rule.accepts(read(a) | (read(b) << 3) | (read(x) << 6)))
          answer = j == width ? invalid : answer | (1U << j);
      }
      require(table.evolve(a, b, x) == answer, "orthogonal transfer");
      if(answer != invalid)
        image.set(answer);
      if(answer == y)
        inverse.set(x);
    }
    require(inverse == table.inverse(a, b, y), "orthogonal inverse");
    require(image == table.out(a, b), "orthogonal projection");
  }
}

template <unsigned Words> static void box_test(std::mt19937& rng) {
  for(unsigned i = 0; i < 200; ++i) {
    const unsigned free = rng() % (64 * Words);
    const unsigned fixed = (rng() % (64 * Words)) & ~free;
    const auto values = box<Words>(fixed, free);
    for(unsigned x = 0; x < 64 * Words; ++x)
      require(values.contains(x) == ((x & ~free) == fixed), "row box");
  }
}

using Cells = std::set<std::pair<int, int>>;

static Cells advance_phase(const RuleTable& rule, const Cells& live) {
  Cells next;
  for(auto [x, y] : live)
    for(int a = x - 1; a <= x + 1; ++a)
      for(int b = y - 1; b <= y + 1; ++b) {
        unsigned mask = 0;
        for(int j = 0; j < 9; ++j)
          mask |= live.contains({a - 1 + j % 3, b - 1 + j / 3}) << j;
        if(!rule.accepts(mask))
          next.emplace(a, b);
      }
  return next;
}

// Follow one known physical witness at every cut, even on instances
// small enough to be decided entirely by the initial phase enumeration.
template <unsigned Words, bool Diagonal>
static void follow(const char* speed, EdgeMode edge, int width, int goal, const char* name, const Cells& initial) {
  const auto g = Geometry::parse(speed);
  LatticeOrder order(g, edge, width);
  const auto rule = RuleTable::parse(name);
  using Cycle = LatticeCycle<Words, Diagonal>;
  Cycle cycle(order, rule, edge, order.bits, true);
  const int start = g.short_window(), end = goal * order.tile - start;
  std::vector<Row> path(end);
  std::vector<Cells> phases;
  auto cells = initial;
  for(int t = 0; t < order.p; ++t) {
    phases.push_back(cells);
    for(auto [x, y] : cells) {
      const int q = Diagonal ? x + y : y;
      const int u = Diagonal ? x - y : x;
      const int h = order.p * q + order.scale * g.displacement * t + order.rank[t];
      require(h >= start && h < end, "test ship outside W");
      const int left = order.first + order.side(h);
      require((u - left) % order.scale == 0, "test ship parity");
      const int bit = (u - left) / order.scale + order.paired;
      if(bit >= 0) {
        require(bit < static_cast<int>(order.bits), "test ship outside width");
        path[h] |= 1U << bit;
      }
    }
    cells = advance_phase(rule, cells);
  }
  Cells expected;
  for(auto [x, y] : initial)
    expected.emplace(x - (Diagonal ? g.displacement : 0), y - g.displacement);
  require(cells == expected, "test ship displacement");
  Board board(end, std::vector<std::uint8_t>(width));
  order.render(g, path, board);
  for(int j = 0; j < end; ++j) {
    for(int i = 0; i < width; ++i) {
      auto [x, y, t] = g.to_physical(g.cell(i, j));
      auto phase = (t % order.p + order.p) % order.p;
      auto shift = (t - phase) / order.p * g.displacement;
      require(board[j][i] == phases[phase].contains({x + (Diagonal ? shift : 0), y + shift}), "rendered cell");
    }
  }

  typename Cycle::Payload data{};
  require(cycle.begin(path.data() + start, data, end - start), "empty initial domain");
  typename Cycle::State state{}, child{};
  cycle.load(state, data);
  for(int h = start; h < end; ++h) {
    const int slot = h % order.p;
    const int free = end - h;
    require(state.ring[slot].contains(path[h]), "lost a witness in propagation");
    if(free < 2 * order.p) {
      std::array<Row, 2 * LatticeOrder::max_period> tail;
      require(cycle.finish(path.data() + h, h, free, state, tail.data()) != Answer::No, "lost a witness near blank end");
    }
    cycle.prioritize(state, slot, h, free, 0);
    require(cycle.extend(path.data() + h, slot, free, state, child, path[h]), "rejected a valid extension");
    if(free > 1)
      state = child;
  }
}

static void follow_ships() {
  constexpr auto life = "B3/S23";
  const Cells pair{{1, 3}, {1, 4}, {1, 5}, {2, 3}, {3, 4}, {4, 0}, {4, 1}, {5, 0}, {5, 2}, {6, 0}};
  follow<1, true>("c4d-f2b", EdgeMode::Odd, 6, 24, life, pair);
  follow<1, true>("2c8d-f2b", EdgeMode::GlideOdd, 6, 24, life, pair);
  // A genuine 2c/6 diagonal glide with live cells on the shared axis.
  follow<1, true>("2c6d-f2b", EdgeMode::GlideOdd, 4, 19, "B2ce3ai/S1ce2an3a4a",
                  {{2, 3}, {3, 2}, {4, 1}, {4, 4}});
  const Cells glider{{5, -1}, {5, 0}, {5, 1}, {6, -1}, {7, 0}};
  follow<1, true>("c4d-f2b", EdgeMode::Background, 6, 24, life, glider);
  follow<2, true>("c4d-f2b", EdgeMode::Background, 11, 24, life, glider);
  // Exercise both transfer implementations at the 12-bit limit.
  follow<64, true>("c4d-f2b", EdgeMode::GlideEven, 14, 24, life, {{3, 1}, {3, 2}, {3, 3}, {4, 1}, {5, 2}});
  follow<2, false>("2c6-f2b", EdgeMode::GlideOdd, 8, 23, "B357/S0234",
                   {{-2, 4}, {-1, 3}, {0, 2}, {0, 5}, {1, 3}, {1, 5}, {2, 4}});
  follow<64, false>("2c6-f2b", EdgeMode::GlideEven, 14, 21, "B35/S1268",
                   {{-1, 3}, {-1, 4}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {1, 4}, {2, 3}, {2, 4}});
}

int main() {
  std::mt19937 rng(18244);
  order_test();
  follow_ships();
  box_test<1>(rng);
  box_test<4>(rng);
  box_test<64>(rng);
  for(auto rule : {"B3/S23", "B14/S0127", "B2e3ai4r5i/S2ace3ejnq4ij"}) {
    const auto table = RuleTable::parse(rule);
    diagonal_test(table, rng);
    orthogonal_test<1>(table, rng, 4);
    orthogonal_test<2>(table, rng, 7);
    orthogonal_test<16>(table, rng, 10);
  }
  std::cout << "lattice regression passed\n";
}
