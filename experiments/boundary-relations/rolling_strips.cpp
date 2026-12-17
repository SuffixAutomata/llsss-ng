// Exact whole-row BFS with necessary filters learned from adjacent strips.
// The dictionary key is always 2p rows. Keep one concrete arrival per key,
// including the extra K-1 rows needed for the stronger local tests.
#include "boundary_relation.hpp"
#include "geometry_render.hpp"
#include "pair_walks.hpp"

#include <charconv>
#include <optional>
#include <string_view>

namespace {
using namespace rlife::llsss;
using Clock = std::chrono::steady_clock;
using Strips = experiment::StripTables;
using Word = Strips::Word;
using Id = Strips::Id;
using Byte = Strips::Byte;
using Cells = std::array<std::uint16_t, 16>;
constexpr Id nil = ~Id{0};
struct Cap {};

// Besides the learned strip tables, fix the *whole* rolling rectangle
// and project one, two or three future rows. The caller wants only row
// zero. Quantify the other rows during enumeration by propagating sets
// of boundary pairs, with no repetition of the same output row.
template <unsigned K> struct Future {
  using R = BoundaryRelation<K>;
  using State = typename R::State;
  using Edges = typename R::Edges;
  GeometryAcceptance ca;
  R factors;
  unsigned lookback;
  std::array<State, 16> expand{};
  std::vector<State> left_end;

  Future(const Geometry& g, const RuleTable& rule, EdgeMode left, typename R::Rows rows)
      : lookback(g.short_window()) {
    if(rows.back() > lookback)
      throw std::invalid_argument("future offsets must be at most 2p");
    ca.build(g, rule, left, EdgeMode::Background);
    factors.build(ca, 0, rows, left, EdgeMode::Background);
    for(unsigned i = 0; i < R::state_count; ++i)
      for(unsigned mask = 0; mask < 16; ++mask)
        if(mask & (1U << R::pair(i, 0)))
          expand[mask] |= State{1} << i;
    if(lookback <= 10) {
      left_end.resize(1U << (2 * lookback));
      for(Id key = 0; key < left_end.size(); ++key)
        left_end[key] = edge(key, left);
    }
  }

  // Compile the allowed consecutive walks in T for all 2p-row
  // histories. Each length-three walk is one bit of the 64-bit
  // relation on the new pair. The mask includes all three tests,
  // rather than just the arc taken by the first assignment.
  std::vector<std::vector<State>> paths;

  void compile_paths(const Strips& s) {
    static_assert(K == 3);
    if(s.block != 1 || s.period > 5)
      throw std::invalid_argument("three-step walks require block 1, p <= 5");
    paths.reserve(s.pairs - 1);
    for(unsigned i = 0; i < s.pairs - 1; ++i)
      paths.push_back(experiment::PairWalks(s, i).allow);
  }

  State edge(Id key, EdgeMode left) const {
    std::array<Byte, 16> pairs;
    for(unsigned j = lookback; j; --j, key >>= 2)
      pairs[j - 1] = key & 3;
    return factors.end_mask(left, Side::Left, pairs.data() + lookback);
  }

  State initial(Id key, EdgeMode left) const {
    return left_end.empty() ? edge(key, left) : left_end[key & (left_end.size() - 1)];
  }

  Edges mask(Id a, Id b, Id c) const {
#if defined(__BMI2__)
    if(auto key = ca.packed_history_mask()) {
      constexpr Word low = 0x1249249249249249ULL;
      const auto triple = _pdep_u64(a, low) | _pdep_u64(b, low << 1) | _pdep_u64(c, low << 2);
      const auto active = ca.packed_history_table()[_pext_u64(triple, key)];
      // All history offsets fit in one packed word for these geometries.
      return factors.mask(active, nullptr, triple);
    }
#endif
    std::array<Byte, 16> triples;
    for(unsigned j = 0; j < lookback; ++j)
      triples[lookback - j - 1] = ((a >> j) & 1U) | (((b >> j) & 1U) << 1) | (((c >> j) & 1U) << 2);
    return factors.mask(ca.interior_mask(triples.data(), lookback), triples.data() + lookback);
  }
};

class Reach {
  struct Node {
    Cells cells;
    Id parent;
  };
  const Strips& strips;
  const unsigned width, recent, old, cap;
  std::vector<Node> nodes;
  std::vector<Id> table;
  Word attempts = 0;

  // Rightmost two columns are forced zero. Compare every remaining
  // key bit after hashing. Keep old arrivals for reconstruction.
  Id slot(const Cells& cells) const {
    Word hash = 0;
    for(unsigned i = 0; i < width - 2; ++i)
      hash = (hash + (cells[i] & recent)) * 0x9e3779b97f4a7c15ULL;
    hash = (hash ^ (hash >> 29)) * 0xd6e8feb86659fd93ULL;
    Id step = 1;
    const Id mask = table.size() - 1;
    for(Id i = (hash ^ (hash >> 32)) & mask;; i = (i + step++) & mask) {
      if(table[i] == nil)
        return i;
      bool equal = true;
      const auto& other = nodes[table[i]].cells;
      for(unsigned j = 0; j < width - 2; ++j)
        equal &= ((cells[j] ^ other[j]) & recent) == 0;
      if(equal)
        return i;
    }
  }

  Id insert(Id parent, const Cells& cells) {
    if(nodes.size() * 4 >= table.size() * 3) {
      table.assign(table.size() * 2, nil);
      for(Id j = 0; j < nodes.size(); ++j)
        table[slot(nodes[j].cells)] = j;
    }
    auto& v = table[slot(cells)];
    if(v != nil)
      return nil;
    if(stored() >= cap)
      throw Cap{};
    v = nodes.size();
    nodes.push_back({cells, parent});
    return v;
  }

  static Id spread(Id col) {
#if defined(__BMI2__)
    return _pdep_u32(col, 0x55555555U);
#else
    col = (col | (col << 8)) & 0x00ff00ffU;
    col = (col | (col << 4)) & 0x0f0f0f0fU;
    col = (col | (col << 2)) & 0x33333333U;
    return (col | (col << 1)) & 0x55555555U;
#endif
  }

  // Fix the old board. From right to left compute the legal one-row
  // triples linked to the right boundary. Then enumerate complete rows
  // left to right. The last K equations at each center are checked on
  // the actual overlapping column words, even when the tables are weak.
  bool extend(Id parent) {
    const auto src = nodes[parent].cells;
    unsigned reached = 1; // only 00 at the right
    std::array<std::array<Byte, 4>, 16> follow{};
    for(unsigned p = width - 2; p > 0; --p) {
      const auto key = (spread(src[p - 1]) << 1) | spread(src[p]);
      const auto possible = strips.arcs[p - 1][key];
      if(!possible)
        return false;
      const auto eligible = strips.consecutive(p - 1, src[p - 1], src[p], src[p + 1]);
      unsigned next = 0;
      for(unsigned m = reached; m; m &= m - 1) {
        const auto bc = std::countr_zero(m);
        const auto b = (src[p] << 1) | (bc >> 1);
        const auto c = (src[p + 1] << 1) | (bc & 1);
        for(unsigned a = 0; a < 2; ++a) {
          const auto ab = (a << 1) | (bc >> 1);
          if((possible & (1U << ab)) && (eligible & (1U << ((a << 2) | bc))) &&
             strips.permitted((src[p - 1] << 1) | a, b, c)) {
            next |= 1U << ab;
            follow[p - 1][ab] |= 1U << bc;
          }
        }
      }
      if(!next)
        return false;
      reached = next;
    }
    Cells dst{};
    auto emit = [&](auto& self, unsigned p, unsigned candidates, unsigned live) -> bool {
      if(p == width - 2)
        return accept(parent, dst, live);
      for(; candidates; candidates &= candidates - 1) {
        const auto pair = std::countr_zero(candidates);
        dst[p] = ((src[p] << 1) | (pair >> 1)) & old;
        if(self(self, p + 1, follow[p][pair], live | dst[p]))
          return true;
      }
      return false;
    };
    return emit(emit, 0, reached, 0);
  }

  // Each plan keeps its own existential witnesses for the future.
  // Synchronize on the actual next-row prefix only. For a specified
  // prefix there is just one vector of reachable sets. This intersects
  // the complete projected next-row languages without listing either.
  template <unsigned K, unsigned N>
  bool project(Id parent, const Future<K>* future) {
    using R = BoundaryRelation<K>;
    using State = typename R::State;
    using Domain = std::array<State, N>;
    constexpr auto radix = R::radix;
    constexpr auto half = radix / 2;
    const auto src = nodes[parent].cells;
    std::array<std::array<typename R::Edges, N>, 16> edges;
    std::array<Domain, 16> right;
    right[width - 2].fill(1);
    for(unsigned p = width - 2; p > 0; --p) {
      const auto key = (spread(src[p - 1]) << 1) | spread(src[p]);
      const auto allowed = strips.arcs[p - 1][key];
      if(!allowed)
        return false;
      for(unsigned n = 0; n < N; ++n) {
        const auto& plan = future[n];
        auto& edges_here = edges[p - 1][n];
        edges_here = plan.mask(src[p - 1], src[p], src[p + 1]);
        if(!strips.triples.empty())
          edges_here &= R::lift_triples(0, strips.consecutive(p - 1, src[p - 1], src[p], src[p + 1]));
        auto& mask = right[p - 1][n];
        const State support = plan.paths.empty() ? plan.expand[allowed] : plan.paths[p - 1][key];
        mask = edges_here.backward(right[p][n]) & support;
        if(p == 1)
          mask &= plan.initial(key, strips.left);
        if(!mask)
          return false;
      }
    }

    Cells dst{};
    auto emit = [&](auto& self, unsigned i, Domain pairs, unsigned live) -> bool {
      if(i == width - 2)
        return accept(parent, dst, live);
      for(unsigned x = 0; x < 2; ++x) {
        Domain next{};
        bool valid = true;
        for(unsigned n = 0; n < N; ++n) {
          // Each first bit of A owns half the symbols. Union all
          // choices leading to the same partial next row.
          for(unsigned a = x * half; a < (x + 1) * half; ++a)
            next[n] |= edges[i][n].bits[a] & R::spread(pairs[n], a);
          next[n] &= right[i + 1][n];
          if(!next[n]) {
            valid = false;
            break;
          }
        }
        if(valid) {
          dst[i] = ((src[i] << 1) | x) & old;
          if(self(self, i + 1, next, live | dst[i]))
            return true;
        }
      }
      return false;
    };
    return emit(emit, 0, right[0], 0);
  }

  Id first = 0, hit = 0;
  unsigned depth = 0;
  bool closing = false;
  Reach* other = nullptr;
  std::vector<std::uint16_t> flip;

  // An intersection suffices regardless of how many layers were
  // expanded at either end. The other search visits rows in reverse
  // order, so compare just the low 2p bits in opposite orders.
  bool accept(Id parent, const Cells& dst, unsigned live) {
    ++attempts;
    if(!(live & recent)) {
      if(!parent)
        return false; // do not count an empty first step
      hit = parent;
      closing = true;
      return true;
    }
    const auto v = insert(parent, dst);
    if(v == nil || !other || other->nodes.size() == 1)
      return false;
    Cells key{};
    for(unsigned j = 0; j < width - 2; ++j)
      key[j] = flip[dst[j] & recent];
    const auto w = other->table[other->slot(key)];
    if(w == nil)
      return false;
    hit = v;
    other->hit = w;
    return true;
  }

  // Recover rows in the direction in which this side grew, including
  // the initial 2p zero rows and an optional last step into blank.
  Board path() const {
    Board rows;
    if(closing)
      rows.emplace_back(width);
    for(Id v = hit; v; v = nodes[v].parent) {
      auto& row = rows.emplace_back(width);
      for(unsigned i = 0; i < width; ++i)
        row[i] = nodes[v].cells[i] & 1;
    }
    rows.resize(rows.size() + 2 * strips.period, std::vector<Byte>(width));
    std::reverse(rows.begin(), rows.end());
    return rows;
  }

  unsigned output(const Geometry& g) const {
    auto board = path();
    if(other) {
      auto trail = other->path();
      std::reverse(trail.begin(), trail.end());
      const auto overlap = 2 * strips.period;
      if(!std::equal(trail.begin(), trail.begin() + overlap, board.end() - overlap))
        throw std::logic_error("unequal rolling windows");
      board.insert(board.end(), trail.begin() + overlap, trail.end());
    }
    auto image = render_phase_montage(g, board, strips.left, EdgeMode::Background);
    std::cout << "completion " << board.size() << '\n';
    for(auto& row : image) {
      for(auto c : row)
        std::cout << (c ? '#' : '.');
      std::cout << '\n';
    }
    return board.size();
  }

  void connect(Reach& rear) {
    other = &rear;
    rear.other = this;
    flip.resize(recent + 1);
    for(Id i = 1; i <= recent; ++i)
      flip[i] = (flip[i >> 1] >> 1) | ((i & 1) << (2 * strips.period - 1));
    rear.flip = flip;
  }

  Id stored() const { return nodes.size() + (other ? other->nodes.size() - 1 : 0); }

  template <unsigned K, unsigned N> bool step(const Future<K>* future) {
    const Id end = nodes.size();
    ++depth;
    for(; first < end; ++first)
      if(future ? project<K, N>(first, future) : extend(first))
        return true;
    return false;
  }

public:
  Reach(const Strips& s, Id cap)
      : strips(s), width(s.pairs + 1), recent((1U << (2 * s.period)) - 1),
        old((1U << (s.length - 1)) - 1), cap(cap), table(1024, nil) {
    if(width > Cells{}.size() || cap > 100000000 || !cap)
      throw std::invalid_argument("need width <= 16 and 1..100M nodes");
    insert(nil, {});
  }

  template <unsigned K, unsigned N>
  void run(const Geometry& g, const Future<K>* forward, Reach* rear, const Future<K>* backward) {
    if(rear)
      connect(*rear);
    Id prior = 1;
    auto h = 2 * strips.period;
    const auto begin = Clock::now();
    auto stats = [&](std::string_view reason) {
      if(other)
        std::cerr << "layers," << depth << ',' << other->depth << ',' << nodes.size() << ',' << other->nodes.size() << '\n';
      const auto count = attempts + (other ? other->attempts : 0);
      std::cerr << "search," << reason << ',' << h << ',' << prior << ',' << stored() << ',' << count
                << ',' << std::chrono::duration<double>(Clock::now() - begin).count() << '\n';
    };
    try {
      for(;;) {
        const auto left = nodes.size() - first;
        const auto right = rear ? rear->nodes.size() - rear->first : 0;
        if(!left || (rear && !right))
          break;
        prior = stored();
        ++h;
        const bool back = rear && (right < left || (right == left && rear->depth < depth));
        if(back ? rear->step<K, N>(backward) : step<K, N>(forward)) {
          h = output(g);
          stats("completion");
          return;
        }
      }
    } catch(Cap&) {
      stats("capped");
      throw;
    }
    stats("exhausted");
    std::cout << "exhausted " << h << '\n';
  }
};

template <unsigned K, unsigned N = 1>
void search(const Geometry& g, const RuleTable& rule, const Strips& strips, const Strips* reverse,
            typename BoundaryRelation<K>::Rows offsets, bool lookahead, Id cap, Clock::time_point start,
            bool paths = false, typename BoundaryRelation<K>::Rows extra = {}) {
  auto plans = [&](const Geometry& geom, const Strips& s) {
    std::vector<Future<K>> out;
    if(!lookahead)
      return out;
    out.reserve(N);
    out.emplace_back(geom, rule, s.left, offsets);
    if constexpr(K == 3) {
      if(paths)
        out.front().compile_paths(s);
      if constexpr(N == 2)
        out.emplace_back(geom, rule, s.left, extra);
    }
    return out;
  };

  Reach front(strips, cap);
  std::optional<Reach> rear;
  const auto forward = plans(g, strips);
  std::vector<Future<K>> backward;
  if(reverse) {
    rear.emplace(*reverse, cap);
    auto flipped = g;
    flipped.displacement *= -1;
    flipped.w_time *= -1;
    backward = plans(flipped, *reverse);
  }
  std::cerr << "setup," << std::chrono::duration<double>(Clock::now() - start).count() << '\n';
  front.run<K, N>(g, forward.empty() ? nullptr : forward.data(), rear ? &*rear : nullptr,
                  backward.empty() ? nullptr : backward.data());
}

unsigned number(std::string_view arg) {
  unsigned result = 0;
  const auto end = arg.data() + arg.size();
  const auto parsed = std::from_chars(arg.data(), end, result);
  if(parsed.ec != std::errc{} || parsed.ptr != end)
    throw std::invalid_argument("expected an unsigned integer");
  return result;
}

} // namespace

int main(int argc, char** argv) try {
  constexpr auto usage = "rolling_strips RULE GEOMETRY WIDTH LEFT BLOCK [PASSES] [NODE_CAP] "
                         "[OFFSET [OFFSET]] [--triples N] [--paths] [--also I J] [--both]";
  unsigned triples = 0;
  bool both = false, paths = false;
  std::optional<BoundaryRelation<3>::Rows> extra;
  int end = 6;
  while(end < argc && !std::string_view(argv[end]).starts_with("--"))
    ++end;
  if(argc < 6 || end > 10)
    throw std::invalid_argument(usage);
  for(int i = end; i < argc; ++i) {
    std::string_view arg = argv[i];
    if(arg == "--both")
      both = true;
    else if(arg == "--triples" && i + 1 < argc)
      triples = number(argv[++i]);
    else if(arg == "--paths")
      paths = true;
    else if(arg == "--also" && i + 2 < argc) {
      extra = {0, number(argv[i + 1]), number(argv[i + 2])};
      i += 2;
    } else {
      throw std::invalid_argument(usage);
    }
  }
  if(paths && (end != 10 || number(argv[8]) != 1 || number(argv[9]) != 2))
    throw std::invalid_argument("--paths requires future offsets 1 2");
  if(extra && end != 10)
    throw std::invalid_argument("--also needs three rows in the first plan");
  const auto g = Geometry::parse(argv[2]);
  const auto width = number(argv[3]);
  const auto passes = end > 6 ? number(argv[6]) : 500;
  const auto cap = end > 7 ? number(argv[7]) : 4000000;
  if(width > 16)
    throw std::invalid_argument("width exceeds the 16-column limit");
  const auto start = Clock::now();
  const auto rule = RuleTable::parse(argv[1]);
  Strips strips(rule, g, width, parse_edge(argv[4]), number(argv[5]));
  strips.refine(passes, true);
  strips.tighten(rule, triples, false, true);
  std::optional<Strips> rear;
  if(both) {
    rear.emplace(rule, g, width, strips.left, strips.block, true);
    rear->refine(passes, false);
    rear->tighten(rule, triples, true, false);
  }
  const auto* reverse = rear ? &*rear : nullptr;
  if(end == 10) {
    BoundaryRelation<3>::Rows offsets{0, number(argv[8]), number(argv[9])};
    if(extra)
      search<3, 2>(g, rule, strips, reverse, offsets, true, cap, start, paths, *extra);
    else
      search<3>(g, rule, strips, reverse, offsets, true, cap, start, paths);
  } else if(end == 9 && number(argv[8])) {
    search<2>(g, rule, strips, reverse, {0, number(argv[8])}, true, cap, start);
  } else {
    search<1>(g, rule, strips, reverse, {0}, end == 9, cap, start);
  }
  return 0;
} catch(const Cap&) {
  return 3;
} catch(const std::exception& err) {
  std::cerr << err.what() << '\n';
  return 2;
}
