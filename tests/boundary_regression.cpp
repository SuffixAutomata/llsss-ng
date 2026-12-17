#include "rlife/boundary_lookahead.hpp"
#include "rlife/rolling_boundary.hpp"
#include "rlife/phase_tail.hpp"
#include "rlife/return_strip.hpp"

#include <iostream>
#include <random>
#include <set>
#include <stdexcept>
#include <string>

using namespace rlife::llsss;

namespace {

std::mt19937_64 random_word(4231);
std::size_t comparisons = 0;

void check(bool match, const char* name) {
  if(!match)
    throw std::runtime_error(std::string("boundary regression mismatch in ") + name);
  ++comparisons;
}

// Compare the compiled relation to *chronological* one-step geometry
// lookups. A gapped test may accept a superset when skipped inputs vary.
template <unsigned K>
void geometry_test(const std::string& geometry, const std::string& rule, EdgeMode left, EdgeMode right,
                   const typename BoundaryRelation<K>::Rows& rows) {
  using Relation = BoundaryRelation<K>;
  using State = typename Relation::State;
  const auto g = Geometry::parse(geometry);
  g.validate_edges(left, right);
  auto r = RuleTable::parse(rule);
  GeometryAcceptance ca;
  ca.build(g, r, left, right);
  const bool exact = rows.back() == K - 1;
  for(int phase = 0; phase < g.subtile_count; ++phase) {
    Relation relation;
    relation.build(ca, phase, rows, left, right);
    const auto h = g.short_window() + phase;
    std::vector<std::uint8_t> history(h + rows.back() + 1);
    for(unsigned rep = 0; rep < 250; ++rep) {
      for(auto& x : history)
        x = random_word() & 7;
      const auto active = rows[0] == 0 ? ca.interior_mask(history.data(), h) : 255U;
      auto edges = relation.mask(active, history.data() + h);
      std::uint64_t packed = 0;
      for(std::size_t n = 0; n < h; ++n)
        packed = (packed << 3) | history[n];
      check(relation.mask(active, history.data() + h, packed).bits == edges.bits, "packed interior");
      const State input = random_word();
      State expected = 0;
      for(unsigned i = 0; i < Relation::edge_count; ++i) {
        bool ok = true;
        for(unsigned j = 0; j < K; ++j) {
          const auto t = Relation::triple(i, j);
          history[h + rows[j]] = geometry_pair_triple_order[t];
          if(!(ca.interior_mask(history.data(), h + rows[j]) & (1U << t))) {
            ok = false;
            break;
          }
        }
        check(exact ? ok == edges.get(i) : !ok || edges.get(i), "interior acceptance");
        const auto ab = i / Relation::radix;
        const auto bc = i % Relation::state_count;
        if(edges.get(i) && ((input >> bc) & 1U))
          expected |= State{1} << ab;
        const auto spread = Relation::spread(input, i / Relation::state_count);
        check(((spread >> bc) & 1U) == ((input >> ab) & 1U), "forward broadcast");
      }
      check(edges.backward(input) == expected, "backward transfer");
      for(auto& x : history)
        x &= 3;
      for(auto side : {Side::Left, Side::Right}) {
        const auto mode = side == Side::Left ? left : right;
        const auto end = relation.end_mask(mode, side, history.data() + h);
        for(unsigned i = 0; i < Relation::state_count; ++i) {
          bool ok = true;
          for(unsigned j = 0; j < K; ++j) {
            const auto pair = Relation::pair(i, j);
            history[h + rows[j]] = pair;
            if(!ca.boundary_step(history.data(), h + rows[j], mode, side, pair).accepted) {
              ok = false;
              break;
            }
          }
          const bool included = (end >> i) & 1U;
          check(exact ? ok == included : !ok || included, "boundary acceptance");
        }
      }
    }
  }
}

template <unsigned K> void storage_test(bool bcaf, int workers) {
  using Relation = BoundaryRelation<K>;
  using Reach = BoundaryReach<K>;
  using State = typename Relation::State;
  using Tail = BoundaryTail<K>;
  for(unsigned i = 0; i < Relation::state_count; ++i) {
    unsigned index = 0;
    for(unsigned j = 0; j < K; ++j)
      index = 4 * index + Relation::pair(i, j);
    check(Tail::chronological(1ULL << i) == (1ULL << index), "chronological transpose");
  }

  // Exercise multiple code pages and unaligned tag words, including a
  // partially used last page and both repeated and unrelated states.
  SuccinctSliceTree tree;
  for(unsigned i = 0; i < 8; ++i)
    tree.append_uniform(i == 2 ? 7 : 15);
  if(bcaf)
    tree.initialize_bcaf_clauses(3);
  const auto h = tree.depth();
  const auto n = tree.leaf_count();
  std::vector<Reach> left(n), right(n);
  const auto make_reach = [] {
    State any = random_word();
    if constexpr(K == 1)
      any &= 15;
    if((any & 7) == 0)
      any = 0;
    return Reach{any, static_cast<State>(any & random_word())};
  };
  for(std::size_t k = 0; k < n; ++k) {
    left[k] = make_reach();
    right[k] = (k > 16 && k % 5 == 0) ? right[k % 16] : make_reach();
  }
  BoundaryArchive<K> archive;
  BoundaryPlane<K> packed(n, n);
  for(std::size_t i = 0; i < n; ++i)
    packed.set(i, right[i]);
  archive.encode(std::move(packed), workers);
  for(std::size_t k = 0; k < n; ++k)
    check(archive[k] == right[k], "message archive");
  const auto skip = bcaf ? n / 2 : 0;
  BoundaryPlane<K> scheduled(n, skip);
  for(std::size_t i = 0; i < n; ++i)
    scheduled.set(i, left[i]);
  PackedTags keep(tree.node_count());
  Tail tail;
  tail.collect(scheduled, archive, keep, tree.leaf_begin(), workers);

  std::array<std::vector<std::uint8_t>, K> expected;
  std::size_t survivors = 0;
  for(std::size_t k = 0; k < n; ++k) {
    std::array<std::array<std::uint8_t, 16>, K> masks{};
    for(unsigned index = 0; index < Relation::state_count; ++index) {
      const auto bit = State{1} << index;
      const auto p = (k >= skip ? left[k].normal : left[k].witness) & right[k].normal & bit;
      const auto s = left[k].normal & right[k].witness & bit;
      if(!(p || s))
        continue;
      ++survivors;
      unsigned parent = 0;
      for(unsigned j = 0; j < K; ++j) {
        const auto label = Relation::pair(index, j);
        masks[j][parent] |= (unsigned(bool(p)) | (unsigned(bool(s)) << 4)) << label;
        parent = parent * 4 + label;
      }
    }
    check(keep.get(tree.leaf_begin() + k) == bool(masks[0][0]), "ancestor selection");
    for(unsigned j = 0; j < K; ++j)
      for(auto mask : masks[j])
        if(mask)
          expected[j].push_back(mask);
  }
  check(tree.reify(keep), "old trie reification");
  tail.append_to(tree);
  check(tree.leaf_count() == survivors, "supported state count");
  check(tree.depth() == h + K, "depth");
  for(unsigned j = 0; j < K; ++j) {
    check(tree.level_end(h + j) - tree.level_begin(h + j) == expected[j].size(), "level length");
    auto parent = tree.level_begin(h + j);
    for(auto mask : expected[j]) {
      check(tree.child_mask(parent) == ((mask | (mask >> 4)) & 15U), "compacted child mask");
      if(bcaf)
        check(tree.bcaf_child_clauses(parent) == mask, "projected witness clauses");
      ++parent;
    }
  }
  auto copy = SuccinctSliceTree::from_checkpoint(tree.checkpoint_words(), tree.checkpoint_levels(), tree.node_count(), tree.depth());
  copy.restore_bcaf_clauses(tree.bcaf_first_child_depth(), tree.bcaf_checkpoint_bytes());
  check(copy.leaf_count() == survivors, "checkpoint shape");
}

template <unsigned K> void lookahead_test() {
  using Relation = BoundaryRelation<K>;
  using State = typename Relation::State;
  using Pair = BoundaryRelation<2>;
  const auto g = Geometry::parse("3c7-f2b");
  auto rule = RuleTable::parse("B36/S245");
  GeometryAcceptance ca;
  ca.build(g, rule, EdgeMode::Odd, EdgeMode::Background);
  BoundaryLookahead<K> query;
  query.build(ca, 0, 4, EdgeMode::Background);
  std::array<Pair, K> controls;
  for(unsigned j = 0; j < K; ++j)
    controls[j].build(ca, 0, {j, j + 4}, EdgeMode::Background, EdgeMode::Background);
  std::vector<std::uint8_t> path(g.short_window());
  for(unsigned rep = 0; rep < 1000; ++rep) {
    const State states = random_word();
    const auto extra = random_word();
    BoundaryReach<K> real{states, states};
    auto aux = extra;
    query.filter(real, aux);
    State allowed = 0;
    std::uint64_t outgoing = 0;
    for(unsigned i = 0; i < Relation::state_count; ++i) {
      if(!((states >> i) & 1U))
        continue;
      bool ok = true;
      std::uint64_t combined = 0;
      for(unsigned j = 0; j < K; ++j) {
        std::uint64_t common = 0;
        for(unsigned b = 0; b < 16; ++b)
          if(Pair::pair(b, 0) == Relation::pair(i, j))
            common |= extra & (1ULL << (16 * j + b));
        ok &= common != 0;
        combined |= common;
      }
      if(ok) {
        allowed |= State{1} << i;
        outgoing |= combined;
      }
    }
    check(real.normal == allowed && real.witness == allowed && aux == outgoing, "future vertex projection");

    for(auto& x : path)
      x = random_word() & 7;
    const auto* end = path.data() + path.size();
    const auto active = ca.interior_mask(path.data(), path.size());
    auto edges = Relation::lift_triples(0, active);
    const auto actual = query.restrict_edges(edges, extra, end, active);
    auto indexed = Relation::lift_triples(0, active);
    std::uint64_t packed = 0;
    for(auto triple : path)
      packed = (packed << 3) | triple;
    check(query.restrict_edges(indexed, extra, end, active, packed) == actual && indexed.bits == edges.bits,
          "packed future projection");
    std::array<unsigned, K> triples{};
    std::uint64_t expected = 0;
    for(unsigned j = 0; j < K; ++j) {
      auto arcs = controls[j].mask(j ? 255 : active, end);
      for(unsigned i = 0; i < 64; ++i) {
        if(arcs.get(i) && ((extra >> (16 * j + i % 16)) & 1U)) {
          expected |= 1ULL << (16 * j + i / 4);
          triples[j] |= 1U << Pair::triple(i, 0);
        }
      }
    }
    check(actual == expected, "future backward propagation");
    for(unsigned i = 0; i < Relation::edge_count; ++i) {
      bool ok = (active >> Relation::triple(i, 0)) & 1U;
      for(unsigned j = 0; j < K; ++j)
        ok &= (triples[j] >> Relation::triple(i, j)) & 1U;
      check(ok == edges.get(i), "future edge projection");
    }
  }
}

// Reconstruct the full physical equations from coordinates, independently
// of the projections and the phase compiler. The last input is one step
// below the center (one step down and right on the diagonal lattice).
void phase_test(const std::string& geometry, const std::string& rule, unsigned rows, unsigned extra) {
  const auto g = Geometry::parse(geometry);
  const auto r = RuleTable::parse(rule);
  GeometryAcceptance ca;
  ca.build(g, r, EdgeMode::Background, EdgeMode::Background);
  const auto start = g.short_window();
  const auto h = g.long_window() + extra;
  const auto end = h + rows + start;
  check(g.complete_tile(end), "terminal test ends between tiles");
  PhaseTail plan(ca, g, r, h, rows);

  using Input = std::pair<unsigned, unsigned>;
  std::map<Geometry::Coordinate, Input> locations;
  for(unsigned col = 0; col < 3; ++col)
    for(unsigned j = 0; j < end; ++j)
      locations.emplace(g.cell(col, j), Input{j, col});
  std::vector<std::array<Input, 10>> equations(end);
  for(auto j = start; j < end; ++j) {
    const auto center = g.shift(g.cell(1, j), g.diagonal() ? -1 : 0, -1, 0);
    unsigned bit = 0;
    for(int dy = -1; dy <= 1; ++dy)
      for(int dx = -1; dx <= 1; ++dx)
        equations[j][bit++] = locations.at(g.shift(center, dx, dy, 0));
    equations[j][9] = locations.at(g.shift(center, 0, 0, 1));
  }
  std::vector<std::uint8_t> history(end);
  auto legal = [&](std::size_t first) {
    for(auto row = first; row < end; ++row) {
      unsigned value = 0;
      for(unsigned bit = 0; bit < 10; ++bit) {
        const auto [j, col] = equations[row][bit];
        value |= ((history[j] >> col) & 1U) << bit;
      }
      if(!r.accepts(value))
        return false;
    }
    return true;
  };

  // Limit the Cartesian reference calculation, forcing B = 0 in longer
  // strips. Include vacuous, sparse and dense old histories.
  const auto limit = 1U << rows;
  const auto choices = rows > 6 ? 1U : limit;
  const auto domain = rows > 6 ? PhaseTail::zero_column : ~std::uint64_t{0};
  for(unsigned iter = 0; iter < (rows > 6 ? 5U : 50U); ++iter) {
    for(auto j = start; j < h; ++j)
      history[j] = !iter ? 0 : random_word() & (iter % 2 ? 7 : random_word() & 7);
    const auto c = iter % 3 ? 0U : static_cast<unsigned>(random_word() & (limit - 1));
    const auto* cut = history.data() + h;
    const auto prefix = plan.prefix(cut);
    std::set<Input> joined;
    plan.extend(prefix, domain, c, true, [&] { return plan.history(cut); }, [&](auto a_domain, unsigned b) {
      return plan.enumerate(a_domain, [&](unsigned a) {
        check(joined.emplace(a, b).second, "terminal duplicate");
        return false;
      });
    });
    std::set<unsigned> probed;
    plan.extend(prefix, domain, c, false, [&] { return plan.history(cut); }, [&](auto, unsigned b) {
      probed.insert(b);
      return false;
    });
    for(unsigned b = 0; b < choices; ++b) {
      for(unsigned a = 0; a < limit; ++a) {
        for(unsigned j = 0; j < rows; ++j)
          history[h + j] = ((a >> j) & 1U) | (((b >> j) & 1U) << 1) | (((c >> j) & 1U) << 2);
        const auto supported = legal(h);
        check(joined.contains({a, b}) == supported, "phase product and physical equations");
        if(!supported || probed.contains(b) || h + rows - start > 12)
          continue;
        const auto saved = history;
        for(unsigned d = 0; d < (1U << (h + rows - start)); ++d) {
          for(auto j = start; j < h + rows; ++j)
            history[j] = ((saved[j] & 3U) << 1) | ((d >> (j - start)) & 1U);
          check(!legal(start), "probe excluded an actual D column");
        }
        history = saved;
      }
    }
  }
}


// Compare the diagram's entire language and the cover it picked to an
// independent enumeration. Include dead ends, repeated letters within a
// layer, fan-in, and paths that have the same word but different witnesses.
void rolling_test() {
  using DD = RollingBoundary;
  using Word = std::vector<DD::Id>;
  using Language = std::set<Word>;
  for(unsigned trial = 0; trial < 100; ++trial) {
    DD reached;
    Language known;
    const unsigned width = 1 + random_word() % 6;
    for(unsigned h = 0; h < 12; ++h) {
      reached.start_sample();
      DD::Difference sample{reached, {}};
      sample.graph.resize(width);
      for(auto& layer : sample.graph)
        layer.vertices.resize(1 + random_word() % 6);
      const bool witness = (random_word() & 7) == 0;
      for(unsigned i = 0; i < width; ++i) {
        for(auto& v : sample.graph[i].vertices) {
          v.symbol = random_word() % 3;
          v.witness = (random_word() & 3) == 0;
          if(i + 1 < width)
            for(unsigned j = 0; j < sample.graph[i + 1].vertices.size(); ++j)
              if(random_word() & 1)
                v.children.push_back(j);
        }
      }
      auto enumerate = [&](bool restricted) {
        Language result;
        Word path(width);
        auto walk = [&](auto&& self, unsigned i, unsigned id, bool seen) -> void {
          const auto& layer = sample.graph[i];
          if(restricted && !layer.keep[id])
            return;
          const auto& v = layer.vertices[id];
          path[i] = v.symbol;
          seen |= v.witness;
          if(i + 1 == width && seen)
            result.insert(path);
          for(auto child : v.children)
            self(self, i + 1, child, seen);
        };
        for(unsigned j = 0; j < sample.graph.front().vertices.size(); ++j)
          walk(walk, 0, j, witness);
        return result;
      };
      const auto all = enumerate(false);
      const auto added = sample.apply(witness);
      const auto retained = enumerate(true);
      auto accepts = [&](DD::Id id, const Word& word) {
        for(auto letter : word)
          id = reached.next(id, letter);
        return id == DD::terminal;
      };
      std::size_t novel = 0;
      for(const auto& word : all) {
        const bool fresh = known.insert(word).second;
        check(accepts(added, word) == fresh, "rolling difference");
        check(!fresh || retained.contains(word), "rolling cover");
        novel += fresh;
      }
      for(const auto& word : known)
        check(accepts(reached.root(), word), "rolling union");
      check(reached.count(reached.root()) == known.size() && reached.count(added) == novel,
            "rolling language cardinality");
    }
  }
}

// Enumerate the strip graph directly, keeping the left column in bit
// zero of each row. Check every table bit, including the permutations
// into pair-label and packed triple order, against a scalar queue.
template <unsigned M> void strip_test(const std::string& name, Side side, EdgeMode edge) {
  const auto g = Geometry::parse(name);
  const auto rule = RuleTable::parse("B3/S23");
  const auto p = g.period, k = g.displacement;
  constexpr unsigned radix = 1U << M;
  constexpr unsigned mask = radix - 1;
  std::array<unsigned, radix * radix * radix> previous{};
  const bool left = side == Side::Left;
  const int last = M - 1;
  const int border = left ? -1 : last + 1;
  auto legal = [&](unsigned a, unsigned b, unsigned c, unsigned t) {
    for(int x = -1; x <= last + 1; ++x) {
      if((x < 0 || x > last) && !(edge == EdgeMode::Background && x == border))
        continue;
      unsigned known = 512, value = x < 0 || x > last ? 0 : ((t >> x) & 1U) << 9;
      unsigned bit = 1;
      for(auto row : {a, b, c}) {
        for(int q = x - 1; q <= x + 1; ++q, bit <<= 1) {
          if(q >= 0 && q <= last) {
            known |= bit;
            if((row >> q) & 1U)
              value |= bit;
          } else if((q < 0) == left) {
            known |= bit;
            int place = left ? 0 : last;
            if(edge == EdgeMode::Odd)
              place += left ? 1 : -1;
            if(edge != EdgeMode::Background && ((row >> place) & 1U))
              value |= bit;
          }
        }
      }
      if(!rule.accepts_partial(known, value))
        return false;
    }
    return true;
  };
  for(unsigned b = 0; b < radix; ++b)
    for(unsigned c = 0; c < radix; ++c)
      for(unsigned t = 0; t < radix; ++t)
        for(unsigned a = 0; a < radix; ++a)
          if(legal(a, b, c, t))
            previous[(b * radix + c) * radix + t] |= 1U << a;
  std::vector<unsigned> queue{0};
  std::vector<bool> reached(1U << (2 * p * M));
  reached[0] = true;
  for(std::size_t i = 0; i < queue.size(); ++i) {
    const auto v = queue[i];
    const auto b = (v >> (M * p)) & mask;
    const auto t = (v >> (M * (p - k))) & mask;
    auto choices = previous[(b * radix + (v & mask)) * radix + t];
    for(; choices; choices &= choices - 1) {
      const auto u = (v >> M) | (static_cast<unsigned>(std::countr_zero(choices)) << (M * (2 * p - 1)));
      if(!reached[u]) {
        reached[u] = true;
        queue.push_back(u);
      }
    }
  }

  ReturnStrip table;
  check(table.add<M>(g, rule, side, edge) == queue.size(), "strip reverse graph");
  if(!table.active())
    return;
  using R = BoundaryRelation<3>;
  for(unsigned z = 0; z < reached.size(); z += 1U << (3 * M)) {
    auto key = z >> (3 * M);
    if constexpr(M == 2) {
      // Pair labels have the left cell in the high bit.
      key = ((key & 0x55555555) << 1) | ((key & 0xaaaaaaaa) >> 1);
    }
    R::Edges arcs;
    if constexpr(M == 3) {
      arcs.bits.fill(~std::uint64_t{0});
      std::vector<std::uint8_t> history(table.prefix_rows());
      for(unsigned j = 0; j < history.size(); ++j)
        history[history.size() - j - 1] = (key >> (3 * j)) & 7U;
      auto packed = arcs;
      table.restrict(arcs, history.data() + history.size(), std::nullopt);
      table.restrict(packed, nullptr, key);
      check(arcs.bits == packed.bits, "packed strip");
    }
    for(unsigned x = 0; x < (1U << (3 * M)); ++x) {
      unsigned cols = 0;
      for(unsigned col = 0; col < M; ++col)
        for(unsigned j = 0; j < 3; ++j)
          cols = 2 * cols + ((x >> (M * (2 - j) + col)) & 1U);
      const bool live = M == 2 ? ((table.pairs(key) >> cols) & 1U) : arcs.get(cols);
      check(live == reached[z + x], "strip lookup");
    }
  }
}


} // namespace

int main() {
  using E = EdgeMode;
  geometry_test<1>("3c7-f2b", "B3/S12", E::Odd, E::Background, {0});
  geometry_test<1>("c6d-f2b", "B3578/S24678", E::GlideEven, E::Odd, {0});
  geometry_test<3>("3c7-f2b", "B3/S12", E::Odd, E::Background, {0, 1, 2});
  geometry_test<2>("3c7-f2b", "B36/S125", E::Even, E::Odd, {0, 1});
  geometry_test<2>("2c7-f2b", "B36/S245", E::Background, E::Even, {0, 5});
  geometry_test<3>("c6d-f2b", "B3578/S24678", E::GlideEven, E::Odd, {0, 1, 2});
  geometry_test<3>("2c8d-f2b", "B3/S23", E::GlideOdd, E::Background, {0, 1, 2});
  geometry_test<2>("c4d-f2b", "B3/S23", E::Background, E::GlideEven, {1, 4});
  geometry_test<3>("c5-f2b", "B34ar5in/S2i3-i4-nwz5ceny6cei7e8", E::Odd, E::Even, {0, 1, 2});
  geometry_test<3>("2c4-f2b", "B3/S23", E::GlideOdd, E::GlideEven, {0, 1, 2});
  geometry_test<2>("2c4d-f2b", "B3/S23", E::Odd, E::GlideOdd, {0, 1});
  geometry_test<3>("2c4d-f2b", "B3/S23", E::Odd, E::GlideOdd, {0, 1, 2});
  geometry_test<2>("2c4d-f2b", "B3/S23", E::Odd, E::GlideOdd, {2, 12});
  storage_test<1>(false, 1);
  storage_test<1>(true, 3);
  storage_test<2>(false, 1);
  storage_test<2>(true, 3);
  storage_test<3>(false, 3);
  storage_test<3>(true, 1);
  lookahead_test<2>();
  lookahead_test<3>();
  rolling_test();
  for(auto side : {Side::Left, Side::Right}) {
    for(auto edge : {E::Background, E::Odd, E::Even}) {
      strip_test<2>("c3-f2b", side, edge);
      strip_test<2>("c4-f2b", side, edge);
      strip_test<3>("2c3-f2b", side, edge);
      strip_test<3>("c3-f2b", side, edge);
    }
  }
  phase_test("c2-f2b", "B2456/S5678", 0, 3);
  phase_test("c2-f2b", "B2456/S5678", 6, 1);
  phase_test("c3-f2b", "B3/S23", 4, 3);
  phase_test("3c7-f2b", "B36/S245", 5, 3);
  phase_test("c5-f2b", "B34ar5in/S2i3-i4-nwz5ceny6cei7e8", 6, 1);
  phase_test("2c4-f2b", "B3/S23", 3, 1);
  phase_test("2c6-f2b", "B35/S1268", 5, 1);
  phase_test("c4d-f2b", "B3/S23", 5, 1);
  phase_test("c4d-f2b", "B3/S23", 12, 0);
  phase_test("2c4d-f2b", "B3/S23", 3, 1);
  phase_test("c6d-f2b", "B3578/S24678", 6, 0);
  phase_test("2c8d-f2b", "B3/S23", 4, 0);
  std::cout << comparisons << " boundary checks passed\n";
}
