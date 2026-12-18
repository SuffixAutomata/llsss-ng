#include "rlife/boundary_lookahead.hpp"
#include "rlife/rolling_boundary.hpp"
#include "rlife/phase_tail.hpp"
#include "rlife/return_schedule.hpp"
#include "rlife/return_strip.hpp"
#include "rlife/row_support.hpp"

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

void return_schedule_test() {
  constexpr std::uint64_t gib = 1ULL << 30;
  ReturnSchedule policy;
  policy.initialize(7, 1);
  check(policy.spacing() == 21 && policy.span() == 14, "initial probe");
  policy.observe(1000000);
  policy.observe(3000000);
  check(!policy.move_to_ending(14 * gib, 2 * gib, 3) && policy.move_to_ending(14 * gib, 3 * gib, 3) == 3,
        "advance cut under pressure");
  check(!policy.reserve_probe(0, gib) && !policy.reserve_probe(4 * gib, gib / 2) &&
        policy.reserve_probe(4 * gib, gib), "reserve before memory exhaustion");
  check(policy.span(true) == 21 && policy.retry_span(21) == 17 && policy.retry_span(17) == 14 &&
        !policy.retry_span(14), "retry at the same prefix");
  policy.begin(4 * gib, gib, true);
  check(!policy.reserve_probe(4 * gib, 2 * gib), "require new prefix work");
  policy.layer(20000, 12000, 300);
  policy.feedback(false);
  check(policy.spacing() == 17 && policy.span() == 18, "cheap probe");
  check(!policy.begin(gib, gib + 1, false).items, "no budget after cap");
  policy.feedback(true);
  check(policy.spacing() == 21 && policy.span() == 14, "limited probe");
  policy.observe(1000000);
  check(!policy.move_to_ending(14 * gib, 3 * gib, 3), "no early join on shrinking frontier");
  policy.observe(24000000);
  check(!policy.reserve_probe(4 * gib, gib) && policy.reserve_probe(4 * gib, 2 * gib),
        "resume after a substantial expansion");
  check(policy.move_to_ending(14 * gib, gib, 3) == 2 && policy.move_to_ending(14 * gib, gib, 1) == 1,
        "split last block on steep growth");
  check(!policy.move_to_ending(gib, gib / 32, 3), "ignore small early spikes");
  ReturnSchedule split;
  split.initialize(8, 4);
  check(split.span(true) == 24 && split.retry_span(24) == 20 && split.retry_span(20) == 16 &&
        !split.retry_span(16), "aligned retries");
  for(int i = 0; i < 16; ++i) {
    split.feedback(i < 8);
    check(split.spacing() % 4 == 0 && split.span() % 4 == 0 && split.span() <= 24 && split.span() >= 8,
          "aligned adaptive probes");
  }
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
template <class Plan = PhaseTail>
void phase_test(const std::string& geometry, const std::string& rule, unsigned rows, unsigned extra) {
  const auto g = Geometry::parse(geometry);
  const auto r = RuleTable::parse(rule);
  GeometryAcceptance ca;
  ca.build(g, r, EdgeMode::Background, EdgeMode::Background);
  const auto start = g.short_window();
  const auto h = g.long_window() + extra;
  const auto end = h + rows + start;
  check(g.complete_tile(end), "terminal test ends between tiles");
  Plan plan(ca, g, r, h, rows);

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
  auto domain = Plan::zero_column;
  if(rows <= 6) {
    if constexpr(std::is_same_v<Plan, PhaseTail>)
      domain = ~std::uint64_t{0};
    else
      domain.fill(65535U);
  }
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
    std::map<unsigned, std::uint32_t> compatibility;
    plan.template extend<true>(prefix, domain, c, false, [&] { return plan.history(cut); }, [&](auto, unsigned b, auto mask) {
      check(probed.contains(b), "filtered product passed an impossible probe");
      compatibility.emplace(b, mask);
      return false;
    });
    check(compatibility.size() == probed.size(), "filtered probe disagrees with ordinary probe");
    for(unsigned b = 0; b < choices; ++b) {
      for(unsigned a = 0; a < limit; ++a) {
        for(unsigned j = 0; j < rows; ++j)
          history[h + j] = ((a >> j) & 1U) | (((b >> j) & 1U) << 1) | (((c >> j) & 1U) << 2);
        const auto supported = legal(h);
        check(joined.contains({a, b}) == supported, "phase product and physical equations");
        if(!supported || h + rows - start > 12)
          continue;
        const auto saved = history;
        for(unsigned d = 0; d < (1U << (h + rows - start)); ++d) {
          for(auto j = start; j < h + rows; ++j)
            history[j] = ((saved[j] & 3U) << 1) | ((d >> (j - start)) & 1U);
          if(legal(start)) {
            check(probed.contains(b), "probe excluded an actual D column");
            check(!(plan.template prefix<true>(cut).signature & ~compatibility.at(b)), "old-D mask rejected a continuation");
          }
        }
        std::copy(saved.begin(), saved.end(), history.begin());
      }
    }
  }
}

// With zero old columns and B = C = 0, every single-phase factor
// includes 0. Sweep the whole 16-letter alphabet at each physical time,
// holding all the other phases at zero. This exercises even bit 31
// without enumerating all 2^32 concrete A columns.
void wide_phases(const std::string& geometry, unsigned extra, unsigned rows) {
  const auto g = Geometry::parse(geometry);
  const auto r = RuleTable::parse("B3/S23");
  GeometryAcceptance ca;
  ca.build(g, r, EdgeMode::Background, EdgeMode::Background);
  const auto h = g.long_window() + extra;
  const auto stop = h + rows + g.short_window();
  check(g.complete_tile(stop), "incomplete wide test");
  WidePhaseTail plan(ca, g, r, h, rows);
  std::vector<std::uint8_t> history(stop);
  const auto* cut = history.data() + h;
  auto old = plan.prefix<true>(cut);
  unsigned count = 0;
  plan.extend<true>(old, WidePhaseTail::zero_column, 0, false, [&] { return plan.history(cut); },
                    [&](auto domain, unsigned b, auto mask) {
    ++count;
    check(!b && !(old.signature & ~mask), "wide all-zero continuation");
    for(int t = 0; t < g.period; ++t) {
      std::vector<unsigned> offsets;
      for(unsigned j = 0; j < rows; ++j) {
        auto time = g.to_physical(g.cell(0, h + j)).t;
        if((time % g.period + g.period) % g.period == t)
          offsets.push_back(j);
      }
      check(offsets.size() <= 4, "too many bits in wide phase");
      unsigned possible = 0;
      for(unsigned val = 0; val < (1U << offsets.size()); ++val) {
        // A birth in the center column requires three live neighbors
        // from A. Test all physical vertical triples in A.
        bool accept = true;
        for(unsigned j = 2; j < offsets.size(); ++j)
          if(((val >> (j - 2)) & 7) == 7)
            accept = false;
        if(accept)
          possible |= 1U << val;
      }
      check(domain[t] == possible, "wide product differs from physical triple test");
    }
    return false;
  });
  check(count == 1, "lost zero column in wide phase plan");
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


void row_order_test() {
  for(int p = 2; p <= rows::Order::max_period; ++p) {
    for(int k = 1; k < p; ++k) {
      const auto g = Geometry::parse(std::to_string(k) + "c" + std::to_string(p) + "-f2b");
      const rows::Order order(g);
      auto physical_index = [&](std::int64_t y, std::int64_t t) {
        return p * y + k * t + (t % p + p) % p / (p / order.tile);
      };
      for(int j = 0; j < 12 * p; ++j) {
        const auto cell = g.to_physical(g.cell(0, j));
        const auto at = physical_index(cell.y, cell.t);
        check(at == j - j % order.tile + order.source_slot(g, j), "row physical index");
        check(physical_index(cell.y, cell.t + 1) == at + order.jump[at % p], "row time jump");
        check(order.back[order.next[at % p]] == order.jump[at % p], "inverse time jump");
      }
    }
  }
}

template <unsigned Words> struct ScalarRows {
  const RuleTable& rule;
  EdgeMode left;
  unsigned w;

  bool live(unsigned row, int x) const {
    if(x < 0 && left != EdgeMode::Background)
      x = -x - (left == EdgeMode::Even);
    return x >= 0 && x < static_cast<int>(w) && ((row >> x) & 1U);
  }

  rows::Row evolve(unsigned a, unsigned b, unsigned c) const {
    unsigned y = 0;
    for(int x = left == EdgeMode::Background ? -1 : 0; x <= static_cast<int>(w); ++x) {
      unsigned mask = 0, bit = 0;
      for(auto row : {a, b, c})
        for(int col = x - 1; col <= x + 1; ++col)
          mask |= static_cast<unsigned>(live(row, col)) << bit++;
      if(rule.accepts(mask | 512U)) {
        if(x < 0 || x == static_cast<int>(w))
          return rows::invalid;
        y |= 1U << x;
      }
    }
    return static_cast<rows::Row>(y);
  }

  rows::Mask<Words> inverse(unsigned a, unsigned b, unsigned y) const {
    rows::Mask<Words> values{};
    for(unsigned c = 0; c < (1U << w); ++c)
      if(evolve(a, b, c) == y)
        values.set(c);
    return values;
  }

  rows::Mask<Words> out(unsigned a, unsigned b) const {
    rows::Mask<Words> values{};
    for(unsigned c = 0; c < (1U << w); ++c) {
      auto y = evolve(a, b, c);
      if(y != rows::invalid)
        values.set(y);
    }
    return values;
  }
};

// Independently classify complete physical triples. Omitting neighbors
// at a segment boundary can admit extra results but must preserve every
// one that passes the whole-row test.
template <unsigned Words, class Table>
void ending_test(unsigned w, const Table& table) {
  const auto n = 1U << w;
  auto row = [&] { return static_cast<rows::Row>(random_word() % n); };
  for(int i = 0; i < 32; ++i) {
    const auto m = row(), x = row(), a = row(), b = row();
    std::array<rows::Mask<Words>, 1 + rows::ending_classes> allowed{};
    for(unsigned u = 0; u < n; ++u) {
      const auto y = table.evolve(m, x, u);
      if(y == rows::invalid)
        continue;
      allowed[0].set(y);
      // Enumerate the next physical row V completely on the small
      // table and sample it on the split tables. No membership test
      // can depend on a value outside the strip.
      for(unsigned j = 0; j < (Words == 1 ? n : 3U); ++j) {
        const auto v = Words == 1 ? j : j ? row() : 0;
        if(table.evolve(v, 0, 0))
          continue;
        const auto d = table.evolve(u, v, 0), e = table.evolve(x, u, v);
        if(d == rows::invalid || e == rows::invalid || table.evolve(d, 0, 0))
          continue;
        const auto center = table.evolve(y, e, d), bottom = table.evolve(e, d, 0);
        if(center == rows::invalid || bottom == rows::invalid || table.evolve(bottom, 0, 0))
          continue;
        const auto q = table.evolve(center, bottom, 0);
        if(q == rows::invalid || table.evolve(q, 0, 0))
          continue;
        allowed[5].set(y);
        if(!q)
          allowed[6].set(y);
        if(!q && !bottom)
          allowed[7].set(y);
        if(!q && !bottom && !d)
          allowed[8].set(y);
      }
      const auto e = table.evolve(x, u, 0);
      if(e == rows::invalid || table.evolve(u, 0, 0) || table.evolve(e, 0, 0))
        continue;
      const auto last = table.evolve(y, e, 0);
      if(last == rows::invalid || table.evolve(last, 0, 0))
        continue;
      allowed[1].set(y);
      if(!last)
        allowed[2].set(y);
      if(!last && !e)
        allowed[3].set(y);
      if(!last && !e && !u)
        allowed[4].set(y);
    }
    auto previous = allowed[0];
    for(unsigned k = 1; k <= rows::ending_classes; ++k) {
      if(k == 5)
        previous = allowed[0];
      rows::Mask<Words> actual{};
      if constexpr(requires { table.out(m, x, k); }) {
        actual = table.out(m, x, k);
      } else {
        for(unsigned y = 0; y < n; ++y)
          if(table.direct(m, x, y, k))
            actual.set(y);
        // Choose a likely nonempty join, but also cover empty ones.
        auto copy = allowed[k];
        auto y = copy.take();
        auto z = y == rows::invalid ? rows::invalid : table.evolve(a, b, y);
        if(z == rows::invalid)
          z = row();
        const auto both = actual & table.inverse(a, b, z);
        check(table.through(m, x, a, b, z, k) == !both.empty(), "finite two-step projection");
        rows::Mask<Words> list{};
        table.materialize(m, std::array<rows::Row, 1>{x}, a, b, z, [&](auto value) { list.set(value); }, k);
        check(list == both, "finite enumeration");
      }
      check((allowed[k] & actual) == allowed[k], "finite filter lost support");
      check((previous & actual) == actual, "finite support not nested");
      if constexpr(Words == 1)
        check(actual == allowed[k], "single segment end");
      previous = actual;
    }
  }
}

template <unsigned Words> void row_table_test(unsigned w, EdgeMode left, const RuleTable& rule) {
  const rows::Table<Words> table(rule, left, w, true);
  ending_test<Words>(w, table);
  const ScalarRows<Words> scalar{rule, left, w};
  const unsigned n = 1U << w;
  const auto sample = std::min(n * n, 256U);
  for(unsigned i = 0; i < sample; ++i) {
    const unsigned a = sample == n * n ? i / n : random_word() % n;
    const unsigned b = sample == n * n ? i % n : random_word() % n;
    rows::Mask<Words> out{};
    std::vector<rows::Mask<Words>> inverse(n);
    for(unsigned c = 0; c < n; ++c) {
      const auto y = scalar.evolve(a, b, c);
      check(y == table.evolve(a, b, c), "row evolution");
      if(y != rows::invalid) {
        out.set(y);
        inverse[y].set(c);
      }
    }
    check(out == table.out(a, b), "row image");
    for(unsigned y = 0; y < n; ++y)
      check(table.inverse(a, b, y) == inverse[y], "row inverse");
  }
}

// Exercise every one-hot pair of overlap masks. A spurious match
// between the two values of an interior Y bit can otherwise hide
// behind a different, valid assignment in a whole-row test.
template <unsigned Gap> void middle_test(const RuleTable& rule, bool all_pairs) {
  constexpr unsigned n = 4U << Gap;
  rows::Middle<Gap> middle;
  middle.build(rule);
  auto evolve = [&](unsigned pair, unsigned c) {
    unsigned result = 0;
    for(unsigned j = 0; j < Gap; ++j) {
      unsigned mask = 512, bit = 0;
      for(unsigned row : {pair / n, pair % n, c})
        for(unsigned i = j; i < j + 3; ++i)
          mask |= ((row >> i) & 1U) << bit++;
      if(rule.accepts(mask))
        result |= 1U << j;
    }
    return result;
  };
  // In the fast regression cover each input pair once per side.
  // In the full sweep pair each first equation with every second one.
  for(unsigned k = 0; k < (all_pairs ? n * n * n * n : n * n); ++k) {
    const unsigned mx = k % (n * n);
    const unsigned ab = (mx * 397 + 51 + k / (n * n)) % (n * n);
    unsigned outputs[16][16]{};
    for(unsigned u = 0; u < n; ++u) {
      const auto center = evolve(mx, u);
      for(unsigned ends = 0; ends < 4; ++ends) {
        const auto y = (center << 1) | (ends & 1) | ((ends >> 1) << (Gap + 1));
        const auto l = (y & 3) + 4 * (u & 3), r = (y >> Gap) + 4 * (u >> Gap);
        outputs[l][r] |= 1U << evolve(ab, y);
      }
    }
    for(unsigned l = 0; l < 16; ++l)
      for(unsigned r = 0; r < 16; ++r)
        for(unsigned z = 0; z < (1U << Gap); ++z)
          check(middle.join(mx, (ab << Gap) | z, 1U << l, 1U << r) == bool(outputs[l][r] & (1U << z)),
                "middle overlap assignment");
  }
}

// Cross-check scalar, direct, two-equation, and enumerated forms of
// the same relation. A random Z alone would mostly give empty joins.
template <unsigned Words> void projection_test(unsigned w, EdgeMode edge, const RuleTable& rule) {
  const std::conditional_t<(Words <= 64), rows::Table<Words>, ScalarRows<Words>> full{rule, edge, w};
  const rows::Projection<Words> projected(rule, edge, w, true);
  ending_test<Words>(w, projected);
  const auto row = [&] { return static_cast<rows::Row>(random_word() % (1U << w)); };
  for(int i = 0; i < (Words <= 64 ? 5000 : 24); ++i) {
    const auto a = row(), b = row(), mid = row();
    std::vector<rows::Row> xs(1 + random_word() % 8);
    std::generate(xs.begin(), xs.end(), row);
    const auto seed = row();
    auto y = full.evolve(mid, xs.front(), seed);
    check(projected.evolve(mid, xs.front(), seed) == y, "projected evolution");
    if(y == rows::invalid || i % 3 == 1)
      y = row();
    auto z = full.evolve(a, b, y);
    if(z == rows::invalid || i % 3 == 2)
      z = row();
    const auto ys = full.inverse(a, b, z);
    check(projected.inverse(a, b, z) == ys, "projected reverse");
    rows::Mask<Words> possible{};
    for(auto x : xs) {
      const auto out = full.out(mid, x);
      possible |= out;
      check(projected.direct(mid, x, y) == out.contains(y), "projected direct");
      check(projected.through(mid, x, a, b, z) == !(out & ys).empty(), "projected pair");
    }
    auto expected = possible & ys;
    projected.materialize(mid, xs, a, b, z, [&](auto value) {
      check(value == expected.take(), "projected enumeration");
    });
    check(expected.empty(), "missing projected rows");
  }
}

// Follow a particular completion through every rolling cut, including
// after donating a partially consumed branch. The scalar check validates
// the fixture in its actual position, including both outside columns.
template <unsigned Words, bool Dense = (Words <= 8)>
void cycle_path(const char* geometry, const char* name, EdgeMode edge, unsigned bits,
                std::vector<rows::Row> body, unsigned shift) {
  using Cycle = std::conditional_t<Dense, rows::DenseCycle<Words>, rows::ProjectedCycle<Words>>;
  const rows::Order order(Geometry::parse(geometry));
  const auto rule = RuleTable::parse(name);
  const ScalarRows<Words> scalar{rule, edge, bits};
  const unsigned p = order.p;
  const unsigned end = 2 * p + body.size();
  std::vector<rows::Row> path(end + 2 * p);
  for(unsigned j = 0; j < body.size(); ++j)
    path[2 * p + j] = body[j] << shift;
  for(unsigned j = 2 * p; j < path.size(); ++j)
    check(scalar.evolve(path[j - 2 * p], path[j - p], path[j]) == path[j - p + order.jump[j % p]],
          "invalid path fixture");

  const Cycle cycle(order, rule, edge, bits, true);
  const rows::SeedPlans plans(order, end);
  std::vector<typename Cycle::State> states(end + 1);
  std::vector<typename Cycle::Payload> jobs(end + 1);
  check(cycle.begin(path.data() + 2 * p, jobs[2 * p], body.size()), "empty initial ring");
  cycle.load(states[2 * p], jobs[2 * p]);
  for(unsigned h = 2 * p; h <= end; ++h) {
    const auto slot = h % p;
    auto& state = states[h];
    if(end - h < 3 * p) {
      const auto domains = cycle.domains(state);
      rows::Ending<Cycle> close(order, cycle.table, domains, slot, end - h, 96, plans);
      const auto answer = close.solve(path.data() + h);
      check(answer != rows::Answer::No, "lost implicit ending");
      if(h == end)
        check(answer == rows::Answer::Yes, "failed to join at zero gap");
    }
    if(h == end)
      break;
    if(h % 3 == 0 && h != 2 * p) {
      if constexpr(Dense) {
        auto pending = state.ring[slot];
        while(pending.take() < path[h])
          cycle.take(state, slot);
      } else {
        const auto& pending = *state.lists[slot];
        while(state.position < pending.size() && pending[state.position] < path[h])
          cycle.take(state, slot);
      }
      jobs[h] = cycle.release(state, slot);
      cycle.load(state, jobs[h]);
    }
    auto row = cycle.take(state, slot);
    while(row < path[h])
      row = cycle.take(state, slot);
    check(row == path[h], "row candidate lost");
    check(cycle.extend(path.data() + h, slot, end - h, state, states[h + 1], row), "row transfer failed");
  }

  if constexpr(!Dense) {
    if(order.tile != 1 || order.k < 2 || 1 + 2 * order.k >= order.p)
      return;
    // Force both parities of adjacent swaps on an actual ship. Start
    // with empty workspace so no transfer can consult future answers.
    // Check donation on the later row before filling the earlier one.
    for(unsigned parity = 0; parity < 2; ++parity) {
      std::vector<rows::Row> written(path.size(), 0);
      states.clear();
      states.resize(path.size() + 1);
      jobs.clear();
      jobs.resize(path.size());
      check(cycle.begin(written.data() + 2 * p, jobs[2 * p], SIZE_MAX), "no open starting ring");
      cycle.load(states[2 * p], jobs[2 * p]);
      unsigned reordered = 0;
      for(unsigned h = 2 * p; h < path.size(); ++h) {
        auto& state = states[h];
        const auto root = h % p;
        if(state.offset == 0 && h >= 3 * p && h + 1 < path.size() && root + 1 < p && root % 2 == parity)
          state.offset = 1;
        const auto index = static_cast<int>(h) + state.offset;
        if(state.offset > 0) {
          ++reordered;
          const auto& pending = *state.lists[root + 1];
          while(state.position < pending.size() && pending[state.position] < path[index])
            cycle.take(state, root);
          jobs[h] = cycle.release(state, root);
          check(!cycle.pending(state, root), "reordered donation retained siblings");
          cycle.load(state, jobs[h]);
          check(!state.offset, "job retained a gap");
          state.offset = 1;
        }
        auto x = cycle.take(state, root);
        while(x < path[index])
          x = cycle.take(state, root);
        check(x == path[index], "lost row at a reordered cut");
        check(cycle.extend(written.data() + h, root, SIZE_MAX, state, states[h + 1], x),
              "reordered transfer rejected a ship");
      }
      check(reordered && written == path, "incorrect reordered reconstruction");
    }
  }
}

} // namespace

int main(int argc, char** argv) {
  const bool all_pairs = argc == 2 && std::string(argv[1]) == "--all-middle";
  if(argc != 1 && !all_pairs)
    throw std::invalid_argument("usage: boundary_regression [--all-middle]");
  const auto highlife = RuleTable::parse("B36/S23");
  middle_test<1>(highlife, all_pairs);
  middle_test<2>(highlife, all_pairs);
  middle_test<3>(highlife, all_pairs);
  if(all_pairs) {
    std::cout << comparisons << " middle checks passed\n";
    return 0;
  }
  using E = EdgeMode;
  return_schedule_test();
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
  phase_test<WidePhaseTail>("c2-f2b", "B2456/S5678", 8, 3);
  phase_test<WidePhaseTail>("c3-f2b", "B3/S23", 12, 2);
  phase_test<WidePhaseTail>("2c4-f2b", "B3/S23", 15, 1);
  phase_test<WidePhaseTail>("c4d-f2b", "B3/S23", 14, 0);
  phase_test<WidePhaseTail>("2c8-f2b", "B37/S014568", 6, 0);
  wide_phases("3c7-f2b", 1, 28);
  wide_phases("2c8-f2b", 1, 31);
  wide_phases("3c8-f2b", 3, 32);
  row_order_test();
  cycle_path<1>("c7-f2b", "B357/S017", E::Even, 4,
      {1,1,0,0,0,0,3,0,2,4,4,4,7,4,5,6,0,0,3,0,1,2,1,2,3,0,1,2,1,6,1,2,5,5,4,7,4,2,3,0,2,1,1,0,0,0,1,1}, 0);
  const std::vector<rows::Row> eighth = {1,0,0,1,2,0,1,3,0,0,3,6,4,3,7,4,12,7,15,7,9,6,6,14,7,13,5,12,5,2,5,2,5,1,2,1};
  cycle_path<8>("c8-f2b", "B34/S346", E::Odd, 9, eighth, 0);
  cycle_path<16, true>("c8-f2b", "B34/S346", E::Odd, 10, eighth, 0);
  cycle_path<2>("3c7-f2b", "B346/S125678", E::Odd, 7,
      {1,1,0,2,3,3,4,3,5,7,7,4,7,3,7,3,0,5,0,6,1,0,0,2,3,1,0,0,0,0,0,0,0,0,1}, 0);
  cycle_path<4>("2c8-f2b", "B37/S014568", E::Odd, 8,
      {0,1,0,0,0,0,3,4,2,2,0,6,7,14,0,6,14,7,15,15,8,7,12,7,3,12,1,0,1,4,1,0,0,1,2,1,0,1,0,1,1,0,1,0}, 0);
  cycle_path<16>("3c7-f2b", "B346/S125678", E::Odd, 10,
      {1,1,0,2,3,3,4,3,5,7,7,4,7,3,7,3,0,5,0,6,1,0,0,2,3,1,0,0,0,0,0,0,0,0,1}, 0);
  cycle_path<16>("2c7-f2b", "B358/S03478", E::Even, 10,
      {1,1,1,1,1,3,3,1,7,1,3,3,1,6,6,4,2,15,6,6,7,3,9,7,0,2,5,6,0,6,1,1,1}, 0);
  // A 3c/8 orbit crossing each split in the wide projections.
  // In the two reflected strips the other copy evolves independently.
  const std::vector<rows::Row> orbit = {4,4,0,10,10,14,14,21,14,14,31,14,31,4,10,27,0,17,27,4,4,4,10};
  for(auto edge : {E::Background, E::Odd, E::Even}) {
    cycle_path<64>("3c8-f2b", "B2e3ai4r5i/S2ace3ejnq4ij", edge, 12, orbit, 4);
    cycle_path<128>("3c8-f2b", "B2e3ai4r5i/S2ace3ejnq4ij", edge, 13, orbit, 4);
    cycle_path<256>("3c8-f2b", "B2e3ai4r5i/S2ace3ejnq4ij", edge, 14, orbit, 5);
    cycle_path<512>("3c8-f2b", "B2e3ai4r5i/S2ace3ejnq4ij", edge, 15, orbit, 5);
  }
  cycle_path<128>("2c8-f2b", "B37/S014568", E::Odd, 13,
      {0,1,0,0,0,0,3,4,2,2,0,6,7,14,0,6,14,7,15,15,8,7,12,7,3,12,1,0,1,4,1,0,0,1,2,1,0,1,0,1,1,0,1,0}, 0);
  // Place the active cells across the middle pair in a 14-bit row.
  cycle_path<256>("2c8-f2b", "B34567/S12678", E::Background, 14,
      {2,2,2,2,5,5,7,7,5,5,7,7,2,2,2,2,5,5,7,7,0,0,0,0,0,0,0,0,2,2}, 5);
  for(auto left : {E::Background, E::Odd, E::Even}) {
    const auto rule = RuleTable::parse(left == E::Odd ? "B34ar5in/S2i3-i4-nwz5ceny6cei7e8" : "B3/S23");
    for(unsigned w = 1; w <= 6; ++w)
      row_table_test<1>(w, left, rule);
    row_table_test<2>(7, left, rule);
    row_table_test<4>(8, left, rule);
    row_table_test<8>(9, left, rule);
    row_table_test<16>(10, left, rule);
    row_table_test<32>(11, left, rule);
    row_table_test<64>(12, left, rule);
    projection_test<16>(10, left, rule);
    projection_test<32>(11, left, rule);
    projection_test<64>(12, left, rule);
    projection_test<128>(13, left, rule);
    projection_test<256>(14, left, rule);
    projection_test<512>(15, left, rule);
  }
  projection_test<256>(14, E::Odd, highlife);
  projection_test<512>(15, E::Odd, highlife);
  std::cout << comparisons << " boundary checks passed\n";
}
