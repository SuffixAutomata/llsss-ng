// Check the three-row column contraction by enumerating actual CA rows.
// No projection, inverse lookup or decomposition of the output is used
// in the reference computation.
#include "rlife/frontier_order.hpp"
#include "rlife/frontier_band.hpp"
#include "rlife/frontier_pass.hpp"

#include <iostream>
#include <random>
#include <set>

namespace {
using namespace rlife::llsss;
using namespace rlife::llsss::rows;

// Direct physical neighborhoods, including the two possible births
// immediately outside the strip. A symmetric left edge is internal.
WideRow scalar(const RuleTable& rule, EdgeMode edge, int bits, WideRow a, WideRow b, WideRow c) {
  auto cell = [&](WideRow row, int x) {
    if(x < 0 && edge != EdgeMode::Background)
      x = edge == EdgeMode::Odd ? -x : -1-x;
    return x < 0 || x >= bits ? 0U : (row >> x) & 1U;
  };
  WideRow result = 0;
  for(int x = edge == EdgeMode::Background ? -1 : 0; x <= bits; ++x) {
    auto group = [&](WideRow row) { return cell(row,x-1) | (cell(row,x)<<1) | (cell(row,x+1)<<2); };
    if(!rule.accepts(group(a) | (group(b)<<3) | (group(c)<<6))) {
      if(x < 0 || x >= bits)
        return std::numeric_limits<WideRow>::max();
      result |= 1U << x;
    }
  }
  return result;
}

// Give the hidden inputs all 16^3 assignments. Each triple determines
// its intermediate values and the requested x without any inversions.
void weights(const Order& order, const RuleTable& rule, EdgeMode edge) {
  const int p = order.p, k = order.k, d = p-k, j = p-2*k;
  Projection<1> table(rule, edge, 4);
  std::mt19937 rng(p);
  PriorityPass pass;
  std::vector<Word> scores;
  for(int trial = 0; trial < 40; ++trial) {
    const int root = trial%p;
    Row past[18];
    Row* t = past+2*p;
    std::generate(past, t, [&] { return rng()%16; });
    std::vector<Row> before, after, xs;
    for(Row x = 0; x < 16; ++x) {
      xs.push_back(x);
      if(rng()%3) before.push_back(x);
      if(rng()%3) after.push_back(x);
    }
    std::array<const std::vector<Row>*, Order::max_period> lists{};
    lists[root] = &xs;
    lists[(root+j)%p] = &before;
    lists[(root+k)%p] = &after;
    const auto pos = rng()%16;
    if(!pass.weights(table, t, p, k, root, lists, pos, scores, [] { return false; }))
      throw std::logic_error("unexpected pause while pricing rows");
    std::vector<Word> expected(16-pos);
    for(Row a = 0; a < 16; ++a) {
      const auto z = scalar(rule, edge, 4, t[d+j-2*p], t[d+j-p], a);
      if(!std::binary_search(before.begin(), before.end(), z))
        continue;
      for(Row b = 0; b < 16; ++b) {
        const auto m = scalar(rule, edge, 4, t[-2*k], z, b);
        if(m >= 16)
          continue;
        const auto x = scalar(rule, edge, 4, t[d-2*p], t[d-p], m);
        if(x < pos || x >= 16)
          continue;
        for(Row u = 0; u < 16; ++u) {
          const auto y = scalar(rule, edge, 4, t[-p], x, u);
          expected[x-pos] += std::binary_search(after.begin(), after.end(), y);
        }
      }
    }
    if(scores != expected)
      throw std::logic_error("priority mass differs from direct hidden inputs");
  }
  const Word n = PriorityPass::unit;
  if(PriorityPass::portion(n, 2*n-1, 2*n) != n-1)
    throw std::logic_error("priority quotient overflow");
  for(Word i = 0; i < 256; ++i) {
    const Word step = n/16;
    PriorityPass::Interval interval{rng()*1024ULL, rng()*512ULL};
    unsigned points = 0;
    for(auto r = PriorityPass::shift%step; r < n; r += step)
      points += r >= interval.lo && r < interval.lo+interval.size;
    if(interval.selected(step, FrontierPass::Grid) != bool(points) ||
       (interval.selected(step, FrontierPass::Cutoff) && !points))
      throw std::logic_error("priority interval disagrees with literal grid");
  }
}

template<unsigned Words>
void check(const RuleTable& rule, EdgeMode edge, unsigned bits, unsigned trials) {
  using Row = ProjectedRow<Words>;
  constexpr Row invalid = std::numeric_limits<Row>::max();
  Projection<Words> table(rule, edge, bits);
  std::mt19937 rng(10000 + bits);
  const auto size = 1U<<bits;
  std::vector<unsigned> reached(size), middle(size), image(size), single(size);
  unsigned hits = 0;
  for(unsigned i = 1; i <= trials; ++i) {
    auto row = [&]() -> Row { return rng() % size; };
    const Row a = row(), c = row(), d = row(), e = row(), f = row();
    if constexpr(Words <= 512) {
      for(Row target : {row(), table.evolve(a,c,d)}) {
        if(target != invalid && table.inverse_count(a,c,target) != table.inverse(a,c,target).count())
          throw std::logic_error("hidden input multiplicity differs from full inverse");
      }
    }
    Row bs[] = {row(), row(), row()};
    const std::span<const Row> sources(bs, 1 + rng()%3);
    Row example = invalid, mid_example = invalid;
    if(bits >= 16) {
      for(unsigned j = 0; j < 256; ++j) {
        const Row u = j == 0 ? 65535 : j == 1 ? size-1 : row();
        if(table.evolve(a,bs[0],u) != scalar(rule,edge,bits,a,bs[0],u))
          throw std::logic_error("wide physical evolution mismatch");
      }
    }
    for(auto b : sources) {
      for(unsigned u = 0; u < size; ++u) {
        const auto v = table.evolve(a, b, u);
        if(v == invalid)
          continue;
        image[v] = i;
        if(b == bs[0])
          single[v] = i;
        const auto w = table.evolve(c, d, v);
        if(w == invalid)
          continue;
        if(b == bs[0]) {
          middle[w] = i;
          mid_example = w;
        }
        const auto z = table.evolve(e, f, w);
        if(z != invalid) {
          example = z;
          reached[z] = i;
        }
      }
    }
    if constexpr(Words > 512) {
      const Row z = mid_example == invalid ? 0 : mid_example;
      auto swept = table.image_union(a, sources);
      const auto allowed = table.inverse(c, d, z);
      std::vector<Row> actual, expected;
      table.materialize(a, sources, c, d, z, [&](Row v) { actual.push_back(v); });
      for(Row v = 0; v < size; ++v) {
        if(((swept[v / 64] >> (v % 64)) & 1) != (image[v] == i) ||
           table.direct(a, bs[0], v) != (single[v] == i))
          throw std::logic_error("wide image mismatch");
        const auto inverse = table.evolve(c, d, v) == z;
        if(allowed.contains(v) != inverse)
          throw std::logic_error("wide inverse mismatch");
        if(inverse && image[v] == i)
          expected.push_back(v);
      }
      if(actual != expected)
        throw std::logic_error("wide domain or enumeration order mismatch");
      table.map_image(swept, c, d);
      table.map_image(swept, e, f);
      for(Row z = 0; z < size; ++z)
        if(((swept[z / 64] >> (z % 64)) & 1) != (reached[z] == i))
          throw std::logic_error("wide projected image mismatch");
    }
    auto compare = [&](Row z) {
      if(table.through(a, bs[0], c, d, z) != (middle[z] == i))
        throw std::logic_error("two-row column mismatch, width " + std::to_string(bits));
      const auto allowed = table.triple(a, sources, c, d, e, f, z);
      if(allowed != (reached[z] == i))
        throw std::logic_error("three-row column mismatch, width " + std::to_string(bits));
      hits += allowed;
    };
    if(example != invalid)
      compare(example);
    if(mid_example != invalid)
      compare(mid_example);
    if constexpr(Words == 16) {
      const Row targets[] = {row(), row(), i%2 && example != invalid ? example : row()};
      const bool hit = std::ranges::any_of(targets, [&](Row y) { return reached[y] == i; });
      if(table.chain(a, sources, c, d, e, f, targets) != hit ||
         table.chain(a, sources, c, d, e, f, {}) ||
         table.chain(a, {}, c, d, e, f, targets))
        throw std::logic_error("grouped three-row column mismatch");
    }
    if(bits <= 9) {
      for(unsigned z = 0; z < size; ++z)
        compare(z);
    } else {
      compare(0);
      for(int j = 0; j < 32; ++j)
        compare(row());
    }
  }
  if(hits == 0)
    throw std::logic_error("test never saw a supported combination");
}

// The 2c/9 witness from tests/frontier.py. Unfold both halves of the
// odd ship into an unrestricted strip and translate it to the far edge.
// Unlike a blank-background negative test this needs every high bit.
template<unsigned Words>
void replay(unsigned bits) {
  using Cycle = ProjectedCycle<Words>;
  const Order order(Geometry::parse("2c9-f2b"));
  Cycle cycle(order, RuleTable::parse("B37/S24678"), EdgeMode::Background, bits, true);
  const WideRow active[] = {
    8,0,8,8,8,20,0,28,0,20,28,20,28,34,42,42,8,62,20,34,54,62,54,54,85,
    0,73,20,65,54,0,65,28,34,42,34,20,0,54,0,0,0,0,8,0,20
  };
  constexpr int p = 9, hmax = 4*p + std::size(active);
  std::array<WideRow, hmax+p> rows{};
  for(unsigned i = 0; i < std::size(active); ++i)
    rows[2*p+i] = active[i] << (bits-7);
  typename Cycle::Payload data;
  std::array<typename Cycle::State, hmax+1> frames;
  if(!cycle.begin(rows.data()+2*p, data, SIZE_MAX))
    throw std::logic_error("wide initial domains empty");
  cycle.load(frames[2*p], data);
  for(int h = 2*p; h < hmax; ++h) {
    std::array<WideRow, 3*p> scratch;
    std::copy_n(rows.begin()+h-2*p, 2*p, scratch.begin());
    auto* t = scratch.data()+2*p;
    std::fill_n(t, p, std::numeric_limits<WideRow>::max());
    if(h == 19 || h == 27 || h == 35 || h == 50 || h == 62) {
      // Exercise a cut with all domains implicit, a mixture of stored
      // and implicit lists, and an ending with forced blank rows.
      typename Cycle::State restored;
      for(int j = 0; j < p-order.k; ++j) {
        const int slot = (h+j)%p;
        if(h == 35 && j%2)
          restored.lists[slot] = frames[h].lists[slot];
      }
      const auto free = h >= 50 ? hmax-2*p-h : SIZE_MAX;
      if(!cycle.restore(t, h%p, free, restored))
        throw std::logic_error("restoring wide domains failed");
      for(int j = 0; j < p-order.k; ++j) {
        const auto& list = *restored.lists[(h+j)%p];
        if(!std::binary_search(list.begin(), list.end(), rows[h+j]) ||
           (static_cast<unsigned>(j) >= free && list.size() != 1))
          throw std::logic_error("wrong restored wide domain");
      }
    }
    if(h == 27) {
      // Choose the last legal offset first. This opens gaps and
      // exercises the composed transfers with high row bits set.
      CutOrders cuts(order);
      std::array<typename Cycle::State, p> next;
      unsigned mask = 0;
      for(int i = 0; i < p; ++i) {
        const auto& parent = i ? next[i-1] : frames[h];
        const auto pick = std::bit_width(cuts.allowed(p, mask))-1;
        const auto& domain = *parent.lists[(h+pick)%p];
        if(!std::binary_search(domain.begin(), domain.end(), rows[h+pick]) ||
           !cuts.extend(cycle.table, t, h%p, mask, pick, rows[h+pick], parent, next[i]))
          throw std::logic_error("irregular wide replay failed");
        mask |= 1U << pick;
      }
      std::fill_n(t, p, std::numeric_limits<WideRow>::max());
    }
    const auto& list = *frames[h].lists[h%p];
    if(!std::binary_search(list.begin(), list.end(), rows[h]) ||
       cycle.table.evolve(t[-18], t[-9], rows[h]) != t[-7] ||
       !cycle.extend(t, h%p, SIZE_MAX, frames[h], frames[h+1], rows[h]))
      throw std::logic_error("wide replay failed at row " + std::to_string(h));
    if(h == 18 || h == 19 || h == 27) {
      // Defer the last propagation and restore from exactly the lists
      // the queue would retain, using a small omission threshold here.
      typename Cycle::State lazy, loaded;
      if(!cycle.extend(t, h%p, SIZE_MAX, frames[h], lazy, rows[h], nullptr, 16))
        throw std::logic_error("deferred wide extension failed");
      for(int j = 0; j < p; ++j)
        if(lazy.lists[j] && lazy.lists[j]->size() <= 16)
          loaded.lists[j] = lazy.lists[j];
      if(!cycle.restore(t+1, (h+1)%p, SIZE_MAX, loaded))
        throw std::logic_error("deferred support lost a physical continuation");
      for(int j = 1; j <= p-order.k; ++j) {
        const auto& v = *loaded.lists[(h+j)%p];
        if(!std::binary_search(v.begin(), v.end(), rows[h+j]))
          throw std::logic_error("deferred support omitted a row");
      }
    }
  }
  // A full 16-bit row must be distinct from the old invalid sentinel.
  Projection<Words> all(RuleTable::parse("B3/S12"), EdgeMode::Background, bits);
  const WideRow full = (1U << bits)-1;
  if(all.evolve(0, full, 0) != full || all.evolve(0, 65535, 0) != 65535)
    throw std::logic_error("wide all-live sentinel collision");
}

// Place two copies of the independently verified four-column 4c/9
// ship five blank columns apart. Exercise the 13-bit transfers and
// check every retained domain, including the forced physical tail.
void four_ninths(LowerJoin mode) {
  constexpr Row active[] = {
    6,6,6,6,6,15,15,15,15,9,15,15,15,15,0,9,9,9,0,9,0,0,0,9,0,6,6,0,0,9,6,0,0,0,6
  };
  constexpr int p = 9, k = 4, height = 4*p + std::size(active);
  const Order order(Geometry::parse("4c9-f2b"));
  const auto rule = RuleTable::parse("B2k3aij5r/S1ce2aek3r4a");
  using Cycle = ProjectedCycle<128>;
  Cycle cycle(order, rule, EdgeMode::Background, 13, false, mode);
  std::array<Row, height+p> rows{};
  for(unsigned i = 0; i < std::size(active); ++i)
    rows[2*p+i] = active[i] | (active[i]<<9);
  std::array<Cycle::State, height+1> frames;
  Cycle::Payload start;
  if(!cycle.begin(rows.data()+2*p, start, SIZE_MAX))
    throw std::logic_error("4c/9 initial domains empty");
  cycle.load(frames[2*p], start);
  for(int h = 2*p; h < height; ++h) {
    for(int j = 0; j < p-k; ++j) {
      const auto& domain = *frames[h].lists[(h+j)%p];
      if(!std::binary_search(domain.begin(), domain.end(), rows[h+j]))
        throw std::logic_error("4c/9 lost a supported row");
    }
    auto* t = rows.data()+h;
    if(scalar(rule, EdgeMode::Background, 13, t[-2*p], t[-p], t[0]) != t[k-p] ||
       !cycle.extend(t, h%p, SIZE_MAX, frames[h], frames[h+1], rows[h]))
      throw std::logic_error("4c/9 replay failed at row " + std::to_string(h));
  }
}

unsigned paths(const CutOrders& cuts, int p, int mask) {
  unsigned count = 0;
  if(mask == (1<<p)-1)
    return 1;
  for(auto choices = cuts.allowed(p, mask); choices; choices &= choices-1)
    count += paths(cuts, p, mask | (choices & -choices));
  return count;
}

// Hold Z fixed. Enumerating the two unassigned bottom rows under
// V and Q determines Q, M, N, U and Y by physical evolution. Compare
// those witnesses to the delayed filter for arbitrary candidate lists.
void delayed_join(const Order& order, const RuleTable& rule, EdgeMode edge) {
  using Cycle = ProjectedCycle<1>;
  const Cycle cycle(order, rule, edge, 2, false, LowerJoin::Delayed);
  const int p = order.p, k = order.k;
  std::mt19937 rng(200*p+k);
  unsigned f[4][4][4];
  for(unsigned a = 0; a < 4; ++a)
    for(unsigned b = 0; b < 4; ++b)
      for(unsigned c = 0; c < 4; ++c)
        f[a][b][c] = scalar(rule, edge, 2, a, b, c);

  std::array<Row, 3*Order::max_period> path{};
  auto* t = path.data()+2*p;
  unsigned accepts = 0, rejects = 0, reduced = 0;
  Cycle::State seed, ordinary, joined;
  Cycle::Payload data;
  for(int trial = 0; trial < 4096; ++trial) {
    for(int i = -2*p; i < 0; ++i)
      t[i] = rng()%4;
    const int root = trial%p;
    for(auto& list : data)
      list.clear();
    for(int i = 0; i < p-k; ++i) {
      auto& list = data[(root+i)%p];
      const unsigned mask = rng()%15+1;
      for(Row x = 0; x < 4; ++x)
        if(mask & (1U<<x))
          list.push_back(x);
    }
    cycle.load(seed, data);
    const auto z = data[root].front();
    // With 4p free rows every local ending class is unrestricted,
    // but the optional join is off. Both calls share the same seed.
    const bool before = cycle.extend(t, root, 4*p, seed, ordinary, z);
    const bool after = cycle.extend(t, root, SIZE_MAX, seed, joined, z);
    if(!before) {
      if(after)
        throw std::logic_error("delayed join enabled a rejected choice");
      continue;
    }
    auto mask = [&](const Cycle::State& at, int j) {
      unsigned r = 0;
      for(auto x : *at.lists[(root+j)%p])
        r |= 1U<<x;
      return r;
    };
    const auto ms = mask(ordinary, k), ys = mask(ordinary, 3*k-p);
    unsigned supported_m = 0, supported_y = 0;
    for(auto v : *ordinary.lists[(root+p-k)%p])
      for(unsigned a = 0; a < 4; ++a) {
        const auto q = f[t[-k]][v][a];
        if(q >= 4) continue;
        const auto m = f[t[-p]][z][q];
        if(m >= 4 || !(ms & (1U<<m))) continue;
        for(unsigned b = 0; b < 4; ++b) {
          const auto n = f[z][q][b];
          if(n >= 4) continue;
          const auto u = f[t[k-p]][m][n];
          if(u >= 4) continue;
          const auto y = f[t[2*k-2*p]][t[2*k-p]][u];
          if(y >= 4 || !(ys & (1U<<y))) continue;
          supported_m |= 1U<<m;
          supported_y |= 1U<<y;
        }
      }
    if(!supported_m)
      ++rejects;
    if(after && ((mask(joined, k) & ~supported_m) || (mask(joined, 3*k-p) & ~supported_y)))
      throw std::logic_error("delayed join retained an unsupported row");
    // Further propagation can only start if Y shrank. Otherwise
    // the entire local answer must match, including all M witnesses.
    if(supported_y == ys) {
      if(!after || mask(joined,k) != supported_m || mask(joined,3*k-p) != supported_y)
        throw std::logic_error("delayed join lost a witness");
      ++accepts;
    }
    reduced += after && (supported_m != ms || supported_y != ys);
  }
  if(!accepts || !rejects || !reduced)
    throw std::logic_error("insufficient delayed join coverage");
}

// Exercise lazy relation words, including a partial last word, subsets
// that first hit in different words, and key changes at reused addresses.
void repeated_links(const RuleTable& rule) {
  Projection<1024> table(rule, EdgeMode::Odd, 16, true);
  using List = std::vector<WideRow>;
  List base, dest;
  for(unsigned i = 0; i < 257; ++i)
    base.push_back(255*i);
  for(unsigned i = 0; i < 161; ++i)
    dest.push_back(i*9);
  WideSupport cache;
  auto exercise = [&](WideSupport::Link link) {
    List kept;
    if(cache.filter(table, link, base, base, dest, kept) || !kept.empty())
      throw std::logic_error("unexpected relation reuse");
    for(unsigned offset : {0, 176, 67, 13, 2}) {
      List xs(base.begin()+offset, base.begin()+offset+81);
      if(offset == 2)
        for(unsigned i = 0; i < xs.size(); ++i)
          xs[i] = base[3*i];
      List expected;
      for(auto y : dest)
        if(std::ranges::any_of(xs, [&](auto x) {
          return link.project ? table.through(link.mid, x, link.a, link.b, y, link.end)
                              : table.direct(link.mid, x, y, link.end);
        }))
          expected.push_back(y);
      kept.clear();
      if(!cache.filter(table, link, base, xs, dest, kept) || kept != expected)
        throw std::logic_error("cached relation disagrees with row checks");
    }
    List outside(base);
    outside[1] = 1;
    kept.clear();
    if(cache.filter(table, link, base, outside, dest, kept) || !kept.empty())
      throw std::logic_error("cached relation used for a non-subset");
  };
  exercise({0, 0, 0, 0, false});
  exercise({1, 0, 0, 0, false});
  exercise({1, 0, 0, 0, true});
  exercise({1, 57, 0, 0, true});
  exercise({1, 57, 66, 0, true});
  exercise({1, 57, 66, 2, true});
  base[1] = 2;
  exercise({1, 57, 66, 2, true});
  dest[1] = 5;
  exercise({1, 57, 66, 2, true});
}

// In this 3c/9 trajectory each physical tile consists of three equal
// rows of a c/3 ship. The jump at the end of each group of phases
// changes. Check the wide representation at every intervening cut.
void tied() {
  using Cycle = ProjectedCycle<1024>;
  const Order order(Geometry::parse("3c9-f2b"));
  Cycle cycle(order, RuleTable::parse("B24/S024"), EdgeMode::Background, 16, true);
  constexpr WideRow active[] = {2,2,5,0,2,2,7,2,0,0,5,0,0,0,2,2,0,0,7,2,2,2};
  constexpr int p = 9, end = 2*p + 3*std::size(active);
  std::array<WideRow, end+2*p> rows{};
  for(unsigned i = 0; i < std::size(active); ++i)
    std::fill_n(rows.begin()+2*p+3*i, 3, active[i] << 13);
  Cycle::Payload data;
  if(!cycle.begin(rows.data()+2*p, data, end-2*p))
    throw std::logic_error("empty initial tied domains");
  std::array<Cycle::State, end+1> frames;
  cycle.load(frames[2*p], data);
  for(int h = 2*p; h < end; ++h) {
    auto* t = rows.data()+h;
    Cycle::State restored;
    if(!cycle.restore(t, h%p, end-h, restored))
      throw std::logic_error("could not recover tied domains");
    for(int j = 0; j < p; ++j) {
      const int slot = (h+j)%p;
      for(const auto* list : {restored.lists[slot], frames[h].lists[slot]}) {
        if(bool(list) != (j+order.jump[slot] < p) ||
           (list && !std::binary_search(list->begin(), list->end(), t[j])))
          throw std::logic_error("incorrect list for tied phase");
      }
    }
    const auto expected = t[0];
    if(cycle.table.evolve(t[-2*p], t[-p], expected) != t[order.jump[h%p]-p] ||
       !cycle.extend(t, h%p, end-h, frames[h], frames[h+1], expected))
      throw std::logic_error("tied wide replay failed");
  }
}

void bands(const Order& order, const RuleTable& rule, EdgeMode edge) {
  const int p = order.p, k = order.k;
  Projection<1> table(rule, edge, 2);
  std::mt19937 rng(400*p+k);
  using X = std::array<Row, Order::max_period>;
  std::array<Row, 4*Order::max_period> path{};
  auto* t = path.data()+2*p;
  unsigned positive = 0;
  for(int trial = 0; trial < 12; ++trial) {
    for(int i = -2*p; i < 0; ++i)
      t[i] = trial < 2 ? 0 : rng()%4;
    const int root = trial%p;
    std::array<std::vector<Row>, Order::max_period> data;
    std::array<const std::vector<Row>*, Order::max_period> lists{};
    for(int i = 0; i < p-k; ++i) {
      for(Row x = 0; x < 4; ++x)
        if(table.evolve(t[i-2*p], t[i-p], x) == t[i-p+k] && (trial != 1 || rng()%3))
          data[i].push_back(x);
      lists[(root+i)%p] = &data[i];
    }
    // First enumerate complete X rows directly in chronological order.
    // For each X keep the first actual U satisfying every equation.
    std::set<X> expected, found;
    auto read = [&]() {
      X x{};
      std::copy_n(t, p, x.data());
      return x;
    };
    auto enumerate = [&](auto&& self, int i) -> bool {
      if(i == 2*p)
        return true;
      for(Row x = 0; x < 4; ++x) {
        if(i < p-k && !std::binary_search(data[i].begin(), data[i].end(), x))
          continue;
        t[i] = x;
        if(table.evolve(t[i-2*p], t[i-p], x) != t[i-p+k])
          continue;
        if(self(self, i+1)) {
          if(i >= p)
            return true;
          expected.insert(read());
        }
      }
      return false;
    };
    enumerate(enumerate, 0);
    BandCycle graph;
    if(!graph.build(table, t, lists, root, p, k))
      throw std::logic_error("tiny band overflow");
    std::fill_n(t, p, invalid);
    graph.each(t, [&]() {
      if(!found.insert(read()).second)
        throw std::logic_error("duplicate cycle");
      return false;
    });
    if(found != expected || graph.empty() != found.empty())
      throw std::logic_error("two-period support does not match direct row enumeration");
    positive += found.size();
  }
  if(positive < 2)
    throw std::logic_error("no nontrivial cycles in test");
}
} // namespace

int main() {
  for(auto [token, expected] : {std::pair{"2c5-f2b", 8U}, {"3c7-f2b", 124U}, {"3c8-f2b", 414U},
                                {"c9-f2b", 1U}, {"2c9-f2b", 124U}, {"4c9-f2b", 3276U}}) {
    const Order order(Geometry::parse(token));
    if(paths(CutOrders(order), order.p, 0) != expected)
      throw std::logic_error("unexpected number of row orders");
  }
  const auto common = RuleTable::parse("B36/S245");
  const auto other = RuleTable::parse("B2e3ai4r5i/S2ace3ejnq4ij");
  repeated_links(common);
  for(auto token : {"c3-f2b", "c4-f2b", "c5-f2b", "2c5-f2b", "c6-f2b",
                    "c7-f2b", "2c7-f2b", "3c7-f2b", "c8-f2b", "3c8-f2b",
                    "c9-f2b", "2c9-f2b", "4c9-f2b"}) {
    const Order order(Geometry::parse(token));
    bands(order, common, EdgeMode::Odd);
    bands(order, other, EdgeMode::Even);
    if(2*order.k < order.p && order.p < 3*order.k) {
      weights(order, common, EdgeMode::Odd);
      weights(order, other, EdgeMode::Even);
      weights(order, common, EdgeMode::Background);
      delayed_join(order, common, EdgeMode::Odd);
      delayed_join(order, other, EdgeMode::Even);
    }
  }
  check<1>(common, EdgeMode::Odd, 5, 128);
  check<2>(common, EdgeMode::Even, 7, 128);
  check<4>(other, EdgeMode::Background, 8, 128);
  check<8>(common, EdgeMode::Odd, 9, 256);
  check<16>(common, EdgeMode::Even, 10, 256);
  check<16>(common, EdgeMode::Odd, 10, 128);
  check<16>(other, EdgeMode::Background, 10, 128);
  check<16>(other, EdgeMode::Even, 10, 256);
  check<32>(common, EdgeMode::Background, 11, 128);
  check<64>(common, EdgeMode::Even, 12, 128);
  check<128>(common, EdgeMode::Odd, 13, 32);
  check<256>(other, EdgeMode::Background, 14, 24);
  check<512>(common, EdgeMode::Odd, 15, 32);
  check<1024>(common, EdgeMode::Odd, 16, 24);
  check<2048>(other, EdgeMode::Even, 17, 12);
  check<4096>(common, EdgeMode::Background, 18, 10);
  check<8192>(other, EdgeMode::Odd, 19, 8);
  check<16384>(common, EdgeMode::Even, 20, 6);
  replay<1024>(16);
  replay<16384>(20);
  four_ninths(LowerJoin::Scaled);
  four_ninths(LowerJoin::Delayed);
  tied();
  std::cout << "Frontier transfers and legal orders passed\n";
}
