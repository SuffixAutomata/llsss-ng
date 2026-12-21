// Replay the measured ships through every permitted order at a
// sequence of chronological cuts. Unassigned rows are poisoned so any
// accidental dependency on a not-yet-chosen value is visible under ASan.
#include "rlife/frontier_order.hpp"
#include "rlife/frontier_pairs.hpp"
#include "rlife/frontier_band.hpp"

#include <fstream>
#include <iostream>

using namespace rlife::llsss;
using rows::Row;

template<unsigned Words>
void check(const rows::Order& order, const RuleTable& rule, EdgeMode edge,
           unsigned bits, std::vector<Row>& path, int stride, unsigned expected, rows::LowerJoin join) {
  using Cycle = rows::ProjectedCycle<Words>;
  using State = typename Cycle::State;
  const int p = order.p, n = 2*p;
  Cycle cycle(order, rule, edge, bits, false, join);
  rows::CutOrders cuts(order);
  typename Cycle::Payload data;
  const auto stop = path.size() + n;
  path.resize(stop + n);
  std::vector<State> frames(path.size()+1);
  if(!cycle.begin(path.data()+n, data, SIZE_MAX))
    throw std::logic_error("initial domains empty");
  cycle.load(frames[n], data);
  std::array<State, 1+rows::Order::max_period> stack;
  std::vector<rows::LowerRows> links(stop);
  std::array<Row, 3*rows::Order::max_period> work;
  std::uint64_t orders = 0, choices = 0, reused = 0, complete = 0;
  std::uint64_t bands = 0, overflows = 0;
  const auto k = order.k;
  for(std::size_t h = n; h < stop; ++h) {
    auto at = path.data()+h;
    if(h + p <= stop) {
      rows::BandCycle graph;
      if(graph.build(cycle.table, at, frames[h].lists, h%p, p, k)) {
        auto* x = work.data()+n;
        std::copy_n(at-n, n, work.begin());
        std::fill_n(x, p, rows::invalid);
        if(!graph.each(x, [&]() { return std::equal(at, at+p, x); }))
          throw std::logic_error("missing two-period path at " + std::to_string(h));
        using Step = rows::BandCycle::Step;
        if(!graph.each(x, [&](int j, bool first) {
          return cycle.period_edge(x, h%p, j, first, stack[1]) ? Step::Continue : Step::Skip;
        }, [&](int last) {
          return std::equal(at, at+p, x) && cycle.finish_period(at, h%p, last, stack[1], stack[0]);
        }))
          throw std::logic_error("failed period transfer at " + std::to_string(h));
        for(int j = 0; j < p-k; ++j) {
          const auto& list = *stack[0].lists[(h+j)%p];
          if(!std::binary_search(list.begin(), list.end(), at[p+j]))
            throw std::logic_error("bad lower domain at " + std::to_string(h));
        }
        ++bands;
      } else {
        ++overflows;
      }
    }
    if(stride && h + p <= stop && (h-n)%stride == 0) {
      auto* t = work.data()+n;
      std::copy_n(at-n, n, work.begin());
      std::fill_n(t, p, rows::invalid);
      auto visit = [&](auto&& self, int mask, const State& state, int i) -> unsigned {
        for(int b = 0; b < p; ++b) {
          const int r = b + (((mask>>b)&1) ? p : 0);
          const auto* list = state.lists[(h+b)%p];
          if(list && !std::binary_search(list->begin(), list->end(), at[r]))
            throw std::logic_error("witness lost at depth " + std::to_string(h) + ", mask " + std::to_string(mask));
        }
        if(i == p)
          return 1;
        unsigned count = 0;
        for(auto m = cuts.allowed(p, mask); m; m &= m-1) {
          const int pick = std::countr_zero(m);
          if(!state.lists[(h+pick)%p] ||
             !cuts.extend(cycle.table, t, h%p, mask, pick, at[pick], state, stack[i+1]))
            throw std::logic_error("choice rejected at depth " + std::to_string(h) + ", mask " + std::to_string(mask));
          ++choices;
          count += self(self, mask | (1<<pick), stack[i+1], i+1);
          t[pick] = rows::invalid;
        }
        return count;
      };
      const auto count = visit(visit, 0, frames[h], 0);
      if(count != expected)
        throw std::logic_error("incorrect number of viable orders: " + std::to_string(count));
      orders += count;
    }
    for(int j = 0; j < p-k; ++j) {
      const auto& list = *frames[h].lists[(h+j)%p];
      if(!std::binary_search(list.begin(), list.end(), at[j]))
        throw std::logic_error("missing row at " + std::to_string(h) + " offset " + std::to_string(j));
    }
    rows::PairTransfer transfer{&links[h-k], links[h], 128, reused};
    const bool carry = p < 3*k && join == rows::LowerJoin::Standard;
    const bool ok = carry ? cycle.extend(at, h%p, SIZE_MAX, frames[h], frames[h+1], *at, &transfer)
                          : cycle.extend(at, h%p, SIZE_MAX, frames[h], frames[h+1], *at);
    if(!ok)
      throw std::logic_error("reference replay failed");
    if(links[h].complete) {
      ++complete;
      if(!std::ranges::any_of(links[h].entries, [&](auto e) {
        return e.z == at[p-2*k] && e.m == at[p-k] && e.u == at[p] && e.n == at[2*p-k];
      }))
        throw std::logic_error("missing lower row at " + std::to_string(h));
    }
  }
  std::cout << order.k << "c/" << p << " orders=" << orders << " choices=" << choices
            << " tables=" << complete << " reused=" << reused << " bands=" << bands
            << " overflows=" << overflows << '\n' << std::flush;
}

int main(int argc, char** argv) {
  if(argc < 2)
    throw std::invalid_argument("verify_orders [--pairs-only] [--delayed] SHIP.rows ...");
  int stride = 1;
  auto join = rows::LowerJoin::Standard;
  for(int i = 1; i < argc; ++i) {
    if(std::string_view(argv[i]) == "--delayed") {
      join = rows::LowerJoin::Delayed;
      continue;
    }
    if(std::string_view(argv[i]) == "--pairs-only") {
      stride = 0;
      continue;
    }
    std::ifstream in(argv[i]);
    int k, p, bits;
    std::string name, sym;
    if(!(in >> name >> k >> p >> sym >> bits))
      throw std::invalid_argument("missing rows file or header");
    const rows::Order order(Geometry::parse(std::to_string(k)+"c"+std::to_string(p)+"-f2b"));
    const auto rule = RuleTable::parse(name);
    const auto edge = sym == "even" ? EdgeMode::Even : EdgeMode::Odd;
    std::vector<Row> path(2*p);
    for(Row x; in >> x;) path.push_back(x);
    if(!in.eof() || bits < 1 || bits > 15 || path.size() <= 2U*p || *std::max_element(path.begin(), path.end()) >= (1U<<bits))
      throw std::invalid_argument("invalid sequence");
    if(bits == 10 && k == 2 && p == 5)
      check<16>(order, rule, edge, bits, path, stride, 8, join);
    else if(bits == 10 && k == 3 && p == 8)
      check<16>(order, rule, edge, bits, path, stride, 414, join);
    else if(bits == 15 && k == 3 && p == 7)
      check<512>(order, rule, edge, bits, path, stride, 124, join);
    else if(bits == 4 && k == 2 && p == 9)
      check<1>(order, rule, edge, bits, path, stride, 124, join);
    else
      throw std::invalid_argument("unsupported test case");
  }
}
