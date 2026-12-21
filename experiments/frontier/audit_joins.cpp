// Instrument narrow full-join reuse or the cost of individual automatic
// probes. Input comes from replay_families.py --export.
#include "rlife/row_support.hpp"
#include <fstream>
#include <iostream>
#include <map>
#include <unordered_map>

namespace {
using namespace rlife::llsss;
using rows::Row;
using Cycle = rows::ProjectedCycle<16>;
using List = std::vector<Row>;
using Count = std::uint64_t;
constexpr int p = 8, k = 3, max_depth = 56;

// Node identifiers at the query's parent and at three ancestors.
// An exact input match also requires equal depth in the same replay.
using Context = std::array<Count, 4>;
struct Entry {
  Count id;
  Context last;
};

template <class Map> struct Requests {
  Map dictionary;
  std::array<Count, 5> repeats{};
  Count request(const typename Map::key_type& key, const Context& here) {
    auto [it, inserted] = dictionary.try_emplace(key, Entry{dictionary.size(), here});
    auto& e = it->second;
    if(!inserted) {
      unsigned level = 0;
      while(level < here.size() && e.last[level] != here[level])
        ++level;
      ++repeats[level];
      e.last = here;
    }
    return e.id;
  }
  void write() const {
    std::cout << ',' << dictionary.size();
    for(auto n : repeats)
      std::cout << ',' << n;
  }
};

struct Census {
  Requests<std::map<List, Entry>> v;
  Requests<std::unordered_map<Count, Entry>> q, u;
  Count local_v = 0;
};

// This is the Links interface used by ProjectedCycle::condition.
// lookup always declines to substitute a cached answer. collect performs
// the usual existential test while observing the inputs to materialize.
struct Audit {
  Census& counts;
  Context where;
  const Row* t;
  const Cycle::State& state;
  int root, depth;
  std::array<Count, 64> ids{};
  bool full_q = false;
  void begin(std::size_t product) { full_q = product <= 128; }
  bool collecting() const { return true; }

  bool lookup(Row prior_z, Row z, Row m, List&) {
    const auto& zs = *state.lists[(root+2)%p];
    const auto i = std::lower_bound(zs.begin(), zs.end(), z) - zs.begin();
    if(i >= 64 || i == std::ssize(zs) || zs[i] != z || prior_z != t[-1])
      throw std::logic_error("unexpected predecessor domain");
    // Look at actual V computations, excluding hits of the existing
    // parent cache. Intern the entire sorted W list and all fixed rows.
    if(!(state.predecessors.ready & (Count{1} << i))) {
      const auto& ws = *state.lists[(root+4)%p];
      List key{static_cast<Row>(depth), t[-4], t[-9], t[-1], z};
      key.insert(key.end(), ws.begin(), ws.end());
      ids[i] = counts.v.request(key, where);
    } else {
      ++counts.local_v;
    }
    // The V key already includes prior_z and z. Include the type of
    // request, since an existential answer cannot replace a complete Q.
    const auto key = (ids[i] << 21) | (Count{t[-6]} << 11) | (Count{m} << 1) | full_q;
    counts.q.request(key, where);
    return false;
  }

  template <class Table>
  bool collect(const Table& table, Row z, Row m, Row top_m, Row top_x, Row x,
               const List& qs, const List& ys) {
    for(Row y : ys) {
      Count key = depth;
      for(Row r : {top_m, m, top_x, x, y})
        key = (key << 10) | r;
      counts.u.request(key, where);
      bool hit = false;
      table.materialize(top_m, {&m, 1}, top_x, x, y, [&](Row u) {
        if(!hit)
          hit = std::ranges::any_of(qs, [&](Row q) { return table.through(z, q, top_m, m, u); });
      });
      if(hit)
        return true;
    }
    return false;
  }
};

struct Replay {
  const Cycle& cycle;
  std::array<Row, 2*p+max_depth> path{};
  std::array<Cycle::State, max_depth+1> states;
  Cycle::Payload domains;
  List proof;
  int height = 0;
  std::array<Count, max_depth> nodes{};
  Count visits = 0, choices = 0, probes = 0, generated = 0, kept = 0, capped = 0;
  int budget = 0;
  Census counts;

  const int part, record, step, horizon;
  std::ostream* trace;
  const bool following;
  Replay(const Cycle& c, int section, int id, std::ostream* output, bool next)
      : cycle(c), part(section), record(id), step(output ? 8 : 16),
        horizon(step+(next ? 40 : 16)), trace(output), following(next) {}

  bool walk(int d, int zeros, bool matching) {
    nodes[d] = ++visits;
    auto& at = states[d];
    auto& child = states[d+1];
    const int root = (height+d)%p;
    auto* t = path.data()+2*p+d;
    if(!following && d+1 < (d < step ? step : horizon))
      cycle.prioritize(at, root, height+d, SIZE_MAX, zeros);
    if(at.offset)
      throw std::logic_error("audit requires a chronological sample");
    Audit audit{counts, {nodes[d], nodes[std::max(0,d-k)], nodes[std::max(0,d-p)],
                         nodes[std::max(0,d-2*p)]}, t, at, root, d};
    matching &= d < std::ssize(proof);
    const Row lower = matching ? proof[d] : 0;
    for(const Row x : *at.lists[root]) {
      if(x < lower)
        continue;
      if(d >= step) {
        if(!budget--) {
          ++capped;
          return true;
        }
        ++probes;
      }
      ++choices;
      const bool ok = (trace || following) ? cycle.extend(t, root, SIZE_MAX, at, child, x)
                                           : cycle.extend(t, root, SIZE_MAX, at, child, x, &audit);
      if(!ok)
        continue;
      const int blank = x ? 0 : zeros+1;
      if(blank == 2*p)
        throw std::logic_error("audit sample contains a completion");
      if(d+1 == horizon)
        return true;
      const bool match = matching && x == lower;
      if(d+1 == step) {
        ++generated;
        budget = 8192;
        const auto before = probes;
        const bool survives = walk(d+1, blank, match);
        if(survives)
          ++kept;
        if(trace) {
          *trace << part << ' ' << record;
          for(int j = 0; j < step; ++j)
            *trace << ' ' << path[2*p+j];
          *trace << ' ' << probes-before << ' ' << survives << '\n';
        }
      } else if(walk(d+1, blank, match)) {
        return true;
      }
    }
    return false;
  }

  void run() {
    std::cin >> height;
    if(height < 3*p)
      throw std::invalid_argument("need an interior search cut");
    auto read = [](Row& row) {
      if(!(std::cin >> row) || row >= 1024)
        throw std::invalid_argument("invalid ten-bit row");
    };
    for(int i = 0; i < 2*p; ++i)
      read(path[i]);
    auto list = [&](List& v) {
      unsigned n;
      if(!(std::cin >> n) || n > 1024)
        throw std::invalid_argument("invalid list size");
      v.resize(n);
      for(auto& row : v)
        read(row);
    };
    list(proof);
    for(int i = 0; i < p-k; ++i) {
      auto& v = domains[(height+i)%p];
      list(v);
      if(v.empty() || !std::ranges::is_sorted(v))
        throw std::invalid_argument("invalid domain");
    }
    cycle.load(states[0], domains);
    int zeros = 0;
    while(zeros < 2*p && !path[2*p-1-zeros])
      ++zeros;
    walk(0, zeros, true);
    std::cout << choices << ',' << probes << ',' << generated << ',' << kept << ',' << capped;
    if(!trace && !following) {
      std::cout << ',' << counts.local_v;
      counts.v.write();
      counts.q.write();
      counts.u.write();
    }
    std::cout << '\n';
  }
};
} // namespace

int main(int argc, char** argv) {
  std::ofstream trace;
  const bool next = argc == 2 && std::string_view(argv[1]) == "--next";
  if(argc == 3 && std::string_view(argv[1]) == "--trace")
    trace.open(argv[2]);
  if(argc != 1 && !trace.is_open() && !next)
    throw std::invalid_argument("audit_joins [--trace FILE | --next]");
  const rows::Order order(Geometry::parse("3c8-f2b"));
  const auto rule = RuleTable::parse("B36/S245");
  const Cycle cycle(order, rule, EdgeMode::Even, 10, false,
                    trace.is_open() || next ? rows::LowerJoin::Scaled : rows::LowerJoin::Standard);
  std::cout << "part,record,choices,probes,generated,out,capped";
  if(!trace.is_open() && !next) {
    std::cout << ",v_cached";
    for(auto symbol : {"v", "q", "u"})
      for(auto kind : {"first", "parent", "three", "eight", "sixteen", "far"})
        std::cout << ',' << symbol << '_' << kind;
  }
  std::cout << '\n';
  int part, record;
  while(std::cin >> part >> record) {
    std::cout << part << ',' << record << ',';
    Replay(cycle, part, record, trace.is_open() ? &trace : nullptr, next).run();
  }
  if(!std::cin.eof())
    throw std::invalid_argument("failed to read replay inputs");
}
