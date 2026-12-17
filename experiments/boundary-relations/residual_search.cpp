// Exact rolling search using a queue of suffix languages. The key of
// a search state is (first pair of 2p-row columns, right language ID).
// An image of one state takes at most eight new states, however many
// rectangles it represents. No full-depth histories are in the key.
#include "boundary_relation.hpp"
#include "strip_tables.hpp"
#include "geometry_render.hpp"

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
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
using namespace rlife::llsss;
using Id = std::uint32_t;
using Word = std::uint64_t;
using Byte = std::uint8_t;
using Ids = std::vector<Id>;
constexpr Id unknown = ~Id{0};
struct Cap {};

struct Residual {
  Id label; // last 2p pairs in the two columns, newest in low bits
  Word paths;
  bool blank; // the all-zero suffix is a member
  Ids children; // sorted set of IDs in the next layer
  std::array<Id, 4> image{unknown, unknown, unknown, unknown};
};

struct Layer {
  // ID zero represents the empty language.
  std::vector<Residual> nodes{{0, 0, false, {}}};
  std::unordered_multimap<Word, Id> index;
};

struct State {
  Id head, tail, parent;
};

template <unsigned K> class Search {
  const Geometry g;
  const EdgeMode left, right;
  const unsigned width, depth;
  const Id cap, mask;
  const bool deterministic, flipped, subtract;
  GeometryAcceptance ca;
  std::vector<Layer> levels;
  std::unordered_set<Word> seen;
  std::unordered_map<Word, Id> reached;
  Word paths = 0, products = 0;
  std::vector<State> queue;
  Word nodes = 0, arcs = 0, computed = 0, reused = 0, repeated = 0;

  static Word sat_add(Word a, Word b) {
    return b > ~a ? ~Word{0} : a + b;
  }

  static Word mix(Word x) {
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
  }

  Id shift(Id label, Id pair) const { return ((label << 2) | pair) & mask; }

  using Relation = BoundaryRelation<K>;
  using Domain = typename Relation::State;
  using Edges = typename Relation::Edges;
  Relation plan;
  std::array<Domain, 4> select{};
  std::optional<experiment::StripTables> strips;
  struct Key {
    Id id;
    Domain domain;
    bool operator==(const Key&) const = default;
  };
  struct Hash {
    Word operator()(const Key& x) const { return mix(x.id ^ mix(x.domain)); }
  };
  std::vector<std::unordered_map<Key, Id, Hash>> memo;

  Edges transition(Id a, Id b) const {
    std::array<Byte, 16> path;
    for(unsigned i = depth; i; --i, a >>= 2, b >>= 2)
      path[i - 1] = geometry_pair_triple_order[((a & 3) << 1) | (b & 1)];
    return plan.mask(ca.interior_mask(path.data(), depth), path.data() + depth);
  }

  Domain boundary(Id label, EdgeMode mode, Side side) const {
    if(mode == EdgeMode::Background)
      return 1;
    std::array<Byte, 16> path;
    for(unsigned i = depth; i; --i, label >>= 2)
      path[i - 1] = label & 3;
    return plan.end_mask(mode, side, path.data() + depth);
  }

  // Union every choice of A that leads to the same possible BC.
  static Domain project(const Edges& edges, Domain source) {
    Domain dest = 0;
    for(unsigned a = 0; a < Relation::radix; ++a)
      dest |= edges.bits[a] & Relation::spread(source, a);
    return dest;
  }

  // Only the first row is recovered from a transition. Any valid
  // preimage in the parent can be substituted at the rolling cut.
  bool step_allowed(Id a, Id b, Id x) const {
    const auto edges = transition(a, b);
    return project(edges, select[x >> 1]) & select[x & 3];
  }


  bool permitted(unsigned i, Id label, Id pair) const {
    if(!strips)
      return true;
    if(flipped) {
      auto swap = [](Id x) { return ((x & 0x55555555U) << 1) | ((x >> 1) & 0x55555555U); };
      i = width - 2 - i;
      label = swap(label);
      pair = swap(pair);
    }
    return strips->arcs[i][label] & (1U << pair);
  }

  // A union of children with identical labels can itself be represented
  // by a node with the same label and the union of their outgoing sets.
  // Recursing gives canonical deterministic languages, at a possible
  // cost in intermediate nodes. The default just drops exact duplicates.
  void normalize(unsigned i, Ids& ids) {
    if(ids.size() < 2)
      return;
    if(!deterministic) {
      std::sort(ids.begin(), ids.end());
      ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
      return;
    }
    auto& layer = levels[i].nodes;
    std::sort(ids.begin(), ids.end(), [&](Id x, Id y) {
      return layer[x].label != layer[y].label ? layer[x].label < layer[y].label : x < y;
    });
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    std::size_t used = 0;
    for(std::size_t j = 0; j < ids.size();) {
      const auto start = j;
      const Id label = layer[ids[j++]].label;
      while(j < ids.size() && layer[ids[j]].label == label)
        ++j;
      if(j == start + 1) {
        ids[used++] = ids[start];
      } else {
        Ids all;
        for(auto l = start; l < j; ++l) {
          const auto& part = layer[ids[l]].children;
          if(all.size() + part.size() > cap)
            throw Cap{};
          all.insert(all.end(), part.begin(), part.end());
        }
        ids[used++] = intern(i, label, std::move(all));
      }
    }
    ids.resize(used);
  }

  Id intern(unsigned i, Id label, Ids ids) {
    auto& layer = levels[i];
    const bool last = i + 1 == levels.size();
    if(ids.empty() && !last)
      return 0;
    normalize(i + 1, ids);
    Word key = mix(label);
    bool blank = last;
    Word count = last;
    for(auto v : ids) {
      key = mix(key + 0x9e3779b97f4a7c15ULL + v);
      const auto& child = levels[i + 1].nodes[v];
      count = sat_add(count, child.paths);
      blank |= child.blank;
    }
    const auto [first, end] = layer.index.equal_range(key);
    for(auto it = first; it != end; ++it) {
      const auto& x = layer.nodes[it->second];
      if(label == x.label && ids == x.children)
        return it->second;
    }
    if(nodes >= cap || arcs + ids.size() > 8ULL * cap)
      throw Cap{};
    const Id id = layer.nodes.size();
    ++nodes;
    arcs += ids.size();
    layer.nodes.push_back({label, count, !label && blank, std::move(ids)});
    layer.index.emplace(key, id);
    return id;
  }

  // Condition the image of this whole right language on just the new
  // pair AB. The residual IDs are immutable, so the memo is independent
  // of the depth at which this subproblem was first encountered.
  // The domain holds one or more adjacent K-row column assignments.
  // Everyone in the set has the same oldest pair (the actual next
  // row). The rest witnesses a lookahead and is forgotten in the output.
  Id image(unsigned i, Id id, Domain domain, bool need_live) {
    auto& layer = levels[i].nodes;
    const auto pair = Relation::pair(std::countr_zero(domain), 0);
    need_live &= pair == 0;
    const Id label = layer[id].label;
    if(!permitted(i, label, pair))
      return 0;
    if(!need_live) {
      if constexpr(K == 1) {
        if(layer[id].image[pair] != unknown) {
          ++reused;
          return layer[id].image[pair];
        }
      } else {
        const auto& cache = memo[i];
        if(auto it = cache.find({id, domain}); it != cache.end()) {
          ++reused;
          return it->second;
        }
      }
    }
    if(++computed > 12ULL * cap)
      throw Cap{};
    Id result = 0;
    if(i + 1 == levels.size()) {
      if(!need_live && (domain & boundary(label, right, Side::Right)))
        result = intern(i, shift(label, pair), {});
    } else {
      Ids next;
      for(auto v : layer[id].children) {
        const auto other = levels[i + 1].nodes[v].label;
        const auto choices = project(transition(label, other), domain);
        // Overlap fixes B. Split only on the new bit of C.
        for(unsigned c = 0; c < 2; ++c) {
          const Domain bc = choices & select[2 * (pair & 1) + c];
          if(bc)
            if(const auto child = image(i + 1, v, bc, need_live))
              next.push_back(child);
        }
      }
      result = intern(i, shift(label, pair), std::move(next));
    }
    if(!need_live) {
      if constexpr(K == 1)
        layer[id].image[pair] = result;
      else
        memo[i].emplace(Key{id, domain}, result);
    }
    return result;
  }

  // Keep a predecessor per queue entry. At reconstruction the *whole*
  // desired next word is known. Find a path in the old residual whose
  // shift and local equations realize that specific word. A vertex
  // tested unsuccessfully can be skipped on every other incoming edge.
  void recover(const State& parent, Ids& target) const {
    Ids before(width - 1);
    before[0] = parent.head;
    if(shift(parent.head, target[0] & 3) != target[0])
      throw std::logic_error("wrong head shift");
    std::unordered_set<Word> failed;
    auto follow = [&](auto& self, unsigned i, Id v) -> bool {
      const auto& node = levels[i].nodes[v];
      const Word key = (Word{i} << 32) | v;
      if(shift(node.label, target[i] & 3) != target[i] || failed.contains(key))
        return false;
      before[i] = node.label;
      if(i + 1 == levels.size())
        return (boundary(node.label, right, Side::Right) & select[target[i] & 3]) != 0;
      const Id triple = ((target[i] & 3) << 1) | (target[i + 1] & 1);
      for(auto j : node.children)
        if(step_allowed(node.label, levels[i + 1].nodes[j].label, triple) && self(self, i + 1, j))
          return true;
      failed.insert(key);
      return false;
    };
    const auto triple = ((target[0] & 3) << 1) | (target[1] & 1);
    if(!step_allowed(before[0], levels[1].nodes[parent.tail].label, triple) ||
       !(boundary(before[0], left, Side::Left) & select[triple >> 1]) || !follow(follow, 1, parent.tail))
      throw std::logic_error("could not recover predecessor word");
    target.swap(before);
  }

  void output(Id current, unsigned h) const {
    Board rows(h, std::vector<Byte>(width));
    Ids target(width - 1, 0);
    for(unsigned j = h; j > depth; --j) {
      for(unsigned k = 0; k < target.size(); ++k) {
        const auto pair = target[k] & 3;
        if(k && rows[j - 1][k] != (pair >> 1))
          throw std::logic_error("inconsistent recovered word");
        rows[j - 1][k] = pair >> 1;
        rows[j - 1][k + 1] = pair & 1;
      }
      recover(queue.at(current), target);
      current = queue[current].parent;
    }
    if(current != unknown || std::ranges::any_of(target, [](Id x) { return x; }) ||
       std::ranges::none_of(rows[depth], [](Byte b) { return b; }))
      throw std::logic_error("invalid initial condition");
    if(flipped)
      for(auto& row : rows)
        std::reverse(row.begin(), row.end());
    const auto montage = render_phase_montage(g, rows, flipped ? right : left, EdgeMode::Background);
    std::cout << "completion " << h << '\n';
    for(const auto& row : montage) {
      for(auto bit : row)
        std::cout << (bit ? '#' : '.');
      std::cout << '\n';
    }
  }

  // On deterministic nodes, compute (new - old, new union old) in
  // one sorted walk. The caller only compares equal first symbols.
  // Both arguments are IDs in level i. No references into level i
  // survive an allocation at that level.
  struct Change {
    Id fresh, reached;
  };
  std::vector<std::unordered_map<Word, Change>> changes;

  Change update(unsigned i, Id word, Id old) {
    if(!old)
      return {word, word};
    if(old == word)
      return {0, old};
    const Word key = (Word{word} << 32) | old;
    auto& cache = changes[i];
    if(auto it = cache.find(key); it != cache.end())
      return it->second;
    if(++products > 8ULL * cap)
      throw Cap{};
    const auto& layer = levels[i].nodes;
    const auto label = layer[word].label;
    if(layer[old].label != label || i + 1 == levels.size())
      throw std::logic_error("invalid difference operands");
    const auto& a = layer[word].children;
    const auto& b = layer[old].children;
    const auto& next = levels[i + 1].nodes;
    std::size_t j = 0, k = 0;
    Ids fresh, both;
    while(j < a.size() || k < b.size()) {
      if(j == a.size() || (k < b.size() && next[b[k]].label < next[a[j]].label)) {
        both.push_back(b[k++]);
      } else if(k == b.size() || next[a[j]].label < next[b[k]].label) {
        fresh.push_back(a[j]);
        both.push_back(a[j++]);
      } else {
        const auto child = update(i + 1, a[j++], b[k++]);
        if(child.fresh)
          fresh.push_back(child.fresh);
        both.push_back(child.reached);
      }
    }
    const auto delta = intern(i, label, std::move(fresh));
    const Change result{delta, delta ? intern(i, label, std::move(both)) : old};
    cache.emplace(key, result);
    return result;
  }

  void insert(Id head, Id tail, Id parent) {
    if(subtract) {
      const Word root = (Word{head} << 32) | levels[1].nodes[tail].label;
      auto& past = reached[root];
      const auto [delta, both] = update(1, tail, past);
      past = both;
      if(!delta) {
        ++repeated;
        return;
      }
      tail = delta;
    } else {
      const Word key = (Word{head} << 32) | tail;
      if(!seen.insert(key).second) {
        ++repeated;
        return;
      }
    }
    if(queue.size() >= cap)
      throw Cap{};
    paths = sat_add(paths, levels[1].nodes[tail].paths);
    queue.push_back({head, tail, parent});
  }


public:
  Search(const Geometry& geometry, const RuleTable& rule, EdgeMode edge, unsigned w, Id limit, bool det,
         bool flip, bool difference, unsigned passes, typename Relation::Rows offsets)
      : g(geometry), left(flip ? EdgeMode::Background : edge), right(flip ? edge : EdgeMode::Background),
        width(w), depth(g.short_window()), cap(limit),
        mask(depth >= 16 ? unknown : (1U << (2 * depth)) - 1),
        deterministic(det || difference), flipped(flip), subtract(difference) {
    if(g.diagonal() || g.subtile_count != 1 || !g.displacement || g.displacement >= g.period ||
       depth > 16 || width < 3 || width > 128 || !cap || cap > 100000000 || !rule.accepts(0) ||
       (edge != EdgeMode::Background && edge != EdgeMode::Odd && edge != EdgeMode::Even))
      throw std::invalid_argument("need coprime orthogonal velocity 0 < k < p <= 8, width 3..128, "
                                  "1..100M cap, stable blank, left bg, odd or even");
    if(flipped) {
      for(unsigned p = 0; p < 512; ++p) {
        const auto q = ((p & 0111U) << 2) | (p & 0222U) | ((p & 0444U) >> 2);
        if(rule.accepts(p | 512) != rule.accepts(q | 512))
          throw std::invalid_argument("--flip needs horizontal reflection symmetry of the rule");
      }
    }
    if(offsets.back() > depth)
      throw std::invalid_argument("lookahead at most 2p");
    ca.build(g, rule, left, right);
    plan.build(ca, 0, offsets, left, right);
    for(unsigned j = 0; j < Relation::state_count; ++j)
      select[Relation::pair(j, 0)] |= Domain{1} << j;
    if(passes) {
      if(g.period > 5)
        throw std::invalid_argument("pair tables need p <= 5");
      strips.emplace(rule, g, w, edge, 1);
      strips->refine(passes, false);
    }
    memo.resize(width - 1);
    levels.resize(width - 1);
    changes.resize(width - 1);
    Id tail = 0;
    for(unsigned i = width - 2; i; --i)
      tail = intern(i, 0, tail ? Ids{tail} : Ids{});
    insert(0, tail, unknown);
  }

  void run(unsigned limit) {
    if(limit && limit < depth)
      throw std::invalid_argument("upper bound must include the initial blank window");
    unsigned h = depth;
    Id start = 0, peak = 0, prior = 0;
    Word words = 0;
    auto report = [&](std::string_view reason) {
      std::cerr << reason << ',' << h << ',' << start << ',' << queue.size() << ',' << peak << ','
                << nodes << ',' << arcs << ',' << computed << ',' << reused << ',' << repeated << ','
                << prior << ',' << words << ',' << paths << ',' << products << '\n';
    };
    try {
      while(start < queue.size() && (!limit || h < limit)) {
        const Id end = queue.size();
        prior = end;
        words = paths;
        peak = std::max(peak, end - start);
        ++h;
        for(; start < end; ++start) {
          const auto state = queue[start];
          const auto first = boundary(state.head, left, Side::Left);
          const auto edges = transition(state.head, levels[1].nodes[state.tail].label);
          for(unsigned a = 0; a < 2; ++a) {
            const auto choices = project(edges, first & (select[2 * a] | select[2 * a + 1]));
            for(unsigned bc = 0; bc < 4; ++bc) {
              const Domain domain = choices & select[bc];
              if(!domain)
                continue;
              const auto pair = a * 2 + (bc >> 1);
              if(!permitted(0, state.head, pair))
                continue;
              const auto suffix = image(1, state.tail, domain, !start && !a);
              if(!suffix)
                continue;
              const auto head = shift(state.head, pair);
              if(!head && levels[1].nodes[suffix].blank) {
                output(start, h);
                report("completion");
                return;
              }
              insert(head, suffix, start);
            }
          }
        }
      }
      const auto reason = start == queue.size() ? "exhausted" : "bounded";
      std::cout << reason << ' ' << h << '\n';
      report(reason);
    } catch(Cap&) {
      report("capped");
      throw;
    }
  }
};

unsigned number(std::string_view arg) {
  unsigned n;
  auto end = arg.data() + arg.size();
  auto parsed = std::from_chars(arg.data(), end, n);
  if(parsed.ec != std::errc{} || parsed.ptr != end)
    throw std::invalid_argument("invalid integer");
  return n;
}
} // namespace

int main(int argc, char** argv) try {
  constexpr auto usage = "residual_search RULE GEOMETRY WIDTH LEFT [CAP] [HEIGHT] "
                         "[--deterministic] [--subtract] [--flip] [--passes N] [--look I J]";
  if(argc < 5)
    throw std::invalid_argument(usage);
  int first = 5;
  while(first < argc && !std::string_view(argv[first]).starts_with("--"))
    ++first;
  if(first > 7)
    throw std::invalid_argument(usage);
  const Id width = number(argv[3]), cap = first > 5 ? number(argv[5]) : 3000000;
  const auto limit = first > 6 ? number(argv[6]) : 0;
  const auto left = parse_edge(argv[4]);
  bool det = false, flipped = false, subtract = false;
  unsigned passes = 0;
  std::optional<BoundaryRelation<3>::Rows> look;
  for(int j = first; j < argc; ++j) {
    std::string_view arg = argv[j];
    if(arg == "--deterministic")
      det = true;
    else if(arg == "--subtract")
      subtract = true;
    else if(arg == "--flip")
      flipped = true;
    else if(arg == "--passes" && j + 1 < argc)
      passes = number(argv[++j]);
    else if(arg == "--look" && j + 2 < argc) {
      look = {0, number(argv[j + 1]), number(argv[j + 2])};
      j += 2;
    } else {
      throw std::invalid_argument(usage);
    }
  }
  const auto rule = RuleTable::parse(argv[1]);
  const auto g = Geometry::parse(argv[2]);
  if(look)
    Search<3>(g, rule, left, width, cap, det, flipped, subtract, passes, *look).run(limit);
  else
    Search<1>(g, rule, left, width, cap, det, flipped, subtract, passes, {0}).run(limit);
  return 0;
} catch(const Cap&) {
  return 3;
} catch(const std::exception& err) {
  std::cerr << err.what() << '\n';
  return 2;
}
