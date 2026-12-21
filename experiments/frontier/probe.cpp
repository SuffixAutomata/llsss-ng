// Measure families of alternatives at a fixed true prefix. Walk them DFS
// in scratch space, but report only fully enumerated breadth-first layers.
#include "rlife/row_support.hpp"
#include <fstream>
#include <iostream>
#include <sstream>
#include <set>

namespace {
using namespace rlife::llsss;
using rows::Row;
using Window = std::array<Row, 16>;
constexpr int horizon = 32;

struct Layer {
  std::vector<Window> words;
  std::set<Row> first;
  std::size_t choices = 0;
};

template<unsigned Words>
void probe(const rows::Order& order, const RuleTable& rule, EdgeMode edge, int bits,
           std::vector<Row> path, int stride, unsigned cap, int offset) {
  using Cycle = rows::ProjectedCycle<Words>;
  using State = Cycle::State;
  const int p = order.p, n = 2*p;
  const int span = int(path.size()) - n;
  const Cycle cycle(order, rule, edge, bits, false);
  typename Cycle::Payload data;
  path.resize(path.size() + horizon + n);
  std::vector<State> frames(n + span + n + 1);
  if(!cycle.begin(path.data()+n, data, SIZE_MAX))
    throw std::logic_error("no initial support");
  cycle.load(frames[n], data);
  // Use chronological order uniformly, including the unrestricted controls
  // (both reflected orientations). Replay through the entire blank trailer.
  for(int h = n; h < span+2*n; ++h) {
    const auto& list = *frames[h].lists[h%p];
    if(!std::binary_search(list.begin(), list.end(), path[h]) ||
       !cycle.extend(path.data()+h, h%p, SIZE_MAX, frames[h], frames[h+1], path[h]))
      throw std::logic_error("lost witness at " + std::to_string(h));
  }

  // Each root belongs to one thread. Its mutable predecessor cache was
  // filled during replay. Ancestors' domain lists are read-only.
  #pragma omp parallel for schedule(dynamic) ordered
  for(int cut = offset; cut <= span-horizon; cut += stride) {
    const int h = n+cut;
    std::array<Layer,horizon+1> layers;
    std::array<State,horizon+1> stack;
    std::array<Row,16+horizon> work{};
    std::copy_n(path.data()+cut, n, work.data());
    int limit = horizon;
    auto walk = [&](auto&& self, const State& parent, int depth) -> void {
      const int root = (h+depth-1)%p;
      Row* t = work.data()+n+depth-1;
      auto& layer = layers[depth];
      for(auto x : *parent.lists[root]) {
        if(!cut && depth == 1 && !x) continue;
        ++layer.choices;
        if(!cycle.extend(t, root, SIZE_MAX, parent, stack[depth], x)) continue;
        if(layer.words.size() == cap) {
          // A deeper layer may already have been visited. Discard it too.
          // Still finish every earlier layer, including all its siblings.
          limit = depth-1;
          break;
        }
        Window window{};
        std::copy_n(t+1-n, n, window.data());
        layer.words.push_back(window);
        layer.first.insert(work[n]);
        if(depth < limit) self(self, stack[depth], depth+1);
      }
    };
    walk(walk, frames[h], 1);
    // A bounded existence probe per first choice avoids attributing a
    // truncated BFS layer to extinction. Count only certified survivors,
    // certified failures and explicit unknowns. No depth ties broken by
    // consulting the known ship.
    auto survives = [&](auto&& self, const State& parent, int depth, int& fuel) -> int {
      if(depth > horizon) return 1;
      const int root = (h+depth-1)%p;
      for(auto x : *parent.lists[root]) {
        if(!fuel) return -1;
        --fuel;
        if(cycle.extend(work.data()+n+depth-1, root, SIZE_MAX, parent, stack[depth], x)) {
          int result = self(self, stack[depth], depth+1, fuel);
          if(result != 0) return result;
        }
      }
      return 0;
    };
    if(limit < 1) throw std::runtime_error("raise layer cap above first domain size");
    int yes = 0, unknown = 0;
    for(Row x : layers[1].first) {
      if(x == path[h]) continue;
      if(limit == horizon) {
        yes += layers[horizon].first.contains(x);
      } else if(layers[limit].first.contains(x)) {
        int fuel = 2048;
        if(!cycle.extend(work.data()+n, h%p, SIZE_MAX, frames[h], stack[1], x))
          throw std::logic_error("inconsistent first step");
        const int result = survives(survives, stack[1], 2, fuel);
        yes += result == 1;
        unknown += result == -1;
      }
    }
    std::ostringstream out;
    out << "C " << cut << ' ' << limit << ' ' << yes << ' ' << unknown << '\n';
    for(int d = 1; d <= limit; ++d) {
      auto& layer = layers[d];
      auto& w = layer.words;
      const auto paths = w.size();
      if(d >= n) {
        std::sort(w.begin(), w.end());
        w.erase(std::unique(w.begin(), w.end()), w.end());
      }
      Window target{};
      std::copy_n(path.data()+cut+d, n, target.data());
      if(std::find(w.begin(), w.end(), target) == w.end())
        throw std::logic_error("missing replayed window");
      out << "L " << d << ' ' << layer.choices << ' ' << paths << ' '
          << w.size() << ' ' << layer.first.size() << '\n';
      if(d == n || d == 4 || d == 8 || (d == limit && d < 4))
        for(const auto& row : w) {
          out << 'W';
          for(int i = 0; i < n; ++i) out << ' ' << row[i];
          out << '\n';
        }
    }
    #pragma omp ordered
    std::cout << out.str();
  }
}
} // namespace

int main(int argc, char** argv) {
  if(argc != 5) throw std::invalid_argument("probe FILE.rows STRIDE LAYER_CAP OFFSET");
  std::ifstream in(argv[1]);
  int k,p,bits;
  std::string name,sym;
  if(!(in >> name >> k >> p >> sym >> bits)) throw std::invalid_argument("invalid rows file");
  const int stride = std::stoi(argv[2]), cap = std::stoi(argv[3]), offset = std::stoi(argv[4]);
  if(p < 3 || p > 8 || k < 1 || 2*k >= p || stride <= 0 || cap <= 0 || offset < 0)
    throw std::invalid_argument("unsupported geometry or limits");
  const rows::Order order(Geometry::parse(std::to_string(k)+"c"+std::to_string(p)+"-f2b"));
  const auto rule = RuleTable::parse(name);
  EdgeMode edge = sym == "odd" ? EdgeMode::Odd : sym == "even" ? EdgeMode::Even : EdgeMode::Background;
  std::vector<Row> path(2*p);
  for(Row x; in >> x;) path.push_back(x);
  if(!in.eof() || path.size() < 2*p+horizon || bits < 8 || bits > 15 ||
     *std::max_element(path.begin(),path.end()) >= (1U<<bits))
    throw std::invalid_argument("invalid sequence");
  auto run = [&]<unsigned Words>() {
    probe<Words>(order, rule, edge, bits, std::move(path), stride, cap, offset);
  };
  switch(bits) {
    case 8: run.template operator()<4>(); break;
    case 10: run.template operator()<16>(); break;
    case 11: run.template operator()<32>(); break;
    case 12: run.template operator()<64>(); break;
    case 15: run.template operator()<512>(); break;
    default: throw std::invalid_argument("add width specialization");
  }
}
