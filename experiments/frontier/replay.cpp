// Replay sampled cuts, without full prefixes or restoring the search.
#include "rlife/row_support.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

namespace {
using namespace rlife::llsss;
using rows::Row;
using Window = std::array<Row,16>;
constexpr int horizon = 32;

template<unsigned Words>
void replay(const rows::Order& order, const RuleTable& rule, EdgeMode edge, unsigned bits,
            unsigned cap, std::istream& stream, bool countsOnly) {
  using Cycle = rows::ProjectedCycle<Words>;
  const Cycle cycle(order, rule, edge, bits, false);
  const int p = order.p, n = 2*p;
  std::array<Row,16+horizon> path{};
  std::array<typename Cycle::State,horizon+1> frames;
  typename Cycle::Payload data;
  std::array<std::vector<Window>,horizon+1> layers;
  struct Totals {
    std::uint64_t dead=0, live=0, capped=0, paths=0, windows=0;
  };
  std::array<Totals,horizon+1> totals{};
  for(std::string line; std::getline(stream, line);) {
    if(!line.starts_with("S ")) continue;
    std::istringstream in(line.substr(2));
    while(in >> std::ws && !in.eof()) {
      in.exceptions(std::ios::failbit | std::ios::badbit);
      std::uint64_t cut = 0;
      for(int i = 0; i < 64; i += 16) {
        Row digit;
        in >> digit;
        cut |= std::uint64_t(digit) << i;
      }
      auto read = [&](Row& x) {
        in >> x;
        if(x >= 1U<<bits) throw std::runtime_error("invalid row in sample");
      };
      for(int i = 0; i < n; ++i) read(path[i]);
      for(int i = 0; i < p; ++i) {
        Row len;
        in >> len;
        if((len != 0) != (i < p-order.k)) throw std::runtime_error("wrong projected domain");
        auto& list = data[(cut+i)%p];
        list.resize(len);
        for(auto& x : list) read(x);
      }
      in.exceptions(std::ios::goodbit);
      cycle.load(frames[0], data);
      for(auto& layer : layers) layer.clear();
      std::array<std::uint64_t,horizon+1> trials{};
      int limit = horizon;
      auto visit = [&](auto&& self, int d) -> void {
        auto& layer = layers[d];
        int root = (cut+d-1)%p;
        Row* t = path.data()+n+d-1;
        for(auto x : *frames[d-1].lists[root]) {
          if(!cycle.extend(t, root, SIZE_MAX, frames[d-1], frames[d], x)) {
            ++trials[d];
            continue;
          }
          ++trials[d];
          if(layer.size() >= cap) {
            limit = d-1;
            return;
          }
          Window w{};
          std::copy_n(t+1-n,n,w.begin());
          layer.push_back(w);
          if(d < limit) self(self,d+1);
        }
      };
      visit(visit,1);
      if(countsOnly) {
        for(int d = 1; d <= horizon; ++d) {
          auto& a = totals[d];
          if(d > limit) {
            ++a.capped;
            continue;
          }
          auto& w = layers[d];
          if(w.empty()) {
            ++a.dead;
            continue;
          }
          ++a.live;
          a.paths += w.size();
          if(d > n && w.size() > 1) {
            std::sort(w.begin(),w.end());
            w.erase(std::unique(w.begin(),w.end()),w.end());
          }
          a.windows += w.size();
        }
        continue;
      }
      std::cout << "C " << cut << ' ' << limit << '\n';
      for(int d = 1; d <= limit; ++d) {
        auto& w = layers[d];
        auto paths = w.size();
        if(d > n) {
          std::sort(w.begin(),w.end());
          w.erase(std::unique(w.begin(),w.end()),w.end());
        }
        std::cout << "L " << d << ' ' << trials[d] << ' ' << paths << ' ' << w.size() << '\n';
        if(d == 4 || d == 8 || d == n) {
          for(auto& word : w) {
            std::cout << 'W';
            for(int i = n-d; i < n; ++i) std::cout << ' ' << word[i];
            std::cout << '\n';
          }
        }
        if(!paths) break;
      }
    }
  }
  if(countsOnly) {
    std::cout << "horizon,dead,live,capped,paths,windows\n";
    for(int d = 1; d <= horizon; ++d) {
      auto a = totals[d];
      std::cout << d << ',' << a.dead << ',' << a.live << ',' << a.capped << ',' << a.paths << ',' << a.windows << '\n';
    }
  }
}
} // namespace

int main(int argc, char** argv) {
  std::ios::sync_with_stdio(false);
  bool countsOnly = argc == 8 && std::string(argv[7]) == "--counts";
  if(argc != 7 && !countsOnly) throw std::invalid_argument("replay RULE K P EDGE BITS CAP [--counts] < epoch");
  auto rule = RuleTable::parse(argv[1]);
  rows::Order order(Geometry::parse(std::string(argv[2])+"c"+argv[3]+"-f2b"));
  std::string sym = argv[4];
  auto edge = sym == "odd" ? EdgeMode::Odd : sym == "even" ? EdgeMode::Even : EdgeMode::Background;
  int bits = std::stoi(argv[5]), cap = std::stoi(argv[6]);
  if(!rows::projectable(order) || order.tile != 1 || cap < 1)
    throw std::invalid_argument("unsupported geometry or cap");
  switch(bits) {
#define REPLAY(B) case B: replay<(1U<<(B-6))>(order,rule,edge,bits,cap,std::cin,countsOnly); break
    REPLAY(10); REPLAY(11); REPLAY(12); REPLAY(13); REPLAY(14); REPLAY(15);
#undef REPLAY
    default: throw std::invalid_argument("expected 10..15 independent bits");
  }
}
