// Read apparent witness prefixes that were already written as lexical
// bounds. Walk them literally. A bound does not certify every row,
// so exclude its final row and verify each step before taking features.
#include "walks.hpp"
#include "../fragments/artifact.hpp"
#include <cmath>
#include <sstream>

namespace {
using namespace repr;
using Tree=fragments::Tree;
using Cycle=rlife::llsss::rows::ProjectedCycle<16>;
using Bound=std::array<Row,40>;
struct Signals {
  Row n=0, population=0, changes=0, active=0, outer=0, extent=0, uncertainty=0, projected=0;
};
struct History {
  std::array<Signals,4> past, future;
  U visited, stopped;
};
static_assert(sizeof(History)==136);

std::vector<Bound> attach(const Tree& tree) {
  std::vector<Bound> bound(tree.tips.size());
  std::vector<std::string> paths;
  std::ifstream input("experiments/frontier/fragments/sources.tsv");
  std::string row;
  while(std::getline(input,row)) {
    if(!row.starts_with("E20 ")) continue;
    paths.push_back("build/wave/"+row.substr(row.rfind(' ')+1));
  }
  require(paths.size()==8,"missing E20 archive");
  auto begin=Clock::now();
  #pragma omp parallel for schedule(dynamic,1)
  for(U source=0;source<paths.size();++source) {
    std::vector<std::vector<U>> keys;
    U n=0;
    for(U i=0;i<tree.tips.size();++i) {
      auto& t=tree.tips[i];
      if(t.source!=(1U<<source)) continue;
      if(keys.size()<=t.block) keys.resize(t.block+1);
      auto& v=keys[t.block];
      if(v.size()<=t.index) v.resize(t.index+1,none);
      require(v[t.index]==none,"duplicate archive coordinates");
      v[t.index]=i;
      ++n;
    }
    even20::read_queue(paths[source],[&](const Record& r) {
      U id=keys.at(r.block).at(r.index);
      auto& tip=tree.tips.at(id);
      require(tip.bound==r.bound.size() && tip.bound<=40 && tree.window(tip.id)[15]==r.path.back(),
              "stale archive index");
      for(U j=0;j<5;++j)
        require(std::ranges::equal(tree.dom[tip.d[j]],r.domain[j]),"archive input disagreement");
      std::copy(r.bound.begin(),r.bound.end(),bound[id].begin());
      --n;
    });
    require(n==0,"missing bound");
  }
  std::cerr<<"Attached verified bounds in "<<seconds(begin)<<" s\n";
  return bound;
}
struct Analyze {
  const Cycle& cycle;
  std::array<Cycle::State,41> steps;
  Cycle::Payload initial;
  std::array<Row,112+40> rows;
  std::array<Row,1025> bits;
  explicit Analyze(const Cycle& c):cycle(c) {
    for(U i=1;i<=1024;++i) bits[i]=std::lround(64*std::log2(i));
  }
  void add(Signals& s, const Row* t) const {
    s.n++;
    s.population+=std::popcount(t[0]);
    s.changes+=std::popcount(U(t[0]^t[-8]));
    s.active+=t[0]!=0;
    s.outer+=t[0]>>9;
    s.extent+=std::bit_width(t[0]);
    U n=0;
    cycle.table.enumerate(t[-16],t[-8],t[-5],[&](Row){++n;});
    require(n>0 && n<=1024,"no physical row");
    s.uncertainty+=bits[n];
  }
  void run(const Tree& tree,const fragments::Tip& tip,const Bound& bound,History& obs) {
    auto* cut=rows.data()+112;
    tree.past(tip.id,cut-80,80);
    Signals past;
    U k=0;
    for(int step=1;step<=64;++step) {
      add(past,cut-step);
      if(step>=8 && std::has_single_bit(U(step))) obs.past[k++]=past;
    }
    for(U j=0;j<5;++j) {
      auto d=tree.dom[tip.d[j]];
      initial[j].assign(d.begin(),d.end());
    }
    cycle.load(steps[0],initial);
    Signals future;
    for(U j=0;j+1<tip.bound;++j) {
      auto x=bound[j];
      auto& values=*steps[j].lists[j%8];
      if(!std::binary_search(values.begin(),values.end(),x) ||
         cycle.table.evolve(cut[j-16LL],cut[j-8LL],x)!=cut[j-5LL] ||
         !cycle.extend(cut+j,j%8,SIZE_MAX,steps[j],steps[j+1],x)) {
        obs.stopped=1;
        break;
      }
      add(future,cut+j);
      future.projected+=bits[values.size()];
      if(j==7 || j==15 || j==23) obs.future[j/8]=future;
    }
    obs.visited=future.n;
    obs.future[3]=future;
    for(U i=0;i<3;++i) if(!obs.future[i].n) obs.future[i]=future;
  }
};
}
int main(int argc,char** argv) {
  using namespace rlife::llsss;
  require(argc==2,"history scratch_index_directory");
  const Tree tree(std::string(argv[1])+"/E20.bin");
  auto bound=attach(tree);
  auto start=Clock::now();
  const rows::Order order(Geometry::parse("3c8-f2b"));
  const Cycle cycle(order,RuleTable::parse("B36/S245"),EdgeMode::Even,10,false,rows::LowerJoin::Scaled);
  std::vector<History> result(tree.tips.size());
  #pragma omp parallel
  {
    Analyze worker(cycle);
    #pragma omp for schedule(dynamic,2048)
    for(U i=0;i<tree.tips.size();++i) worker.run(tree,tree.tips[i],bound[i],result[i]);
  }
  Word visits=0,early=0;
  for(auto& r:result) {visits+=r.visited;early+=r.stopped;}
  std::cerr<<visits<<" rows visited, "<<early<<" stopped before last bound symbol, "
           <<seconds(start)<<" s\n";
  save(scratch("E20.history"),result);
}
