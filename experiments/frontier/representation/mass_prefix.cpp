// Product probabilities of the archived T paths. Normalize at a node
// over *all* allowed rows in the live list. Compute local counts only.
// Never try extending an unrecorded prefix.
#include "row_mass.hpp"
#include "features.hpp"
#include <cmath>
#include "../fragments/artifact.hpp"

namespace {
using namespace repr;
using Cycle=rlife::llsss::rows::ProjectedCycle<16>;
constexpr std::array names={"uniform","sparse","inverse","distinct","out","in","pair",
                            "short","root","power15","square","mixture"};
using Prob=std::array<double,names.size()>;
using Sum=std::array<long double,names.size()>;
struct Layer {
  Sum reached{};
  Word prefixes=0,rows=0,scored=0;
  std::array<Prob,1024> weight{};
};

struct Replay {
  const rlife::llsss::rows::Order order{rlife::llsss::Geometry::parse("3c8-f2b")};
  const Cycle cycle{order,rlife::llsss::RuleTable::parse("B36/S245"),rlife::llsss::EdgeMode::Even,10,false};
  const std::vector<Trial> input;
  const List bound;
  std::vector<Layer> layer{25};
  Cycle::Payload payload;
  std::array<Cycle::State,25> stack;
  std::array<Row,40> path{};
  Row* root=path.data()+16;
  std::vector<Prob> prob;
  explicit Replay(std::string f,const Record& s):input(trials(f)),bound(s.bound),prob(input.size()) {
    std::copy(s.path.begin(),s.path.end(),path.begin());
    std::copy(s.domain.begin(),s.domain.end(),payload.begin());
    cycle.load(stack[0],payload);
  }
  void walk(U h,U lo,U hi,const Prob& mass,bool matching) {
    auto& a=layer[h];
    ++a.prefixes;
    for(U i=0;i<names.size();++i) a.reached[i]+=mass[i];
    if(h==24) {
      require(hi==lo+1,"bad trial");
      prob[lo]=mass;
      return;
    }
    matching=matching && h<bound.size();
    auto& lists=stack[h].lists;
    const auto& xs=*lists[h%8];
    auto begin=matching?std::ranges::lower_bound(xs,bound[h]):xs.begin();
    Rows options(begin,xs.end());
    require(!options.empty(),"empty support");
    a.rows+=options.size();
    if(options.size()>1) {
      a.scored+=options.size();
      Weights counts(cycle.table,root+h,8,3,*lists[(h+2)%8],*lists[(h+3)%8]);
      Prob sum{};
      for(auto x:options) {
        auto m=counts(x);
        double s=m.short_path(),r=std::sqrt(s);
        auto& w=a.weight[x];
        w={1.,double(1u<<(10-std::popcount(x))),double(m.inverse),double(m.distinct),
           double(m.outgoing),double(m.incoming),double(m.pair()),s,r,s*r,s*s,s};
        for(U i=0;i<names.size();++i) sum[i]+=w[i];
      }
      for(auto x:options) {
        auto& w=a.weight[x];
        for(U i=0;i<names.size();++i) w[i]=mass[i]*(w[i]/sum[i]);
        w.back()=0.9*w.back()+0.1*mass.back()/options.size();
      }
    } else a.weight[options[0]]=mass;
    for(U start=lo,stop;start<hi;start=stop) {
      Row x=input[start].path[h];
      for(stop=start+1;stop<hi && input[stop].path[h]==x;++stop) {}
      require(std::ranges::binary_search(options,x),"missing archived option");
      auto& next=a.weight[x];
      for(auto v:next) require(v>0 && v<=1,"missing probability");
      require(cycle.extend(root+h,h%8,SIZE_MAX,stack[h],stack[h+1],x),"lost prefix");
      walk(h+1,start,stop,next,matching && x==bound[h]);
    }
  }
  void run(const std::string& f) {
    Prob root_mass;
    root_mass.fill(1.);
    walk(0,0,input.size(),root_mass,true);
    save(scratch(f)+".mass",prob);
    for(U h=0;h<=24;++h) {
      auto& a=layer[h];
      for(U i=0;i<names.size();++i) {
        if(h) require(a.reached[i]<=layer[h-1].reached[i]+1e-12,"grew probability");
        fragments::csv(std::cout,f,h,names[i],a.prefixes,a.rows,a.scored,a.reached[i]);
      }
    }
  }
};
}
int main(int argc,char** argv) {
  require(argc>=2,"expected A or B");
  std::cout<<"family,h,policy,prefixes,options,priced,mass\n"<<std::setprecision(16);
  for(int i=1;i<argc;++i) {
    auto start=Clock::now();
    Replay(argv[i],seed(argv[i])).run(argv[i]);
    std::cerr<<argv[i]<<" in "<<seconds(start)<<"s\n";
  }
}
