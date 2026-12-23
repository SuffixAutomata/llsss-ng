// Re-price the first confirmed trial in each prefix group. The trie
// contains only paths already in T. Its missing branches have no price.
#include "row_mass.hpp"
#include "features.hpp"
#include "../fragments/artifact.hpp"
#include <cmath>
namespace {
using namespace repr;
using Cycle=rlife::llsss::rows::ProjectedCycle<16>;
enum Move : U { Lex, Reverse, Random, Sparse, Inverse, Distinct, Out, In, Pair, Short, Child, Moves };
constexpr const char* tag[]={"lex","reverse","shuffle","sparse","inverse","distinct","out","in","pair","short","child"};
struct Stat {double cost=0,tried=0,reference=0;};
struct Vertex {
  std::array<Stat,Moves> metric{};
  std::array<Word,Moves> score{};
  Word full=0;
  U hits=0,count=0;
};
struct Layer {
  U n=0,branched=0,positive=0,forks=0;
  Word full=0,negative=0,edges=0;
  std::array<Stat,Moves> metric{};
  std::array<double,Moves> early{},bits{};
  void add(const Vertex& v) {
    ++n;
    positive+=v.hits!=0;
    full+=v.full;
    if(!v.hits) negative+=v.full;
    for(U i=0;i<Moves;++i) {
      auto& m=metric[i];const auto& x=v.metric[i];
      m.cost+=x.cost;m.tried+=x.tried;m.reference+=x.reference;
    }
  }
  // DFS with descending scores. An independent uniform tie order among
  // children makes each failing tie precede all h tied winners with
  // probability 1/(1+h). Only the first successful child is entered.
  void join(Vertex& v,const std::vector<Vertex>& kids) {
    ++branched;
    edges+=kids.size();
    forks+=bool(v.hits);
    for(U i=0;i<Moves;++i) {
      auto& s=v.metric[i];
      if(!v.hits) {s={double(v.full),double(v.count),0}; continue;}
      Word best=0,first=0,weight=0;
      for(auto& c:kids) {
        if(c.hits) best=std::max(best,c.score[i]);
        first=std::max(first,c.score[i]);
        weight+=c.score[i];
      }
      require(best && weight,"missing score");
      U wins=0,top=0,good=0;
      double paid=0,tried=0;
      Stat hit;
      for(auto& c:kids) {
        if(c.score[i]==first) {++top;good+=bool(c.hits);}
        if(c.hits) bits[i]+=c.hits*std::log2(double(weight)/double(c.score[i]));
        if(c.score[i]>best) {s.cost+=c.full;s.tried+=c.count;}
        if(c.score[i]!=best) continue;
        if(c.hits) {
          ++wins;
          hit.cost+=c.metric[i].cost;
          hit.tried+=c.metric[i].tried;
          hit.reference+=c.metric[i].reference;
        } else {paid+=c.full;tried+=c.count;}
      }
      early[i]+=double(good)/top;
      s.cost+=hit.cost/wins+paid/(1+wins);
      s.tried+=hit.tried/wins+tried/(1+wins);
      s.reference=hit.reference/wins;
    }
  }
};

struct Replay {
  const rlife::llsss::rows::Order order{rlife::llsss::Geometry::parse("3c8-f2b")};
  const Cycle cycle{order,rlife::llsss::RuleTable::parse("B36/S245"),rlife::llsss::EdgeMode::Even,10,false};
  const std::vector<Trial> input;
  const U ref;
  std::array<Layer,25> layer;
  Cycle::Payload payload;
  std::array<Cycle::State,25> stack;
  std::array<Row,40> path{};
  Row* root=path.data()+16;
  std::array<std::vector<Vertex>,24> children;
  explicit Replay(std::string f):input(trials(f)),ref(reference(f,input)) {
    auto s=seed(f);
    std::copy(s.path.begin(),s.path.end(),path.begin());
    std::copy(s.domain.begin(),s.domain.end(),payload.begin());
    cycle.load(stack[0],payload);
  }
  void advance(U h,Row x) {
    require(cycle.extend(root+h,h%8,SIZE_MAX,stack[h],stack[h+1],x),"unexpected rejection");
  }
  Vertex walk(U h,U lo,U hi) {
    Vertex v;
    v.count=hi-lo;
    if(h==24) {
      require(v.count==1,"duplicate word");
      auto& item=input[lo];
      v.hits=item.alive && !item.capped;
      v.full=item.probe;
      for(auto& m:v.metric) m={double(item.probe),1,double(lo==ref)};
    } else if(input[lo].path[h]==input[hi-1].path[h]) {
      advance(h,input[lo].path[h]);
      v=walk(h+1,lo,hi);
    } else {
      auto& kids=children[h];kids.clear();
      const auto& data=stack[h].lists;
      Weights weight(cycle.table,root+h,8,3,*data[(h+2)%8],*data[(h+3)%8]);
      for(U a=lo,b;a<hi;a=b) {
        auto x=input[a].path[h];
        for(b=a+1;b<hi && input[b].path[h]==x;++b) {}
        auto m=weight(x);
        require(m.short_path()>0,"archived choice without support");
        advance(h,x);
        Word volume=1;
        for(U j=1;j<=5;++j) volume*=stack[h+1].lists[(h+j)%8]->size();
        auto& c=kids.emplace_back(walk(h+1,a,b));
        c.score={1024U-x,1u+x,1,1U<<(10-std::popcount(x)),m.inverse,m.distinct,m.outgoing,
                 m.incoming,m.pair(),m.short_path(),volume};
        v.full+=c.full;v.hits+=c.hits;
      }
      layer[h].join(v,kids);
    }
    layer[h].add(v);
    return v;
  }
  void print(std::string name) {
    auto r=walk(0,0,input.size());
    for(U h=0;h<=24;++h) {
      auto& z=layer[h];
      require(z.full==r.full,"lost trials");
      for(U i=0;i<Moves;++i) {
        auto& x=z.metric[i];
        require(x.cost<=z.full+.001 && x.tried<=r.count+.001 && x.reference<=1.0001,"bad prices");
        fragments::csv(std::cout,name,h,tag[i],z.n,z.positive,z.branched,z.forks,z.edges,r.hits,z.full,z.negative,
                       z.early[i],z.bits[i],x.cost,x.tried,x.reference);
      }
    }
  }
};
}
int main(int argc,char** argv) {
  require(argc>=2,"expected A or B");
  std::cout<<"family,h,order,groups,hits,branched,live_branches,children,confirmed,base,fixed,first_good,"
             "bits,paid,tried,reference\n"<<std::setprecision(16);
  for(int i=1;i<argc;++i) Replay(argv[i]).print(argv[i]);
}
