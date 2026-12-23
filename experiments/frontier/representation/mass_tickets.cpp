// Certified bounds on work to reach a prefix by decreasing mass. All
// weights at an archived parent are known, even on an option whose
// subtree dies before producing a trial. Only extend archived prefixes.
#include "mass_count.hpp"
#include "features.hpp"
#include "../fragments/artifact.hpp"

namespace {
using namespace repr;
using Cycle=rlife::llsss::rows::ProjectedCycle<16>;
using Wide=__uint128_t;
using Pair=std::array<Word,2>;
constexpr Word one=Word(1)<<44;
constexpr U bits=24;
constexpr Word smallest=one>>bits;
struct Edge {
  Pair mass;
  U id;            // none at the first exit from the observed trie
  Row depth,next;  // depth after this choice, eligible children at destination
};
struct Report {
  Word seen=0,leaves=0,tied=0,known=0,exits=0,unseen=0,priced=0,probes=0,caps=0,alive=0;
  bool ship=false;
};
struct Replay {
  const rlife::llsss::rows::Order order{rlife::llsss::Geometry::parse("3c8-f2b")};
  const Cycle cycle{order,rlife::llsss::RuleTable::parse("B36/S245"),rlife::llsss::EdgeMode::Even,10,false};
  const Counts10 counts{cycle.table};
  const std::vector<Trial> input;
  const List bound;
  const U ref;
  Cycle::Payload payload;
  std::array<Cycle::State,25> stack;
  std::array<Row,40> path{};
  Row* root=path.data()+16;
  struct Splits {
    std::array<Word,1024> weight;
    std::array<Wide,2> total;
  };
  std::array<Splits,24> split;
  std::vector<Edge> edges;
  Pair reference_mass{},best{};
  Word checked=0;
  Replay(const std::string& f,const Record& seed):input(trials(f)),bound(seed.bound),ref(reference(f,input)) {
    std::copy(seed.path.begin(),seed.path.end(),path.begin());
    std::copy(seed.domain.begin(),seed.domain.end(),payload.begin());
    cycle.load(stack[0],payload);
  }
  void walk(U h,U lo,U hi,Pair parent,bool matching) {
    auto index=edges.size();
    // Store the incoming edge even at a leaf. Root has no cost.
    edges.push_back({parent,lo,Row(h),0});
    if(h==24) {
      require(lo+1==hi,"duplicate trial");
      if(lo==ref) reference_mass=parent;
      if(input[lo].alive && !input[lo].capped)
        for(U i=0;i<2;++i) best[i]=std::max(best[i],parent[i]);
      return;
    }
    matching=matching && h<bound.size();
    auto& lists=stack[h].lists;
    const auto& xs=*lists[h%8];
    auto begin=matching?std::ranges::lower_bound(xs,bound[h]):xs.begin();
    Rows options(begin,xs.end());
    require(!options.empty(),"empty options");
    edges[index].next=options.size();
    auto& s=split[h];
    if(options.size()==1) {
      s.total={1,1};
      s.weight[options.front()]=1;
    } else {
      Weights count(counts,root+h,8,3,*lists[(h+2)%8],*lists[(h+3)%8]);
      s.total={0,0};
      for(Row x:options) {
        Word w=count(x).short_path();
        require(w<=(Word(1)<<40),"score overflow");
        s.weight[x]=w;
        s.total[0]+=w;s.total[1]+=Wide(w)*w;
      }
      require(s.total[0]!=0,"unexpected absence of support");
    }
    U a=lo;
    Pair paid{};
    for(Row x:options) {
      U b=a;
      while(b<hi && input[b].path[h]==x) ++b;
      Wide z=s.weight[x];
      Pair amount{Word(parent[0]*z/s.total[0]),Word(parent[1]*z*z/s.total[1])};
      for(U i=0;i<2;++i) paid[i]+=amount[i];
      if(std::max(amount[0],amount[1])>=smallest) {
        if(b==a) edges.push_back({amount,none,Row(h+1),0});
        else {
          require(cycle.extend(root+h,h%8,SIZE_MAX,stack[h],stack[h+1],x),"lost prefix");
          walk(h+1,a,b,amount,matching && x==bound[h]);
        }
      }
      a=b;
    }
    require(a==hi && paid[0]<=parent[0] && paid[1]<=parent[1],"not a partition");
    checked+=options.size();
  }
  void price(const std::string& family,U i,const std::string& kind,Word limit) const {
    require(limit>=smallest && limit<=one,"threshold outside experiment");
    Report r;
    for(auto& e:edges) {
      Word m=e.mass[i];
      if(m<limit) continue;
      if(e.id==none) {
        ++r.exits;
        r.unseen+=(24-e.depth)*(m/limit);
      } else {
        r.known+=e.depth!=0;
        r.priced+=e.next>1?e.next:0;
        if(e.depth<24) {++r.seen;continue;}
        auto& x=input[e.id];
        ++r.leaves;
        r.tied+=m==limit;
        r.probes+=x.probe;
        r.caps+=x.capped;
        r.alive+=x.alive && !x.capped;
        r.ship|=e.id==ref;
      }
    }
    Word ceiling=24*(one/limit);
    require(r.known+r.exits+r.unseen<=ceiling,"bad prefix bound");
    fragments::csv(std::cout,family,i?"square":"short",kind,one,limit,ceiling,r.seen,r.priced,
                   r.known,r.exits,r.unseen,r.leaves,r.tied,r.alive,r.caps,r.probes,r.ship,
                   r.known+r.exits+r.probes,r.known+r.exits+r.unseen+r.probes);
  }
  void run(const std::string& name) {
    walk(0,0,input.size(),{one,one},true);
    std::cerr<<name<<" checked "<<checked<<" with "<<edges.size()<<" stored nodes\n";
    for(U i=0;i<2;++i) {
      for(U b=0;b<=bits;++b) price(name,i,"b"+std::to_string(b),one>>b);
      price(name,i,"first",best[i]);
      if(ref!=none) price(name,i,"ship",reference_mass[i]);
    }
  }
};
}
int main(int argc,char** argv) {
  require(argc>=2,"expected A or B");
  std::cout<<"family,policy,cut,unit,limit,ceiling,parents,priced,known,exits,unseen,trials,tied,"
             "confirmed,caps,probes,reference,low,high\n";
  for(int i=1;i<argc;++i) Replay(argv[i],seed(argv[i])).run(argv[i]);
}
