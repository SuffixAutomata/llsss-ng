// Upper prices for one delayed priority change at a frame. Resume
// precisely after pausing. Charge the full secondary quota whenever
// an unobserved branch might get a turn. A probe cap is never failure.
#include "spine.hpp"
#include "features.hpp"
#include "price.hpp"

namespace {
using namespace repr;
enum Rule : U { Binary, Second, Last, Next, Exact16, Near16, Exact19, Near19, Rules };
constexpr const char* labels[]={"binary","second","last","next","exact16","near16","exact19","near19"};
struct Question {
  Row before,width,rank,last;
  std::array<Row,Rules> target;
};
struct Probe {
  U trial,cost;
  std::array<Question,40> a;
};
struct Config {
  U rule,age,quantum,levels;
  bool eligible(U h) const {
    return h<levels;
  }
};
struct Price {
  Word bound=0;
  U cap=0,better=0,worse=0,reference=0;
  Word gross=0,loss=0;
};
struct Study {
  std::vector<Probe> all;
  U ref;
  Word fixed,success;
  Study(const Tape& t,const Catalog& book,U known):ref(known),fixed(book.dead+book.capped),success(book.success) {
    // The first verified success under a prefix is an unchanged pilot.
    // Until that pilot, and in families without one, the hint policy
    // uses exactly the original order.
    std::array<const Success*,2> pilot{};
    for(auto& path:book.live) {
      auto& v=all.emplace_back();
      v.trial=path.trial;v.cost=path.work;
      const auto& y=t.input[v.trial].path;
      for(U j=0;j<2;++j) if(!pilot[j] ||
          !std::equal(y.begin(),y.begin()+16+3*j,t.input[pilot[j]->trial].path.begin()))
        pilot[j]=&path;
      for(U h=0;h<40;++h) {
        auto& step=path.steps[h];
        auto& q=v.a[h];
        q.width=step.width;q.before=step.cost;q.rank=step.rank;q.last=0;
        q.target.fill(0);
        if(q.width==1) continue;
        q.target[Binary]=q.width==2;
        q.target[Second]=1;
        q.target[Last]=q.width-1;
        const auto& node=t.nodes[step.node];
        auto values=t.pool[node.dom[0]].subspan(node.skip);
        if(q.rank) {
          q.last=1;
          t.children(step.node,[&](U id){
            if(t.nodes[id].row==values[q.rank-1]) q.last+=t.nodes[id].cost;
          });
        }
        for(U j=0;j<2;++j) if(pilot[j]!=&path) {
          Row z=pilot[j]->steps[h].value;
          U nearest=0;
          for(U i=0;i<values.size();++i) {
            if(values[i]==z) q.target[Exact16+2*j]=i;
            if(std::popcount(U(z^values[i]))<std::popcount(U(z^values[nearest]))) nearest=i;
          }
          q.target[Near16+2*j]=nearest;
        }
        require(q.last<=q.before,"previous sibling too large");
      }
    }
  }
  Price assess(Config c) const {
    Price p;
    for(auto& v:all) {
      U s=0;
      for(int h=39;h>=0;--h) {
        const auto& q=v.a[h];
        U child=s+1;
        s=c.eligible(h)
            ? promote_price(q.before,q.last,q.rank,q.width,child,c.age,c.quantum,c.rule==Next,q.target[c.rule])
            : q.before+child;
      }
      p.cap+=s>8192;
      s=std::min(s,8192U);
      p.bound+=s;
      if(v.trial==ref) p.reference=s;
      p.better+=s<v.cost;p.worse+=s>v.cost;
      if(s<v.cost) p.gross+=v.cost-s;
      if(s>v.cost) p.loss+=s-v.cost;
    }
    require(p.bound+p.gross==success+p.loss,"bad price");
    return p;
  }
};
}
int main(int argc,char** argv) {
  require(argc==3,"overtake A|B output_stem");
  std::string f=argv[1],name=argv[2];
  Tape t(f);
  Catalog book(t);
  Study policy(t,book,reference(f,t.input));
  std::vector<Config> configs;
  for(U rule=0;rule<Rules;++rule)
    for(U age:{1,8,16,32,64,128,256,512,1024,2048})
      for(U quantum:{8,16,32,48,64,96,128,256,512})
        for(U depth:{1,8,40}) configs.push_back({rule,age,quantum,depth});
  std::vector<Price> row(configs.size());
  #pragma omp parallel for schedule(dynamic,4)
  for(U j=0;j<configs.size();++j) row[j]=policy.assess(configs[j]);
  std::ofstream out(name+".overtake.csv");
  out.exceptions(std::ios::failbit|std::ios::badbit);
  out<<"rule,age,quantum,levels,base,live,total_bound,live_bound,gross,extra,better,worse,new_cap_bound,reference_bound\n";
  for(U j=0;j<row.size();++j) {
    auto& c=configs[j];
    auto& p=row[j];
    out<<labels[c.rule]<<','<<c.age<<','<<c.quantum<<','<<c.levels<<','<<book.budget<<','
       <<book.success<<','<<policy.fixed+p.bound<<','<<p.bound<<','<<p.gross<<','<<p.loss<<','
       <<p.better<<','<<p.worse<<','<<p.cap<<','<<p.reference<<'\n';
  }
}
