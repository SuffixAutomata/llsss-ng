// Can we pick the next phase from its current inverse count and the
// shape alone? Train on one family by backward induction. Freeze the
// whole policy before exposing the other family's partial assignments.
#include "policy_graph.hpp"
#include <cmath>

namespace {
using namespace repr;
enum Rule : U { First, Widest, ShapeOnly, PairFirst, PairBoth, Relative, Cautious, Tail, Count };
constexpr const char* names[]={"chronological","widest","shape","pair1","pair2","relative","cautious","tail"};
struct Spend {
  U work=0,visits=0,skips=0,extra=0;
  void add(const Spend& b) {
    require(work<none-b.work,"price overflow");
    work+=b.work;visits+=b.visits;skips+=b.skips;extra+=b.extra;
  }
};
using Prices=std::array<Spend,Count>;
constexpr U bins=10;
U bucket(U n) {
  require(n && n<=1024,"bad domain");
  if(n<=3) return n-1;
  if(n<=5) return 3;
  if(n<=8) return 4;
  return std::min(9U,U(std::bit_width(n))+1);
}
struct Advice {
  std::array<std::array<double,bins*bins>,Count> score{};
};
using Model=std::vector<std::vector<Advice>>;
struct Compared {
  double weight=0,win=0,base=0;
  void observe(U first,U alt,bool relative) {
    ++weight;
    win+=(double(first)-alt)/(relative?first+double(alt):1.0);
    base+=first;
  }
  double estimate(U mode) const {
    if(!weight) return 0;
    if(mode==ShapeOnly) return win/weight;
    double prior=(mode==Cautious ? 128 : 16);
    if(mode==Cautious && (weight<64 || win<0.05*base)) return 0;
    return win/(weight+prior);
  }
};
struct Counts {U one,two;};
using Keys=std::array<U,Count>;
Keys keys(Counts a,Counts b) {
  U x=bucket(a.one)*bins+bucket(b.one),y=bucket(a.two)*bins+bucket(b.two);
  return {0,0,0,x,y,y,x,x};
}
struct Fit:Topology<Prices> {
  Model& model;
  bool train;
  Fit(const Cohort& data,Model& policy,bool fitting)
      :Topology(data,2),model(policy),train(fitting) {}
  Counts counts(const Arc& e,U id) const {
    U a=d.one[e.column][id];
    return {a,e.two ? d.two[e.column][id] : a};
  }
  void solve(U m,std::vector<U>& slot) {
    auto& z=parts[m];
    if(!z.reaches) return;
    U n=z.examples.size(),actions=z.moves.size();
    if(train) model[m].resize(actions);
    require(model[m].size()==actions,"shape mismatch");
    z.costs.resize(n);
    if(m==shapes-1) return;
    require(actions,"no legal move");
    slot.resize(d.n);
    for(U i=0;i<n;++i) slot[z.examples[i]]=i;
    std::vector<Prices> sum(n);
    std::vector<std::array<U,Count>> baseline(n);
    std::vector<std::array<double,Count>> best(n);
    bool late=sky.cuts[m].depth>=16;
    for(U j=0;j<actions;++j) {
      auto& e=z.moves[j];
      auto& v=parts[e.after];
      require(e.parent.size()==v.costs.size() && !v.costs.empty(),"bad children");
      if(j) std::fill(sum.begin(),sum.end(),Prices{});
      for(U k=0;k<e.parent.size();++k) {
        auto& dst=sum[slot[e.parent[k]]];
        for(U h=0;h<Count;++h) dst[h].add(v.costs[k][h]);
      }
      std::vector<U>().swap(e.parent);
      auto& table=model[m][j].score;
      std::array<std::array<Compared,bins*bins>,Count> stat{};
      for(U i=0;i<n;++i) {
        U id=z.examples[i];
        Counts a=counts(z.moves[0],id),b=counts(e,id);
        Keys key=keys(a,b);
        for(U h=0;h<Count;++h) {
          auto& p=sum[i][h];
          require(p.work<none-b.two,"cost overflow");
          p.work+=b.two;
          ++p.visits;
          p.skips+=j>0;
          if(h!=ShapeOnly && h!=First && (h!=Tail || late)) p.extra+=actions-1;
          if(!j) {
            z.costs[i][h]=p;
            baseline[i][h]=p.work;
          } else if(train && h>=ShapeOnly) {
            stat[h][key[h]].observe(baseline[i][h],p.work,h==Relative);
          }
        }
        if(!j) best[i][Widest]=a.two;
      }
      if(!j) continue;
      if(train) for(U h=ShapeOnly;h<Count;++h) for(U k=0;k<bins*bins;++k)
        table[h][k]=stat[h][k].estimate(h);
      for(U i=0;i<n;++i) {
        U id=z.examples[i];
        Counts a=counts(z.moves[0],id),b=counts(e,id);
        Keys key=keys(a,b);
        for(U h=Widest;h<Count;++h) {
          if(h==Tail && !late) continue;
          double value=h==Widest ? double(b.two) : table[h][key[h]];
          if(value>best[i][h]) {
            best[i][h]=value;
            z.costs[i][h]=sum[i][h];
          }
        }
      }
    }
  }
  Prices run() {
    return optimize([&](U m,std::vector<U>& slot){solve(m,slot);});
  }
};
void evaluate(std::string train,std::string test,std::string pop,Model& model,bool fit) {
  auto start=Clock::now();
  Cohort d(test,pop,true);
  auto answer=Fit(d,model,fit).run();
  for(U h=0;h<Count;++h) {
    auto p=answer[h];
    std::cout<<train<<','<<test<<','<<pop<<','<<names[h]<<','<<p.work<<','
             <<p.visits-1+d.n<<','<<p.visits<<','<<p.skips<<','<<p.extra<<'\n';
  }
  std::cout<<std::flush;
  std::cerr<<train<<" -> "<<test<<" "<<pop<<" in "<<seconds(start)<<"s\n";
}
}
int main() {
  std::cout<<"train,test,pop,policy,candidates,labels,visits,later,extra_counts\n";
  for(std::string f:{"A","B"}) {
    Model model(shapes);
    evaluate(f,f,"all",model,true);
    for(std::string p:{"kept","all","lag"}) evaluate(f,f=="A"?"B":"A",p,model,false);
  }
}
