// Different physical cuts for different branches. The dynamic program
// uses the archived roster to price the best possible order. The greedy
// controls inspect only current (one- or two-output) inverse counts.
#include "fibers.hpp"
#include "policy_graph.hpp"

namespace {
using namespace repr;
enum Metric : U { Labels, One, Two, Folded, Possible, Limited, Greedy, Ratio2, Ratio4, GreedyLabels,
                  Ratio2Labels, Ratio4Labels, Size };
using Cost=std::array<U,Size>;
struct Backward:Topology<Cost> {
  const Chains& chain;
  Backward(const Cohort& data,const Chains& c,U limit,bool stop=false)
      :Topology(data,limit,stop,true),chain(c) {}
  void solve(U m,std::vector<U>& slot) {
    auto& z=parts[m];
    if(!z.reaches) return;
    U n=z.examples.size();
    z.costs.resize(n);
    if(m==shapes-1) return;
    slot.resize(d.n);
    for(U i=0;i<n;++i) {
      slot[z.examples[i]]=i;
      z.costs[i].fill(none);
    }
    struct GreedyCost {U first,least;};
    std::vector<GreedyCost> pick(n);
    using Aggregate=std::array<Word,Size>;
    std::vector<Aggregate> sum(n);
    U choices=0;
    for(auto& e:z.moves) {
      auto& v=parts[e.after];
      auto rows=v.costs.size();
      require(e.parent.size()==rows && rows,"bad child list");
      std::fill(sum.begin(),sum.end(),Aggregate{});
      bool single=e.length==1;
      for(U k=0;k<rows;++k) {
        auto& target=sum[slot[e.parent[k]]];
        auto& src=v.costs[k];
        for(U h=0;h<Size;++h) target[h]+=src[h];
        ++target[Labels]; ++target[Folded];
        for(U h=GreedyLabels;h<=Ratio4Labels;++h) ++target[h];
      }
      for(U i=0;i<n;++i) {
        U id=z.examples[i];
        U one=chain.number(d,e.column,e.length,id,false);
        U two=e.two ? chain.number(d,e.column,e.length,id,true) : one;
        auto& ans=z.costs[i];
        Cost s;
        for(U j=0;j<Size;++j) {
          require(sum[i][j]<none-1024,"cost overflow");
          s[j]=sum[i][j];
        }
        ans[Folded]=std::min(ans[Folded],s[Folded]);
        ans[Possible]=std::min(ans[Possible],s[Possible]+one);
        ans[Limited]=std::min(ans[Limited],s[Limited]+two);
        if(!single) continue;
        ans[Labels]=std::min(ans[Labels],s[Labels]);
        ans[One]=std::min(ans[One],s[One]+one);
        ans[Two]=std::min(ans[Two],s[Two]+two);
        auto& a=pick[i];
        if(!choices) {
          a.first=two;a.least=none;
        }
        if(a.least>two) {
          a.least=two;
          ans[Greedy]=two+s[Greedy];
          ans[GreedyLabels]=s[GreedyLabels];
          // If the best offered value meets a threshold, use it.
          // Otherwise retain the earliest row with its own continuation.
          for(U h=1;h<=2;++h) if(!choices || (two<<h)<=a.first) {
            ans[Greedy+h]=two+s[Greedy+h];
            ans[GreedyLabels+h]=s[GreedyLabels+h];
          }
        }
      }
      choices+=single;
      std::vector<U>().swap(e.parent);
    }
    require(choices,"no single-row transition");
    for(auto& x:z.costs) {
      require(x[Folded]<=x[Labels] && x[Labels]<=x[Two] && x[Two]<=x[One] &&
              x[Limited]<=x[Two] && x[Limited]<=x[Possible] &&
              x[Labels]<=x[GreedyLabels] && x[Two]<=x[Greedy],"bad dynamic costs");
    }
  }
  Cost optimize() {
    return Topology::optimize([&](U id,std::vector<U>& temp){solve(id,temp);});
  }
};
}
int main(int argc,char** argv) {
  require(argc==3,"adaptive A|B all|lag|kept");
  std::string tag=std::string(argv[1])+"."+argv[2];
  Cohort d(argv[1],argv[2],true);
  Chains chain(d,true);
  chain.disk(false,tag);
  std::cout<<"policy,labels,one,two,folded,possible,limited,greedy,ratio2,ratio4,"
              "greedy_labels,ratio2_labels,ratio4_labels\n";
  for(U j:{0,1,2}) {
    auto start=Clock::now();
    auto answer=Backward(d,chain,std::max(1u,j),!j).optimize();
    std::cout<<j;
    for(auto x:answer) std::cout<<','<<x;
    std::cout<<'\n'<<std::flush;
    std::cerr<<tag<<' '<<j<<" in "<<seconds(start)<<"s\n";
  }
}
