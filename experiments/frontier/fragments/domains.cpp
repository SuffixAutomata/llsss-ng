#include "domain.hpp"
using namespace fragments;

struct Stats {
  W lists=0,values=0,variables=0,factors=0,literals=0,rank=0,free=0,largest=0,span=0,
    slots=0,product=0,pvalues=0,inter=0;
  array<W,MAX_W+1> joined{},exact{},exact_values{};
  void add(const DInfo& v,W n=1) {
    lists+=n;values+=v.n*n;
    variables+=v.vars*n;factors+=v.parts*n;literals+=v.lits*n;rank+=v.rank*n;
    free+=v.free*n;largest+=v.largest*n;span+=v.span*n;
    slots+=v.byteslots*n;
    if(v.parts>=2){product+=n;pvalues+=v.n*n;}
    inter+=v.interleaved*n;
    for(U k=1;k<=MAX_W;++k){
      joined[k]+=n*v.join[k];
      exact[k]+=n*(v.len<=k);
      exact_values[k]+=n*v.n*(v.len<=k);
    }
  }
  void emit(ostream& f,ostream& j,string cohort,U lo,U w)const{
    if(lists==0)return;
    csv(f,cohort,lo,lists,values,variables,literals,rank,free,factors,product,pvalues,inter,
        largest,span,slots);
    for(U k=1;k<=w;++k)csv(j,cohort,lo,k,lists,values,exact[k],exact_values[k],joined[k]);
  }
};

constexpr U lo[]={0,1,2,3,4,8,16,32,64,128,256};
constexpr U K=size(lo);
int main(int argc,char** argv) {
  require(argc==3,"usage: domains scratch_index output_prefix");
  Tree t(argv[1]);string name=argv[2];
  const Geo g=t.g;
  vector<DInfo> info(t.dom.size());
  #pragma omp parallel for schedule(dynamic,1024)
  for(U i=0;i<t.dom.size();++i)info[i]=describe(t.dom[i],g.w);
  ofstream f(name+".domains.csv"),j(name+".loss.csv");
  csv(f,"cohort","min_size","lists","values","varying","literals","rank","free","factors",
      "split_lists","split_values","interleaved","max_bits","max_span","factor_values");
  csv(j,"cohort","min_size","width","lists","values","exact_lists","exact_values","joined_values");
  auto cohort=[&](string tag,auto body){
    array<Stats,K> stats{};
    body([&](U id,W n){
      auto& a=info[id];
      U bin=upper_bound(begin(lo),end(lo),a.n)-begin(lo)-1;
      stats[bin].add(a,n);
      stats[0].add(a,n);
    });
    for(U i=0;i<K;++i)stats[i].emit(f,j,tag,lo[i],g.w);
  };
  cohort("dictionary",[&](auto add){
    for(U i=0;i<info.size();++i)add(i,1);
  });
  vector<U> freq(t.dom.size(),0);
  vector<pair<U,U>> levels;
  for(U i=0;i<t.tips.size();){
    U h=t.depth(t.tips[i].id),l=i;
    while(i<t.tips.size() && t.tips[i].id<t.level[h+1]){
      auto& tip=t.tips[i];
      if(i==l||tip.id!=t.tips[i-1].id)
        for(U x=0;x<g.slots();++x)++freq[tip.d[x]];
      ++i;
    }
    if(i-l>=10000)levels.emplace_back(l,i);
  }
  cohort("tips",[&](auto add){for(U i=0;i<info.size();++i)if(freq[i])add(i,freq[i]);});
  for(auto [l,r]:levels){
    cohort(to_string(t.depth(t.tips[l].id)),[&](auto add){
      for(U i=l;i<r;++i){
        auto& tip=t.tips[i];
        if(i>l && t.tips[i-1].id==tip.id)continue;
        for(U x=0;x<g.slots();++x)add(tip.d[x],1);
      }
    });
  }
}
