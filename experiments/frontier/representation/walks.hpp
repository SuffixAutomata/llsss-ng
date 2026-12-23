#pragma once
#include "deduction.hpp"
#include "features.hpp"
namespace repr {
class Counter {
  const Table& rule;
  std::array<Rows,5> domains;
  std::array<std::vector<U>,5> start;
  std::array<List,5> arcs;
  std::vector<Word> prev,next;
public:
  explicit Counter(const Table& rule) : rule(rule) {}
  void count(const Row* r,const std::array<Rows,5>& lists,Feature& f) {
    f.product=1;
    f.fixed=0;
    U pivot=0;
    for(U k=0;k<5;++k) {
      auto xs=lists[k];
      domains[k]=xs;
      f.sizes[k]=xs.size();
      f.product*=xs.size();
      f.fixed+=xs.size()==1;
      U mask=0;
      for(auto x:xs) mask|=xs.front()^x;
      f.varying[k]=mask;
      if(f.sizes[k]<f.sizes[pivot]) pivot=k;
    }
    for(U k=0;k<5;++k) {
      auto& index=start[k];
      auto& edges=arcs[k];
      index.clear(); edges.clear();
      auto dest=domains[(k+3)%5];
      for(auto x:domains[k]) {
        index.push_back(edges.size());
        for(U j=0;j<dest.size();++j) {
          auto y=dest[j];
          int a=k;
          if(k<2 ? rule.direct(r[a-8],x,y) : rule.through(r[a-8],x,r[a-13],r[a-5],y))
            edges.push_back(j);
        }
      }
      index.push_back(edges.size());
      f.pairs[k]=edges.size();
    }
    f.cycles=0;
    for(U s=0;s<domains[pivot].size();++s) {
      prev.assign(domains[pivot].size(),0);
      prev[s]=1;
      for(U j=0,k=pivot;j<5;++j,k=(k+3)%5) {
        next.assign(domains[(k+3)%5].size(),0);
        const auto& index=start[k];
        const auto& edges=arcs[k];
        for(U a=0;a<prev.size();++a) if(prev[a])
          for(U i=index[a];i<index[a+1];++i)
            next[edges[i]]+=prev[a];
        std::swap(prev,next);
      }
      f.cycles+=prev[s];
    }
    require(f.cycles<=f.product,"too many cycles");
  }
};
} // namespace repr
