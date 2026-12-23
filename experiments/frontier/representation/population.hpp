#pragma once
#include "language.hpp"
#include <random>

namespace language {
// The first n keys are all attempted probes in lexical order.
// The remaining keys are physically witnessed prefixes outside
// the attempted set. No outside value is assigned a probe outcome.
struct Population {
  U n;
  std::vector<Key> words;
  std::vector<even20::Row> work;
  std::vector<bool> kept,lag,cap;
  explicit Population(std::string name) {
    auto t=fragments::trials(name);
    auto p=fragments::recorded_keys(name);
    n=t.size();
    std::vector<char> used(p.size());
    for(auto& v:t) {
      auto x=fragments::key(v);
      auto it=std::lower_bound(p.begin(),p.end(),x);
      bool hit=it!=p.end() && *it==x;
      if(hit) used[it-p.begin()]=1;
      words.push_back(x);
      work.push_back(v.probe);
      kept.push_back(v.alive);
      cap.push_back(v.capped);
      lag.push_back(hit);
      require(!v.alive || hit,"retained outside physical relation");
    }
    for(U j=0;j<p.size();++j) if(!used[j]) {
      words.push_back(p[j]);lag.push_back(1);work.push_back(0);
    }
  }
  std::vector<char> classes(std::string name) const {
    auto size=name=="physical" ? words.size() : n;
    bool future=name=="physical" || name=="in16" || name=="random16";
    std::vector<char> y(size);
    for(U i=0;i<size;++i)
      y[i]=future ? !lag[i] : kept[i];
    if(name=="random40" || name=="random16") {
      std::mt19937 rng(593);
      std::shuffle(y.begin(),y.end(),rng);
    }
    return y;
  }
};

struct Coordinates {
  fragments::Diagram d;
  explicit Coordinates(const std::vector<Key>& words) : d(5,words.size()) {
    for(U j=0;j<5;++j) d.column(j,[&](U i){return words[i][j];});
    for(int k=2;k<=5;++k) {
      #pragma omp parallel for schedule(dynamic,1)
      for(U m=1;m<=full;++m) if(std::popcount(m)==k) d.project(m);
    }
    require(d.v[full].n==words.size(),"nonunique members");
  }
  U id(U m,U i) const {return m==0 ? 0 : d.v[m].n==d.N?i:d.v[m].id[i];}
  U count(U m) const {return d.v[m].n;}
};
} // namespace language
