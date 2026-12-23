#pragma once
// Link observed partial assignments to their extensions by single
// rows or chains. Store the costs only for the active backward band.
#include "cuts.hpp"

namespace repr {
struct Arc {
  U first,after,column,length;
  bool two;
  std::vector<U> parent;
};
template<class Cost> struct Partition {
  std::vector<Arc> moves;
  std::vector<Arc*> incoming;
  std::vector<U> examples;
  std::vector<Cost> costs;
  bool reaches=false;
};

template<class Cost> struct Topology {
  const Cohort& d;
  Terrain sky;
  bool period;
  unsigned band;
  std::vector<Partition<Cost>> parts{shapes};
  bool allowed(const Shape& a) const {
    if(a.peak>sky.maxq) return false;
    if(!period) return true;
    U low=3,high=0;
    for(U i=0;i<8;++i) {
      if(!a.q[i] && !a.q[next_phase(i)] && !a.q[previous(i)]) return false;
      low=std::min(low,a.pos[i]/8);high=std::max(high,a.pos[i]/8);
    }
    return high-low<=1;
  }
  Topology(const Cohort& data,U limit,bool stop=false,bool chains=false)
      :d(data),sky(limit),period(stop),band(chains?5:1) {
    parts.back().reaches=true;
    for(int k=23;k>=0;--k) for(U m:sky.levels[k]) {
      auto& a=sky.cuts[m];
      if(!allowed(a)) continue;
      auto& z=parts[m];
      a.moves([&](U s,U after,U length){
        if((!chains && length>1) || !parts[after].reaches) return;
        U end=s;
        for(U j=1;j<length;++j) end=next_phase(end);
        z.moves.push_back({m,after,a.pos[s],length,a.q[end]>1,{}});
        if(length==1) z.reaches=true;
      });
      if(z.reaches) {
        // Try the earliest available individual row first.
        std::ranges::sort(z.moves,{},&Arc::column);
        for(auto& e:z.moves) parts[e.after].incoming.push_back(&e);
      }
    }
    require(parts[0].reaches,"no complete path");
  }
  void collect(U m,std::vector<U>& temp) {
    sky.make(d,m,temp);
    auto& a=sky.cuts[m];
    auto& z=parts[m];
    if(!z.reaches) return;
    z.examples.reserve(a.n);
    for(U i=0;i<d.n;++i) if(a.at(i)==i) z.examples.push_back(i);
    require(z.examples.size()==a.n,"inconsistent partition");
    for(auto e:z.incoming) {
      e->parent.resize(a.n);
      auto& ancestor=sky.cuts[e->first];
      for(U i=0;i<a.n;++i) e->parent[i]=ancestor.at(z.examples[i]);
    }
  }
  template<class Solver> Cost optimize(Solver solve) {
    #pragma omp parallel
    {
      std::vector<U> temp;
      for(U h=0;h<=24;++h) {
        #pragma omp for schedule(dynamic,1)
        for(U i=0;i<sky.levels[h].size();++i) collect(sky.levels[h][i],temp);
        #pragma omp single
        if(h>=band) for(auto m:sky.levels[h-band]) std::vector<U>().swap(sky.cuts[m].group);
      }
      #pragma omp single
      for(U h=25-band;h<=24;++h) for(auto m:sky.levels[h]) std::vector<U>().swap(sky.cuts[m].group);
      for(int h=24;h>=0;--h) {
        #pragma omp for schedule(dynamic,1)
        for(U i=0;i<sky.levels[h].size();++i) solve(sky.levels[h][i],temp);
        #pragma omp single
        if(h+int(band)<=24) for(auto m:sky.levels[h+band]) {
          std::vector<Cost>().swap(parts[m].costs);
          std::vector<U>().swap(parts[m].examples);
        }
      }
    }
    return parts[0].costs[0];
  }
};
} // namespace repr
