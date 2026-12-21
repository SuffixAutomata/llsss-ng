#pragma once
#include "factor.hpp"

namespace fragments {
// A known input prefix, followed by h rows of observed alternatives.
// Mark a site if both truth values occur. A varying output at (i,x)
// depends only on the neighboring varying inputs at i-p-k,i-k,i+p-k.
// Port outputs have no defining equation within the recorded block.
// The graph is stored with arcs from output to inputs.
struct Feedback {
  U variables=0,ports=0,cyclic=0,components=0,largest=0,phase=0,upper=0;
  U singleton_inputs=0;
};
struct Influence {
  struct Cell {U start=0,low=0,component=0,degree=0;bool stacked=false;};
  Geo g;
  vector<Cell> graph;
  vector<U> todo;
  vector<vector<U>> loops;
  vector<U> cuts;
  U serial=0,count=0;
  span<const R> mask;
  Feedback stat;

  explicit Influence(Geo geometry):g(geometry){}
  template<class Visit>
  void inputs(U v,Visit visit)const{
    int x=v%g.w,t=v/g.w,p=g.p,k=g.k;
    // Reflection only duplicates a site already in the clipped interval.
    // Such multiplicities matter to the rule, not to structural dependence.
    U m=x==0?3u:(7u<<(x-1));
    for(int j:{t-p-k,t-k,t+p-k})if(j>=0 && j<int(mask.size())){
      U row=mask[j]&m;
      while(row){
        U u=j*g.w+countr_zero(row);row&=row-1;visit(u);
      }
    }
  }
  bool interior(U v)const{return v/g.w+g.slots()<mask.size();}
  template<bool details>
  void component(U v){
    auto& a=graph[v];
    a.start=a.low=++serial;a.stacked=true;
    todo.push_back(v);
    if(interior(v)){
      inputs(v,[&](U u){
        ++a.degree;
        auto& b=graph[u];
        if(!b.start){
          component<details>(u);
          a.low=min(a.low,b.low);
        }else if(b.stacked)a.low=min(a.low,b.start);
      });
      require(a.degree>0,"varying output without a varying parent");
      stat.singleton_inputs+=a.degree==1;
    }
    if(a.low!=a.start)return;
    ++count;
    if(todo.back()==v){
      a.stacked=false;a.component=count;todo.pop_back();return;
    }
    U n=0;
    array<U,10> frequency{};
    if constexpr(details)loops.emplace_back();
    while(true){
      auto u=todo.back();todo.pop_back();++n;
      graph[u].stacked=false;graph[u].component=count;
      ++frequency[u/g.w%g.p];
      if constexpr(details)loops.back().push_back(u);
      if(u==v)break;
    }
    // Every arc advances by -k mod p. With coprime velocity and
    // period any cycle uses every phase. Cut the cheapest in each SCC.
    auto m=min_element(frequency.begin(),frequency.begin()+g.p);
    require(*m>0,"cycle omits a phase");
    ++stat.components;stat.cyclic+=n;stat.largest=max(stat.largest,n);
    stat.upper+=*m;
    if constexpr(details)for(auto u:loops.back())
      if(u/g.w%g.p==U(m-frequency.begin()))cuts.push_back(u);
  }
  template<bool details=false>
  Feedback analyze(span<const R> varying) {
    mask=varying;
    require(gcd(g.p,g.k)==1 && g.k>0 && g.k<g.p && g.p<=10,"unsupported phase cycle");
    serial=count=0;todo.clear();loops.clear();cuts.clear();stat={};
    graph.assign(mask.size()*g.w,Cell{});
    array<U,10> sizes{};
    for(U i=0;i<mask.size();++i){
      U m=mask[i];stat.variables+=popcount(m);
      if(i+g.slots()>=mask.size())stat.ports+=popcount(m);
      else sizes[i%g.p]+=popcount(m);
      while(m){
        U v=i*g.w+countr_zero(m);m&=m-1;
        if constexpr(details)if(!interior(v))cuts.push_back(v);
        if(!graph[v].start)component<details>(v);
      }
    }
    stat.phase=*min_element(sizes.begin(),sizes.begin()+g.p);
    require(stat.upper<=stat.phase && stat.cyclic<=stat.variables-stat.ports,
            "feedback exceeds global phase bound");
    if constexpr(details){
      require(cuts.size()==stat.upper+stat.ports,"wrong feedback count");
      // Independently check that the selected variables hit all cycles.
      vector<uint8_t> seen(graph.size());
      for(U x:cuts)seen[x]=2;
      auto verify=[&](auto& self,U v)->void{
        require(seen[v]!=1,"cycle remaining");
        if(seen[v]==2)return;
        seen[v]=1;
        inputs(v,[&](U u){self(self,u);});
        seen[v]=2;
      };
      for(U i=0;i<graph.size();++i)if(graph[i].start)verify(verify,i);
    }
    return stat;
  }
};
} // namespace fragments
