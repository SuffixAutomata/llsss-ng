#pragma once
#include "observed.hpp"

namespace fragments {
// Same definition as ../phase_diagram.cpp. Jointly compile all variable
// orders for an already observed relation by subset dynamic programming.
struct View { U n=0; vector<U> id; };
struct Diagram {
  struct Cost {
    W nodes=0;array<W,8> edges{};
  };
  U d,N,F;
  vector<View> v;
  vector<Cost> price;
  explicit Diagram(U dims,U rows):d(dims),N(rows),F((1u<<dims)-1),v(F+1),price(F){
    require(d<=8,"too many parts");
    v[0].n=1;
  }
  template<class T>
  void column(U j,T f){
    auto& x=v[1<<j];
    x.id.resize(N);
    U maxval=0;
    for(U i=0;i<N;++i){x.id[i]=f(i);maxval=max(maxval,x.id[i]);}
    if(maxval<(1u<<18)){
      vector<U> table(maxval+1);
      for(auto& a:x.id){
        if(!table[a])table[a]=++x.n;
        a=table[a]-1;
      }
    }else{
      unordered_map<U,U> labels;
      for(auto& a:x.id)a=labels.try_emplace(a,labels.size()).first->second;
      x.n=labels.size();
    }
  }

  void project(U m){
    auto& dest=v[m];
    U bit=m&-m;
    for(U z=m;z;z&=z-1)if(v[m^(z&-z)].n>v[m^bit].n)bit=z&-z;
    auto& a=v[m^bit];auto& b=v[bit];
    if(a.n==N){dest.n=N;return;}
    dest.id.resize(N);
    U n=0;
    W size=W(a.n)*b.n;
    if(size<=N*2) {
      vector<U> t(size);
      for(U i=0;i<N;++i){
        U& slot=t[a.id[i]*b.n+b.id[i]];
        if(!slot)slot=++n;
        dest.id[i]=slot-1;
      }
    }else{
      vector<U> t(bit_ceil(N*3/2+1),UINT32_MAX);
      for(U i=0;i<N;++i){
        U x=a.id[i],y=b.id[i];
        U r=mix((W(x)<<32)|y)&(t.size()-1);
        while(t[r]!=UINT32_MAX && (a.id[t[r]]!=x || b.id[t[r]]!=y))r=(r+1)&(t.size()-1);
        if(t[r]==UINT32_MAX){t[r]=i;dest.id[i]=n++;}
        else dest.id[i]=dest.id[t[r]];
      }
    }
    dest.n=n;
    if(n==N)vector<U>().swap(dest.id);
  }
  // Once A has been assigned, a node is an exact set of values
  // on its complement. Count one edge per distinct next symbol.
  void score(U m) {
    auto& cost=price[m];
    const auto& a=v[m];const auto& b=v[F^m];
    if(a.n==N || b.n==N){
      cost.nodes=a.n==N?b.n:a.n;
      for(U j=0;j<d;++j)if(!(m>>j&1))
        cost.edges[j]=a.n==N?b.n:v[m|(1u<<j)].n;
      return;
    }
    vector<U> starts(a.n+1),suffix(N),orig(b.n);
    for(auto x:a.id)++starts[x];
    partial_sum(starts.begin(),starts.end(),starts.begin());
    for(U i=0;i<N;++i){
      suffix[--starts[a.id[i]]]=b.id[i];orig[b.id[i]]=i;
    }
    array<vector<U>,8> seen;
    for(U j=0;j<d;++j)if(!(m>>j&1))seen[j].resize(v[1u<<j].n);
    vector<U> table(bit_ceil(2*a.n),UINT32_MAX);
    for(U x=0;x<a.n;++x){
      auto begin=suffix.begin()+starts[x],end=suffix.begin()+starts[x+1];
      sort(begin,end);
      W h=end-begin;
      for(auto it=begin;it!=end;++it)h=(h+*it+31)*0x9e3779b97f4a7c15ULL;
      U slot=mix(h)&(table.size()-1);
      while(table[slot]!=UINT32_MAX){
        U y=table[slot];
        if(equal(begin,end,suffix.begin()+starts[y],suffix.begin()+starts[y+1]))break;
        slot=(slot+1)&(table.size()-1);
      }
      if(table[slot]!=UINT32_MAX)continue;
      table[slot]=x;++cost.nodes;
      for(U j=0;j<d;++j)if(!(m>>j&1)){
        auto& id=v[1u<<j].id;
        for(auto it=begin;it!=end;++it){
          U& stamp=seen[j][id[orig[*it]]];
          if(stamp!=x+1){stamp=x+1;++cost.edges[j];}
        }
      }
    }
  }
  void finish(ostream& out,string name,string type,int phase){
    for(U k=2;k<=d;++k){
      #pragma omp parallel for schedule(dynamic,1)
      for(U m=1;m<=F;++m)if(U(popcount(m))==k)project(m);
    }
    require(v[F].n==N,"non-injective coordinates");
    #pragma omp parallel for schedule(dynamic,1)
    for(U m=0;m<F;++m)score(m);
    vector<U> order(d),best;
    iota(order.begin(),order.end(),0);
    W min_arcs=~W(0),min_nodes=0,first=0,max_arcs=0,trials=0;
    do{
      U m=0;W arcs=0,nodes=1;
      for(auto j:order){
        arcs+=price[m].edges[j];nodes+=price[m].nodes;m|=1u<<j;
      }
      if(!trials++)first=arcs;
      max_arcs=max(max_arcs,arcs);
      if(arcs<min_arcs){min_arcs=arcs;min_nodes=nodes;best=order;}
    }while(next_permutation(order.begin(),order.end()));
    string p;
    for(auto j:best)p+=char('0'+j);
    csv(out,name,type,phase,N,trials,first,max_arcs,min_nodes,min_arcs,p);
    out.flush();
  }
};
} // namespace fragments
