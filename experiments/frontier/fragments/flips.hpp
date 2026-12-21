#pragma once
#include "causal.hpp"
#include "observed.hpp"

namespace fragments {
constexpr U empty_id=UINT32_MAX,bits=50;

struct Dsu {
  vector<int> parent;
  explicit Dsu(U n):parent(n,-1){}
  U root(U x){
    U o=x;
    while(parent[o]>=0)o=parent[o];
    while(x!=o){U t=parent[x];parent[x]=o;x=t;}
    return o;
  }
  void join(U x,U y){
    x=root(x);y=root(y);
    if(x==y)return;
    if(parent[x]>parent[y])swap(x,y);
    parent[x]+=parent[y];parent[y]=x;
  }
};

// The archive itself is the universe throughout. Index its incidences
// after dropping one coordinate. There is no CA query on a missing edge.
struct Tail {
  W v=0;
  U a=empty_id,b=empty_id;
};
struct Ports {
  span<const Trial> a;
  vector<Tail> p;
  vector<U> key,owner;
  explicit Ports(span<const Trial> input):a(input),key(bit_ceil(a.size()*3/2),empty_id),
                                            owner(a.size()){
    p.reserve(a.size());
    for(U i=0;i<a.size();++i){
      W v=pack<Bits<1>>(a[i].path.data()+19,5,10).a[0];
      U h=slot(v);
      if(key[h]==empty_id){
        key[h]=p.size();p.push_back({v,i});
      }else{
        auto& t=p[key[h]];
        require(t.b==empty_id,"more than two fillings of one open end");t.b=i;
      }
      owner[i]=key[h];
    }
  }
  U slot(W v)const{
    U h=mix(v)&(key.size()-1);
    while(key[h]!=empty_id && p[key[h]].v!=v)h=(h+1)&(key.size()-1);
    return h;
  }
  bool same_past(U i,U j)const{return !memcmp(a[i].path.data(),a[j].path.data(),19*sizeof(R));}
  U literal(U i,U t)const {
    if(t==empty_id)return t;
    if(same_past(i,p[t].a))return p[t].a;
    if(p[t].b!=empty_id && same_past(i,p[t].b))return p[t].b;
    return empty_id;
  }
  U across(U i,U b,bool port)const{
    W y=p[port?i:owner[i]].v;
    U j=key[slot(y^(W(1)<<b))];
    return port?j:literal(i,j);
  }
};

struct Edit {
  W unique=0,literal=0,loops=0,cells=0,width=0,span=0;
  array<W,241> sizes{};
  void see(const Trial& a,const Trial& b,Influence& h){
    ++unique;
    array<R,24> mask{};
    U left=10,right=0,lo=24,hi=0,n=0;
    for(U i=0;i<24;++i)if(R v=a.path[i]^b.path[i]){
      mask[i]=v;left=min(left,U(countr_zero(v)));right=max(right,U(bit_width(v)));
      lo=min(lo,i);hi=i+1;n+=popcount(v);
    }
    ++sizes[n];span+=hi-lo;width+=right-left;cells+=n;
    if(n==1)++literal;
    else {
      auto info=h.analyze(mask);
      require(info.ports==1,"wrong tail distance");
      loops+=info.cyclic>0;
    }
  }
  void add(const Edit& b){
    unique+=b.unique;literal+=b.literal;loops+=b.loops;cells+=b.cells;
    width+=b.width;span+=b.span;
    for(U j=0;j<sizes.size();++j)sizes[j]+=b.sizes[j];
  }
  U quant(double q)const{
    W sum=0;
    for(U i=0;i<sizes.size();++i){sum+=sizes[i];if(sum>=q*unique)return i;}
    return 0;
  }
};
struct Links {
  vector<W> port,literal;
  array<Edit,bits> edits{};
  explicit Links(const Ports& g):port(g.p.size()),literal(g.a.size()){
    vector<array<Edit,bits>> local(omp_get_max_threads());
    #pragma omp parallel
    {
      Influence graph(even_geo());
      auto& v=local[omp_get_thread_num()];
      #pragma omp for schedule(dynamic,1024)
      for(U i=0;i<port.size();++i){
        const auto& t=g.p[i];
        W l=0,r=0,y=0;
        for(U b=0;b<bits;++b){
          U j=g.across(i,b,true);
          if(j==empty_id)continue;
          W bit=W(1)<<b;y|=bit;
          if(g.literal(t.a,j)!=empty_id)l|=bit;
          if(t.b!=empty_id && g.literal(t.b,j)!=empty_id)r|=bit;
          if(i<j && t.b==empty_id && g.p[j].b==empty_id)
            v[b].see(g.a[t.a],g.a[g.p[j].a],graph);
        }
        port[i]=y;literal[t.a]=l;
        if(t.b!=empty_id)literal[t.b]=r;
      }
    }
    for(auto& v:local)for(U b=0;b<bits;++b)edits[b].add(v[b]);
  }
};

inline W far(U b){
  W m=0;
  for(U j=0;j<bits;++j)
    if(b/10!=j/10 || abs(int(b)-int(j))>2)m|=W(1)<<j;
  return m;
}
} // namespace fragments
