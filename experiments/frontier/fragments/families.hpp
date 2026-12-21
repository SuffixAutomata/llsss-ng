#pragma once
#include "factor.hpp"

namespace fragments {
struct Totals {
  W groups=0,size=0,variable=0,prod=0,split=0,entries=0,free=0,primes=0,
    literals=0,rank=0,largest=0,across=0,cross_row=0,across_cells=0;
  Totals& operator+=(const Totals& a){
    groups+=a.groups;size+=a.size;variable+=a.variable;prod+=a.prod;
    split+=a.split;entries+=a.entries;free+=a.free;primes+=a.primes;
    literals+=a.literals;rank+=a.rank;largest+=a.largest;across+=a.across;
    cross_row+=a.cross_row;across_cells+=a.across_cells;
    return *this;
  }
  template<class B>
  void update(span<const B> a,U w) {
    ++groups;
    size+=a.size();
    if(a.size()==1){++entries;return;}
    auto m=varying(a);
    variable+=m.weight();
    static thread_local vector<Factor<B>> v;
    v.clear();
    factor(a,m,v);
    if(v.size()>1){++prod;split+=a.size();}
    primes+=v.size();
    U mx=0,over=0,xr=0;
    W check=1;
    for(auto [mask,k]:v){
      mx=max(mx,mask.weight());entries+=k;check*=k;
      free+=mask.weight()==1;
      if(mask.low()/w!=(mask.high()-1)/w){
        ++xr;across_cells+=mask.weight();
        if(v.size()>1)++over;
      }
    }
    require(check==a.size(),"factor product mismatch");
    largest+=mx;
    across+=over>0;cross_row+=xr>0;
    literals+=fragments::literals(a,m);rank+=rank2(a,m);
  }
  void emit(ostream& out,string s,U d,U lo)const {
    if(groups)csv(out,s,d,lo,groups,size,variable,prod,split,entries,free,primes,literals,rank,
                  largest,across,cross_row,across_cells);
  }
};
constexpr U bins[]={1,2,3,4,8,16,32,64,128,256,1024,4096,16384,65536};
struct Bins {
  array<Totals,size(bins)> a{};
  template<class B>
  void update(span<const B> r,U w) {
    auto i=upper_bound(begin(bins),end(bins),r.size())-begin(bins)-1;
    a[i].update(r,w);
  }
  void add(const Bins& v) {for(U i=0;i<a.size();++i)a[i]+=v.a[i];}
  void emit(ostream& out,string s,U d)const {
    for(U i=0;i<a.size();++i)a[i].emit(out,s,d,bins[i]);
  }
};

template<class B>
B pack(const R* rows,U d,U w) {
  require(d*w<=8*sizeof(B),"group too long");
  B b;
  for(U i=0;i<d;++i)b.put(w*i,rows[i]);
  return b;
}

// A reference to a range with identical ancestor. Bounds are half-open.
struct Range{ U l,r; };
inline vector<Range> families(const Tree& t,U h,U d) {
  vector<Range> r;
  U l=t.level[h],end=t.level[h+1];
  while(l<end){
    U key=t.up(l,d),next=l+1;
    while(next<end && t.up(next,d)==key)++next;
    r.push_back({l,next});l=next;
  }
  return r;
}

using Trial=even20::Trial;
inline vector<Range> families(span<const Trial> data,U d) {
  vector<Range> r;
  for(U l=0;l<data.size();){
    U end=l+1;
    while(end<data.size() && !memcmp(data[l].path.data(),data[end].path.data(),(24-d)*sizeof(R)))++end;
    r.push_back({l,end});l=end;
  }
  return r;
}
} // namespace fragments
