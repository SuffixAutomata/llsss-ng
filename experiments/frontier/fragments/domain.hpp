#pragma once
#include "factor.hpp"
namespace fragments {
// Count the natural join of every consecutive length-k projection of
// a fixed finite row relation. Counts only. No automaton is run.
inline U join_count(Slice d,U w,U k) {
  if(d.size()==1 || k>=w)return d.size();
  if(k==1) {
    U m=0;for(R x:d)m|=x^d.front();
    return 1u<<popcount(m);
  }
  constexpr U Max=1u<<14;
  struct DP {
    U seen[Max]{},val[2][Max]{},stamp[2][Max]{},t=0;
    U tag(){if(++t==0){*this=DP{};++t;}return t;}
  };
  static thread_local DP a;
  // stamp zero denotes an unvisited prefix. At each column we
  // only need the final k-1 bits, which overlap the next word.
  U mask=(1u<<k)-1,pre=mask>>1;
  U prev=a.tag();
  U n=0;
  for(U i=0;i<=w-k;++i){
    U cur=a.tag(),j=i&1;
    n=0;
    for(R x:d){
      U z=(x>>i)&mask;
      if(a.seen[z]==cur)continue;
      a.seen[z]=cur;
      U count=i?a.val[1-j][z&pre]:1;
      if(i)require(a.stamp[1-j][z&pre]==prev,"missing separator");
      U y=z>>1;
      if(a.stamp[j][y]!=cur){a.stamp[j][y]=cur;a.val[j][y]=0;}
      a.val[j][y]+=count;
      n+=count;
    }
    prev=cur;
  }
  return n;
}

constexpr U MAX_W=14;
struct DInfo {
  R n,vars,free,parts,largest,span,interleaved,byteslots,lits,rank,len;
  array<R,MAX_W+1> join{};
};

inline DInfo describe(Slice d,U w) {
  using B=Bits<1>;
  DInfo s{};
  s.n=d.size();
  if(d.size()==1){
    s.join.fill(1);s.len=1;s.byteslots=1;
    return s;
  }
  static thread_local vector<B> a;
  static thread_local vector<Factor<B>> f;
  a.resize(d.size());
  for(U i=0;i<d.size();++i)a[i].a[0]=d[i];
  B m=varying<B>(a);
  f.clear();
  factor<B>(a,m,f);
  s.vars=m.weight();s.lits=literals<B>(a,m);s.rank=rank2<B>(a,m);s.parts=f.size();
  U sum=0;
  for(auto [b,n]:f) {
    auto span=b.high()-b.low();
    s.free+=b.weight()==1;
    s.largest=max<U>(s.largest,b.weight());
    s.span=max<U>(s.span,span);
    // A different varying component is enclosed in this one's hull.
    W range=((W(1)<<b.high())-1)^((W(1)<<b.low())-1);
    s.interleaved|=bool(range&(m.a[0]^b.a[0]));
    sum+=n;
  }
  s.byteslots=sum;
  for(U k=1;k<=w;++k){
    U n=join_count(d,w,k);
    require(n>=d.size() && (k==1 || n<=s.join[k-1]),"invalid join count");
    s.join[k]=n;
    if(n==d.size()){
      s.len=k;
      for(++k;k<=MAX_W;++k)s.join[k]=n;
      break;
    }
  }
  return s;
}
} // namespace fragments
