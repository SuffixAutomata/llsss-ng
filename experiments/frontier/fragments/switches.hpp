#pragma once
#include "artifact.hpp"

namespace fragments {
// Given two recorded assignments with a common past, one switch per
// differing cell chooses the first or second value. Merging switches
// only restricts the combinations. The checked equations continue to
// hold under every independent choice of the final switches.
struct Switches {
  static constexpr U limit=256;
  int group[limit]{};
  U parts=0,atoms=0;
  void insert(U id){
    require(id<limit && !group[id],"duplicate edit");
    group[id]=-1;++atoms;++parts;
  }
  U root(U i){
    require(group[i]!=0,"unknown edit");
    while(group[i]>0)i=group[i]-1;
    return i;
  }
  void join(U a,U b) {
    a=root(a);b=root(b);
    if(a==b)return;
    if(group[a]>group[b])swap(a,b);
    group[a]+=group[b];group[b]=a+1;--parts;
  }
  U size(U i){return -group[root(i)];}
};

// Each local transition is encoded as (neighbor sum + 9*center +
// 18*output). A switch adds a signed change to this integer. Repeated
// mirror inputs are included with their actual multiplicities.
struct Guards {
  Geo g;
  W invalid=0;
  explicit Guards(Geo geometry):g(geometry){
    require(g==geom(8,3,10,"even","B36/S245"),"E20 switches only");
    for(U i=0;i<36;++i)if(g.value(i/9%2,i%9)!=int(i/18))invalid|=W(1)<<i;
  }

  void check(Switches& basic,Switches& reduced,const R* a,const R* b,int t,int x)const{
    U ids[10],n=0,first=0;
    int diff[10];
    auto add=[&](int row,int col,int weight){
      if(col==10 || col==11)return;
      if(col==-1)col=0; // even reflection
      int sign=int(b[row]>>col&1)-int(a[row]>>col&1);
      if(!sign)return;
      require(row>=0,"different past");
      U id=10*row+col;
      if(!n)first=id;
      else basic.join(first,id);
      U r=reduced.root(id),k=0;
      while(k<n && ids[k]!=r)++k;
      if(k==n){ids[n]=r;diff[n++]=0;}
      diff[k]+=sign*weight;
    };
    for(int j=-1;j<=1;++j){
      add(t-16,x+j,1);add(t-8,x+j,j?1:9);add(t,x+j,1);
    }
    add(t-5,x,18);
    if(n<=1)return;
    int center=g.bit(a[t-8],x);
    int sum=g.three(a[t-16],x)+g.three(a[t-8],x)+g.three(a[t],x)-center;
    U state=sum+9*center+18*g.bit(a[t-5],x);
    W reachable=W(1)<<state;
    U count=0;
    for(U j=0;j<n;++j)if(diff[j]){
      // All subset sums at just this cell, represented in 36 bits.
      auto v=diff[j];
      reachable|=v>0?reachable<<v:reachable>>(-v);
      ids[count++]=ids[j];
    }
    if(reachable&invalid){
      // Conservative for higher-arity interactions. Tying every
      // non-neutral component restores one of the recorded triples.
      require(count>=2,"endpoint violates a recorded equation");
      for(U j=1;j<count;++j)reduced.join(ids[0],ids[j]);
    }
  }
  void extend(Switches& basic,Switches& reduced,const R* a,const R* b,int t)const{
    U delta=a[t]^b[t];
    for(U m=delta;m;m&=m-1){
      U id=10*t+countr_zero(m);
      basic.insert(id);reduced.insert(id);
    }
    U m=delta|(a[t-16]^b[t-16])|(a[t-8]^b[t-8]);
    U active=m|(m>>1)|(m<<1)|(a[t-5]^b[t-5]);
    for(;active;active&=active-1)check(basic,reduced,a,b,t,countr_zero(active));
  }
};
} // namespace fragments
