#pragma once
// Independent four-state forward counter for one physical row. Each
// state is the pair of neighboring input cells straddling the next
// column. The bit on the far side of the open boundary is zero.
#include "tape.hpp"
#include "../fragments/artifact.hpp"
namespace repr {
struct InverseCount {
  fragments::Geo g;
  std::vector<Row> log_size;
  explicit InverseCount(fragments::Geo geometry) : g(geometry),log_size((1U<<g.w)+1) {
    require(g.mirror==1 || g.mirror==2,"expected symmetric strip");
    for(U i=1;i<log_size.size();++i) log_size[i]=std::lround(64*std::log2(i));
  }
  U count(Row a,Row b,Row target) const {
    const U m=g.mask(a,b,target,0,false);
    U f[4];
    for(U pair=0;pair<4;++pair) {
      U left=g.mirror==1 ? pair>>1 : pair&1;
      f[pair]=m>>(std::popcount(pair)+left)&1;
    }
    for(U x=1;x<g.w-1;++x) {
      const U allowed=g.mask(a,b,target,x,false);
      const U v0=(allowed&1 ? f[0]:0)+(allowed&2 ? f[1]:0);
      const U v1=(allowed&2 ? f[2]:0)+(allowed&4 ? f[3]:0);
      const U v2=(allowed&2 ? f[0]:0)+(allowed&4 ? f[1]:0);
      const U v3=(allowed&4 ? f[2]:0)+(allowed&8 ? f[3]:0);
      f[0]=v0; f[1]=v1; f[2]=v2; f[3]=v3;
    }
    U last=g.mask(a,b,target,g.w-1,false),halo=g.mask(a,b,target,g.w,false);
    U n=0;
    for(U pair=0;pair<4;++pair)
      if((last>>std::popcount(pair)&1) && (halo>>(pair>>1)&1)) n+=f[pair];
    return n;
  }
  U operator()(const Row* t) const {
    const int p=g.p,k=g.k;
    return log_size[count(t[-2*p],t[-p],t[k-p])];
  }
};
} // namespace repr
