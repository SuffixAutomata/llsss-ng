#pragma once
#include "artifact.hpp"
namespace fragments {
struct Tables {
  W rule[1024][1024]{};
  W invert[1024]{};
  Tables(){
    Geo g=geom(8,3,10,"even","B36/S245");
    for(U a=0;a<1024;++a)for(U x=0;x<10;++x)
      if(!(a>>x&1))invert[a]|=W(15)<<(6*x);
    for(U a=0;a<1024;++a)for(U b=0;b<1024;++b){
      W v=0;
      for(U x=0;x<10;++x){
        U q=g.three(b,x);
        U m=g.mask(a,b,0,x,true);
        v|=W(m|(q<<4))<<(6*x);
      }
      // Halo x=10 can only be born on a 111 vertical outer column.
      v|=W((a&b)>>9)<<60;
      v|=W(b>>9)<<61;
      rule[a][b]=v;
    }
  }
  void compute(auto& v)const{
    for(U j=0;j<8;++j){
      W f=rule[v.a[j]][v.a[j+8]];
      if(j<5)f^=invert[v.a[11+j]];
      v.site[j]=f;
    }
  }
};
} // namespace fragments
