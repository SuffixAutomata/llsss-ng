#pragma once
#include "relation.hpp"
namespace fragments {
// Two cells per phase, constant across periods. Input neighborhoods
// span at most two columns, input-to-output distance is at most one.
// Hence a change by at most one along phase order preserves separation.
inline vector<Seam> shapes(Geo g,U d) {
  require(g.p==8 && g.k==3 && g.w==10,"balanced E20 cuts only");
  vector<Seam> a;
  for(U code=0;code<6561;++code){
    int delta[8]{},sum=0,shift=0;
    U c=code;
    for(int i=0;i<8;++i){
      delta[i]=int(c%3)-1;c/=3;
      shift+=delta[i];sum+=shift;
    }
    if(shift!=0 || sum%8)continue;
    int x=4-sum/8;
    array<U,8> start{};
    bool ok=true;
    for(U i=0;i<8;++i){
      x+=delta[i];
      start[(3*i)%8]=x;
      ok&=x>=1 && x<=7;
    }
    if(!ok)continue;
    auto b=make_seam(10,d,start,2);
    require(b.left.weight()==b.right.weight() && b.left.weight()==4*d,"unbalanced cut");
    for(U i=0;i<8;++i)require(abs(int(start[i])-int(start[(i+3)%8]))<=1,
                              "phase distance too large");
    a.push_back(b);
  }
  require(a.size()==141,"missing shape");
  return a;
}

} // namespace fragments
