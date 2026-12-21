#pragma once
#include "even20_records.hpp"

namespace even20::edge {
using Id=unsigned;
constexpr Id unknown=~0U;
constexpr int phase[]={3,6,1,4,7,2,5,0};

// Bit zero is the mirror or the outside cell. At the outer edge,
// producing a birth in the dead halo is also forbidden.
template<unsigned W>
Id image(bool mirror,Id a,Id b,Id c) {
  if(!mirror && (a&b&c&1)) return unknown;
  auto expand=[&](Id x){return (x<<1)|(mirror && (x&1));};
  Id result=0;
  for(unsigned j=0;j<W-1;++j) {
    auto count=[&](Id x){return std::popcount((expand(x)>>j)&7U);};
    const bool alive=(b>>j)&1;
    const auto n=count(a)+count(b)+count(c)-alive;
    if(alive ? n==2 || n==4 || n==5 : n==3 || n==6) result|=1U<<j;
  }
  return result;
}
template<unsigned W> Id encode(Id x,bool mirror) {
  if(mirror) return x&((1U<<W)-1);
  Id y=0;
  for(unsigned j=0;j<W;++j) y|=((x>>(9-j))&1)<<j;
  return y;
}
} // namespace even20::edge
