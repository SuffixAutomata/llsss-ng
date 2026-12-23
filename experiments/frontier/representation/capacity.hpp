#pragma once
// At a recorded parent, cap how many choices can follow a letter
// without extending it. This is specific to Standard 3c/8 even 20.
#include "mass_count.hpp"

namespace repr::grid {
struct Capacity {
  static constexpr Word infinity=Word(1)<<30; // greater than both entire archived runs
  std::array<Word,4> n{};
  Word a1=0,a2=0,r=0;
  template<class State>
  Capacity(const Counts10& table,const Row* t,const State& state,U h) {
    auto at=[&](U i)->Rows {return *state.lists[(h+i)%8];};
    for(U i=1;i<=4;++i) n[i-1]=at(i).size();
    if(h>17) return;
    for(auto z:at(1)) {
      Word k=table.inverse(t[-10],t[-2],z).count();
      a1+=k;
      if(h<=14) for(auto y:at(4)) r+=k*table.inverse(t[-7],z,y).count();
    }
    if(h<=16) for(auto z:at(2)) a2+=table.inverse(t[-9],t[-1],z).count();
    require(a1<=1024 && a2<=1024 && r<=1024*1024,"bad disconnected counts");
  }
  // For one x hardcoded as the first symbol, count all possibilities
  // for the next m letters at the old domains. The final attempt need
  // not survive: membership already enforces its own update.
  Word layer(const Mass& x,U m) const {
    switch(m) {
      case 1: return n[0];
      case 2: return n[0]*n[1];
      case 3: return n[0]*n[1]*n[2];
      case 4: return n[0]*n[1]*n[2]*n[3];
      case 5: return n[0]*n[1]*n[2]*n[3]*x.inverse;
      case 6: return a1*n[1]*n[2]*n[3]*x.inverse;
      case 7: return a1*a2*n[2]*n[3]*x.inverse;
      case 8: return a1*a2*x.outgoing*n[3]*x.inverse;
      case 9: return r*a2*x.outgoing*x.inverse;
      case 10: return r*x.short_path();
      default: throw std::logic_error("unknown horizon");
    }
  }
  Word bound(const Mass& x,U h) const {
    // These two failures are definitely immediate in extend().
    if(!x.outgoing || !x.distinct) return 0;
    Word bill=0,choices=1;
    for(U m=1;m<24-h;++m) {
      choices=m<=10?layer(x,m):choices*1024;
      bill+=choices;
      if(!choices || bill>=infinity) break;
    }
    return std::min(bill,infinity);
  }
};
} // namespace repr::grid
