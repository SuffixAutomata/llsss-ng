#pragma once
// At the cut d=p-k rows BEFORE the one we want, the d explicit rows
// are all in today's past. Fix them to their known singleton values
// before doing any elimination. Only today's last 2p rows are read.
#include "queue.hpp"
namespace repr {
using Join=rlife::llsss::rows::LowerJoin;
template<U W> struct Rebuild {
  using Cycle=rlife::llsss::rows::ProjectedCycle<W>;
  using State=typename Cycle::State;
  const Cycle& cycle;
  const int p,k,d;
  typename Cycle::Payload start;
  std::array<State,6> stack;
  std::array<Row,18> past;
  explicit Rebuild(const Cycle& c,Geo g):cycle(c),p(g.p),k(g.k),d(p-k) {
    require(p<=9 && d<=5 && k<d && std::gcd(k,p)==1,"expected isolated wraps");
    for(int j=k;j<p;++j) start[j].resize(1);
  }
  State* build(const Row* y) {
    Row* t=past.data()+2*p;
    std::copy(y-2*p,y,past.begin());
    for(int j=0;j<d;++j) start[j+k][0]=t[j-d];
    cycle.load(stack[0],start);
    for(int j=0;j<d;++j) {
      int s=j+k; // k,...,p-1, ending at cut 0
      auto row=t+j-d;
      auto& xs=*stack[j].lists[s];
      if(xs.empty()) return nullptr;
      require(xs.size()==1 && xs.front()==*row,"modified known row");
      if(!cycle.extend(row,s,SIZE_MAX,stack[j],stack[j+1],*row)) return nullptr;
    }
    return &stack[d];
  }
};
} // namespace repr
