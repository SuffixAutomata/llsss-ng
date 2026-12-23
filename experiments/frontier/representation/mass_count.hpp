#pragma once
// Count the preimages of a 10-bit target. Each end has five outputs
// and needs six inputs from the last row. Count by the same two
// overlap bits at both ends, then take a dot product of length four.
#include "row_mass.hpp"
#include "../fragments/artifact.hpp"
namespace repr {
class Counts10 {
  using Counts=std::array<Byte,4>;
  using Projection=rlife::llsss::rows::Projection<16>;
  const Projection& base;
  std::array<std::vector<Counts>,2> table;
  struct Answer {
    U value;
    U count() const {return value;}
  };
public:
  explicit Counts10(const Projection& op):base(op) {
    const auto g=fragments::geom(8,3,10,"even","B36/S245");
    for(U side=0;side<=1;++side) {
      auto& wing=table[side];wing.resize(1<<17);
      for(U a=0;a<64;++a) for(U b=0;b<64;++b) for(U c=0;c<64;++c) {
        const U offset=4*side;
        U y=0;
        for(U j=0;j<5+side;++j) {
          int x=5*side+j;
          int live=g.bit(b<<offset,x);
          int n=g.three(a<<offset,x)+g.three(b<<offset,x)+g.three(c<<offset,x)-live;
          y|=g.value(live,n)<<j;
        }
        if(y<32) ++wing[a<<11|b<<5|y][side?c&3:c>>4];
      }
    }
  }
  Answer inverse(Row a,Row b,Row y) const {
    auto& l=table[0][(a&63)<<11|(b&63)<<5|(y&31)];
    auto& r=table[1][(a>>4)<<11|(b>>4)<<5|(y>>5)];
    U n=0;
    for(U i=0;i<4;++i) n+=l[i]*r[i];
    return {n};
  }
  template<class Fn>
  void materialize(Row t,Rows list,Row a,Row b,Row y,Fn emit) const {
    base.materialize(t,list,a,b,y,emit);
  }
};
} // namespace repr
