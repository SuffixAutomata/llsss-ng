#pragma once
// Three small count tables for odd strip widths. Interior row bits at
// both interfaces must agree across the overlap, including for gap=1
// where the two pairs have a common bit. Only the left end reflects.
#include "mass_count.hpp"

namespace repr {
template<U Words> class OddCounts {
  static constexpr U width=std::countr_zero(Words)+6;
  static constexpr U side=width==15?6:5;
  static constexpr U gap=width-2*side;
  static_assert(std::has_single_bit(Words) && (gap==1 || gap==3));
  static constexpr U span=1<<(side+1);
  static constexpr U center=1<<(gap+2);
  static constexpr U mid=side-1;
  static constexpr U high=width-side-1;
  const rlife::llsss::rows::Projection<Words>& base;
  using Counts=std::array<Byte,4>;
  using Matrix=std::array<Counts,4>;
  std::array<std::vector<Counts>,2> ends;
  std::vector<Matrix> middle;
  struct Answer {U n; U count() const {return n;}};
public:
  OddCounts(const rlife::llsss::rows::Projection<Words>& op,fragments::Geo g):base(op) {
    require(width==g.w && g.mirror==1,"expected odd reflection");
    auto part=[&](U a,U b,U c,U start,U length,U offset) {
      U y=0;
      for(U j=0;j<length;++j) {
        int x=start+j;
        int live=g.bit(b<<offset,x);
        int n=g.three(a<<offset,x)+g.three(b<<offset,x)+g.three(c<<offset,x)-live;
        y|=g.value(live,n)<<j;
      }
      return y;
    };
    for(U right=0;right<2;++right) {
      auto& wing=ends[right];wing.resize(span*span<<side);
      for(U a=0;a<span;++a) for(U b=0;b<span;++b) for(U c=0;c<span;++c) {
        U y=part(a,b,c,right*(width-side),side+right,right*high);
        if(y<(1<<side)) ++wing[((a*span+b)<<side)+y][right?c&3:c>>(side-1)];
      }
    }
    middle.resize(center*center<<gap);
    for(U a=0;a<center;++a) for(U b=0;b<center;++b) for(U c=0;c<center;++c) {
      U y=part(a,b,c,side,gap,mid);
      ++middle[((a*center+b)<<gap)+y][c&3][c>>gap];
    }
  }
  Answer inverse(Row a,Row b,Row y) const {
    const auto& l=ends[0][(((a%span)*span+b%span)<<side)+(y%(1<<side))];
    const auto& r=ends[1][(((a>>high)*span+(b>>high))<<side)+(y>>(side+gap))];
    const auto& m=middle[((((a>>mid)%center)*center+(b>>mid)%center)<<gap)+((y>>side)%(1<<gap))];
    U n=0;
    for(U i=0;i<4;++i)
      for(U j=0;j<4;++j)
        n+=l[i]*m[i][j]*r[j];
    return {n};
  }
  template<class Fn>
  void materialize(Row t,Rows list,Row a,Row b,Row y,Fn emit) const {
    base.materialize(t,list,a,b,y,emit);
  }
};
} // namespace repr
