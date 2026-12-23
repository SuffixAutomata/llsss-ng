#pragma once
// Integer interval assignment on an ordered tree. At exponent b the
// selected points are the residues of one fixed integer modulo 2^(44-b).
#include "tape.hpp"

namespace repr::grid {
using Wide=__uint128_t;
constexpr Word unit=Word(1)<<44;
constexpr Word phase=0x9e3779b97f4ULL;
constexpr U bins=25;
inline Word divide(Word parent,Wide score,Wide norm) {
  require(score<=norm && norm && parent<=unit && norm<(Wide(1)<<120),"invalid split");
  if(!score || !parent) return 0;
  if(score<=(~Wide(0)>>44)) return Word(parent*score/norm);
  // At thirteen bits, squaring the numerator can need a product
  // wider than 128 bits. Compute its integer quotient one bit at a time.
  Wide remainder=0;
  Word answer=0;
  for(int j=44;j>=0;--j) {
    remainder=2*remainder+((parent>>j&1)?score:0);
    answer*=2;
    while(remainder>=norm) {
      remainder-=norm;
      ++answer;
    }
  }
  return answer;
}

struct Slots {
  Word first,past;
  bool intersects(Word a,Word b) const {
    return std::max(a,first)<std::min(b,past);
  }
};
struct Interval {
  Word lo=0,m=unit;
  Word count(Word step,Word r=phase) const {
    Word gap=(r-lo)&(step-1);
    return m<=gap?0:1+((m-gap-1)>>std::countr_zero(step));
  }
  // Lexical traversal encounters the grid points in increasing order.
  // Half-open ordinal ranges are useful at a pause or a partition.
  Slots slots(Word step,Word r=phase) const {
    auto shift=std::countr_zero(step);
    Word t=lo+step-1-(r&(step-1));
    return {t>>shift,(t+m)>>shift};
  }
  // Earliest level guaranteeing selection under *every* phase.
  U sure() const {return 45-std::bit_width(m);}
  U first(Word r=phase) const {
    U b=sure();
    if(!m) return b;
    while(b && count(unit>>(b-1),r)) --b;
    return b;
  }
};

// Length of the union of a set of intervals projected onto the
// possible phase residues. Multiple good paths may cover the same
// phases. A sum over those paths would overstate the chance of a hit.
class Cover {
  using Range=std::pair<Word,Word>;
  std::vector<Range> ranges;
public:
  template<class Paths>
  Word count(const Paths& intervals,Word step) {
    ranges.clear();
    for(Interval a:intervals) {
      if(a.m>=step) return step;
      if(a.m) {
        Word l=a.lo&(step-1),h=l+a.m;
        if(h>step) ranges.emplace_back(0,h-step);
        ranges.emplace_back(l,std::min(step,h));
      }
    }
    std::sort(ranges.begin(),ranges.end());
    Word last=0,total=0;
    for(auto [l,h]:ranges) if(h>last) {
      total+=h-std::max(last,l);
      last=h;
    }
    return total;
  }
};

// Allocating by independent floors leaves an unused tail at each
// parent. It stays in the exact complement, like every untried edge.
struct Divider {
  const Interval parent;
  Word now;
  explicit Divider(Interval p):parent(p),now(p.lo) {}
  Interval take(Wide score,Wide norm) {
    Interval child{now,divide(parent.m,score,norm)};
    now+=child.m;
    require(now<=parent.lo+parent.m,"invalid child interval");
    return child;
  }
};
} // namespace repr::grid
