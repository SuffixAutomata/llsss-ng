#pragma once
// A transfer over a contiguous interval of the three hidden rows T,N,U.
// Column bits in three rows form one symbol, least significant bit T.
// The state tracks the two most recent columns, so fits in one word.
#include "transducer.hpp"

namespace repr {
using Letters=std::array<Row,11>;
constexpr U width=10;
struct Strip {
  const fragments::Geo g=fragments::geom(8,3,width,"even","B36/S245");
  // For a fixed central column and fixed local equation masks, the
  // constraints on the left and right columns reduce to three
  // independent masks on sums of two bits.
  std::array<std::array<Row,8>,4096> select;
  std::array<std::array<Word,256>,512> reach;
  Strip() {
    for(U k=0;k<4096;++k) for(U c=0;c<8;++c) {
      U t=k&15, n=k>>4&15, u=k>>8;
      if(!(c&2)) t^=15;
      if(!(c&4)) n^=15;
      select[k][c]=((t>>(c&1))&7)|(((n>>(c>>1&1))&7)<<3)|(((u>>(c>>2))&7)<<6);
    }
    for(U m=0;m<512;++m) {
      auto& v=reach[m];
      v.fill(0);
      for(U a=0;a<8;++a) for(U b=0;b<8;++b) {
        bool ok=true;
        for(U i=0;i<3;++i) {
          U sum=((a>>i)&1)+((b>>i)&1);
          ok&=bool(m&(1U<<(3*i+sum)));
        }
        if(ok) v[1U<<a]|=Word(1)<<(8*b);
      }
      for(U i=1;i<256;++i) v[i]=v[i&(i-1)]|v[i&-i];
    }
  }
  Letters word(Row a,Row b,Row c,Row d,Row e,Row f,Row y) const {
    Letters k;
    for(U i=0;i<=width;++i)
      k[i]=g.mask(a,b,0,i,true)|(g.mask(c,d,0,i,true)<<4)|(g.mask(e,f,y,i,false)<<8);
    return k;
  }
  Word step(Word previous,U symbol,U i) const {
    if(i==width) previous&=255;
    const auto& cols=select[symbol];
    Word now=0;
    for(U c=0;c<8;++c)
      now|=reach[cols[c]][(previous>>(8*c))&255]<<c;
    return i>=width-1 ? now&255 : now;
  }
  // The zero column reflects the input into the negative column.
  static Word begin(U i) {return i ? ~Word(0) : 0x8040201008040201ULL;}
  // Make either, or both, of the two occurrences of each selected
  // row independent of the preceding transfer. Keep the central
  // value shared within the equations of this column. At a real
  // edge use the usual reflected or zero initial condition.
  static Word spread(Word x,U mask) {
    for(U i=0;i<3;++i) if((mask>>i)&1) {
      const U a=1U<<i, b=8*a;
      constexpr Word lo[]={0x5555555555555555ULL,0x3333333333333333ULL,0x0f0f0f0f0f0f0f0fULL,
                            0x00ff00ff00ff00ffULL,0x0000ffff0000ffffULL,0x00000000ffffffffULL};
      x|=((x&lo[i])<<a)|((x>>a)&lo[i]);
      x|=((x&lo[i+3])<<b)|((x>>b)&lo[i+3]);
    }
    return x;
  }
  bool relaxed(const Letters& k,U mask,U only=0) const {
    auto state=begin(0);
    for(U i=0;i<=width;++i) {
      if(i && (!only || i==only)) state=spread(state,mask);
      state=step(state,k[i],i);
      if(!state) return false;
    }
    return true;
  }
  // First right endpoint with no local support. Return 11 for none.
  U first(const Letters& word,U start) const {
    Word state=begin(start);
    for(U i=start;i<=width;++i) {
      state=step(state,word[i],i);
      if(!state) return i;
    }
    return width+1;
  }
};
} // namespace repr
