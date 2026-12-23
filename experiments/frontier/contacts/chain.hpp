#pragma once
#include "memo.hpp"
namespace contact {
// Exact transfer F(a,b,T)=N, F(c,d,N)=U, F(e,f,U)=y.
// Prepare the right/left inverse in the same layout (16 alternatives
// under each of four choices of the row's two middle bits).
struct Bank {
  std::vector<Word> inv=std::vector<Word>(1<<17);
  std::vector<std::array<Word,4>> out=std::vector<std::array<Word,4>>(4096);
  void prepare(const RuleTable& rule,bool rhs){
    for(U ab=0;ab<4096;++ab)for(U v=0;v<64;++v){
      U a=ab>>6,b=ab&63;
      auto get=[&](U x){
        auto read=[&](U r){return rhs?(r>>x)&7:triple(r,x);};
        return read(a)|(read(b)<<3)|(read(v)<<6);
      };
      if(rhs && !rule.accepts(get(5)))continue;
      U value=0;
      for(U x=0;x<5;++x)value|=!rule.accepts(get(x))<<x;
      U pair=rhs?v&3:v>>4,rest=rhs?v>>2:v&15;
      inv[ab*32+value]|=Word(1)<<(16*pair+rest);
      // Forward rows produce only five outputs. Either value
      // is permitted for the sixth bit supplied by the other side.
      if(rhs)out[ab][pair]|=Word(0x10001)<<(value/2+32*(value&1));
      else out[ab][pair]|=Word(0x100000001ULL)<<value;
    }
  }
  Word inverse(U ab,U mid,U mask,bool high)const{
    Word v=0;
    auto p=inv.data()+32*ab+(high?mid>>1:(mid&1)<<4);
    for(;mask;mask&=mask-1)v|=p[std::countr_zero(mask)<<high];
    return v;
  }
};
struct Combine {
  Bank lo,hi;
  Combine(const RuleTable& rule){lo.prepare(rule,false);hi.prepare(rule,true);}
  static U l(U a,U b){return ((a&63)<<6)|(b&63);}
  static U h(U a,U b){return ((a>>4)<<6)|(b>>4);}
  static bool supports(const std::array<Word,4>& a,Word x,const std::array<Word,4>& b,Word y){
#if defined(__AVX2__)
    auto empty=[](const std::array<Word,4>& v,Word m){
      auto u=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(v.data()));
      return _mm256_cmpeq_epi16(_mm256_and_si256(u,_mm256_set1_epi64x(m)),_mm256_setzero_si256());
    };
    return _mm256_movemask_epi8(_mm256_or_si256(empty(a,x),empty(b,y)))!=-1;
#else
    for(U i=0;i<4;++i)for(U j=0;j<64;j+=16)
      if(((a[i]&x)>>j&65535) && ((b[i]&y)>>j&65535))return true;
    return false;
#endif
  }
  bool match(Row a,std::span<const Row> bs,Row c,Row d,Row e,Row f,Row y)const{
    auto left=lo.inv[32*l(e,f)+(y&31)],right=hi.inv[32*h(e,f)+(y>>5)];
    for(U j=0;j<4;++j,left>>=16,right>>=16){
      if(!(left&65535) || !(right&65535))continue;
      Word x=lo.inverse(l(c,d),j,left&65535,false);
      if(!x)continue;
      Word z=hi.inverse(h(c,d),j,right&65535,true);
      if(!z)continue;
      for(Row b:bs)if(supports(lo.out[l(a,b)],x,hi.out[h(a,b)],z))return true;
    }
    return false;
  }
};

struct Chain:Standard{
  using Row=even20::Row;
  Combine table;
  Chain(const RuleTable& rule,EdgeMode edge,U bits,bool bounded):
       Standard(rule,edge,bits,bounded),table(rule){
    require(bits==10 && edge==EdgeMode::Even && !bounded,"only open E20");
  }
  bool chain(Row a,const List& bs,Row c,Row d,Row e,Row f,const List& ys)const{
    for(Row y:ys)if(table.match(a,bs,c,d,e,f,y))return true;
    return false;
  }
};
} // namespace contact
