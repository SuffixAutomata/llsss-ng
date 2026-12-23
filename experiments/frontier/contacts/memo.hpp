#pragma once
#include "replay.hpp"
namespace contact {
using Standard=rows::Projection<16>;

// Direct-mapped entries are local to a replay worker. A table in the
// production engine can be shared between threads, so attaching mutable
// arrays to such a table would require separate per-worker storage.
template<U log> inline U slot(Word k){
  return (k*0x9e3779b97f4a7c15ULL)>>(64-log);
}
struct Counters {
  Word lookups=0,hits=0;
  void see(bool hit){++lookups;hits+=hit;}
};
template<U log,U size,bool profile=false> struct Whole:Standard{
  mutable Counters full;
  using Standard::Standard;
  using Row=even20::Row;
  struct Item{Word key;Row value[size];};
  mutable std::vector<Item> tab=std::vector<Item>(1u<<log);
  template<class Emit>
  void materialize(Row m,std::span<const Row> xs,Row a,Row b,Row z,Emit emit,U end=0,
                   std::vector<Word>* cache=nullptr)const{
    if(xs.size()!=1 || end)return Standard::materialize(m,xs,a,b,z,emit,end,cache);
    Word k=(Word(m)<<40)|(Word(xs[0])<<30)|(Word(a)<<20)|(Word(b)<<10)|z;
    auto& entry=tab[slot<log>(k)];
    // Copy before calling into another transfer. Count lives above the key.
    bool found=(entry.key&((Word(1)<<50)-1))==k && entry.key;
    if constexpr(profile)full.see(found);
    if(found){
      auto hit=entry;
      for(U i=0;i+1<(hit.key>>50);++i)emit(hit.value[i]);
      return;
    }
    Item next{};
    U n=0;
    Standard::materialize(m,xs,a,b,z,[&](Row y){
      if(n<size)next.value[n]=y;
      ++n;emit(y);
    });
    if(n<=size){
      next.key=k|(Word(n+1)<<50);
      entry=next;
    }
  }
};

// Split Y and the existential U at columns 4,5. Each side knows 6 bits
// per input and produces 5 output bits. The halves must agree on both
// bits of both hidden rows before a Y row can be emitted.
struct Halves {
  struct Left { U united[16]{}; };
  struct Right { Byte allow[32]{};U valid=0; };
  struct Upper { U mask=0; Byte pair[32]{}; };
  std::vector<Word> inverse=std::vector<Word>(1<<17);
  std::vector<Upper> upper=std::vector<Upper>(1<<17);
  std::vector<Left> low=std::vector<Left>(4096);
  std::vector<Right> high=std::vector<Right>(4096);

  explicit Halves(const RuleTable& rule){
    for(U ab=0;ab<4096;++ab)for(U c=0;c<64;++c){
      U a=ab>>6,b=ab&63;
      U left=0,right=0;
      for(U x=0;x<5;++x){
        auto inputs=[&](U offset,auto fn){
          return fn(a,offset)|(fn(b,offset)<<3)|(fn(c,offset)<<6);
        };
        left|=!rule.accepts(inputs(x,triple))<<x;
        right|=!rule.accepts(inputs(x,[](U y,U x){return (y>>x)&7;}))<<x;
      }
      inverse[32*ab+left]|=Word(1)<<c;
      low[ab].united[1u<<(c>>4)]|=1u<<left;
      if(!rule.accepts((a>>5)|((b>>5)<<3)|((c>>5)<<6)))continue;
      auto& h=upper[32*ab+right];
      h.mask|=1u<<(c>>1);
      h.pair[c>>1]|=1u<<(c&1);
      high[ab].allow[right]|=1u<<(c&3);
      high[ab].valid|=1u<<right;
    }
    for(auto& v:low)for(U i=1;i<16;++i)if(!std::has_single_bit(i))
      v.united[i]=v.united[i&(i-1)]|v.united[i&-i];
  }
};
template<U log,bool profile=false> struct Split:Standard{
  mutable Counters left,right;
  using Row=even20::Row;
  struct Low{
    Word key=0;
    Word values[16]{};
  };
  struct High{
    Word key=0;
    U mask=0;
    Byte use[32]{};
  };
  Halves h;
  mutable std::vector<Low> l;
  mutable std::vector<High> r;
  Split(const RuleTable& rule,EdgeMode edge,U bits,bool bounded):
      Standard(rule,edge,bits,bounded),h(rule),l(1u<<log),r(1u<<log){
    require(bits==10 && edge==EdgeMode::Even && !bounded,"only open E20");
  }
  template<class Emit>
  void materialize(Row m,std::span<const Row> xs,Row a,Row b,Row z,Emit emit,U end=0,
                   std::vector<Word>* cache=nullptr)const{
    if(xs.size()!=1 || end)return Standard::materialize(m,xs,a,b,z,emit,end,cache);
    Row x=xs.front();
    const U la=((a&63)<<11)|((b&63)<<5)|(z&31),lb=((m&63)<<6)|(x&63);
    const U ra=((a>>4)<<11)|((b>>4)<<5)|(z>>5),rb=((m>>4)<<6)|(x>>4);
    constexpr U permit[]={0,65535,0xffff0000,~0u};
    auto high=h.upper.data()+ra;
    auto output=h.high.data()+rb;
    if constexpr(log){
      Word k=1+((rb<<17)|ra),j=1+((lb<<17)|la);
      auto& d=r[slot<log>(k)];
      if constexpr(profile)right.see(d.key==k);
      if(d.key!=k){
        d.key=k;
        d.mask=high->mask&output->valid;
        for(U v=d.mask;v;v&=v-1){
          U i=std::countr_zero(v);
          d.use[i]=output->allow[i]|(high->pair[i]<<4);
        }
      }
      if(!d.mask)return;
      auto& f=l[slot<log>(j)];
      if constexpr(profile)left.see(f.key==j);
      if(f.key!=j){
        f.key=j;
        Word inv=h.inverse[la];
        for(U i=1;i<16;++i)f.values[i]=inv&(h.low[lb].united[i]*0x100000001ULL);
      }
      for(U v=d.mask;v;v&=v-1){
        U i=std::countr_zero(v),u=d.use[i];
        U low=U(f.values[u&15]>>((i&1)*32))&permit[u>>4];
        for(;low;low&=low-1)emit(Row(32*i+std::countr_zero(low)));
      }
    }else{
      Word inv=h.inverse[la];
      for(U v=high->mask&output->valid;v;v&=v-1){
        U i=std::countr_zero(v);
        U low=U(inv>>((i&1)*32))&permit[high->pair[i]]&h.low[lb].united[output->allow[i]];
        for(;low;low&=low-1)emit(Row(32*i+std::countr_zero(low)));
      }
    }
  }
};
} // namespace contact
