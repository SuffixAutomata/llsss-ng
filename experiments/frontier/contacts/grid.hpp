#pragma once
// Fixed-layout E20 experiment. Three input rows A,B,C are numbered
// left-to-right in groups of three bits, with A in the low bits.
// A 64-bit word at fixed C therefore represents all (A,B) combinations.
#include "../even20_records.hpp"
#include <span>
#if defined(__BMI2__)
#include <immintrin.h>
#endif

namespace contact {
using namespace even20;
using U=unsigned;
using Byte=std::uint8_t;
constexpr U width=10;
using Lists=std::array<std::span<const Row>,5>;

constexpr Word deposit(U x,Word m){
  Word w=0;
  for(;m;m&=m-1,x>>=1)if(x&1)w|=m&-m;
  return w;
}
inline U extract(Word v,Word m){
#if defined(__BMI2__)
  return _pext_u64(v,m);
#else
  U r=0;
  for(U i=1;m;i*=2,m&=m-1)if(v&(m&-m))r|=i;
  return r;
#endif
}
constexpr Word L=0x000000000f0f0f0fULL,R=0x0055005500550055ULL;
inline Word lift(U v,Word mask){
#if defined(__BMI2__)
  return _pdep_u64(v,mask);
#else
  return deposit(v,mask);
#endif
}
inline Word left(Word mask){return lift(mask,L)*0x1100000011ULL;}
inline Word right(Word mask){return lift(mask,R)*0x303;}
inline U to_left(Word v){
  v|=v>>32;
  return extract(v|(v>>4),L);
}
inline U to_right(Word v){
  v|=v>>8;
  return extract(v|(v>>1),R);
}
constexpr U triple(U row,U x){
  return x? (row>>(x-1))&7 : ((row&3)<<1)|(row&1);
}
constexpr U possible(U triples){
  return bool(triples&51)+2*bool(triples&204);
}
constexpr U centers(U values){return 51*(values&1)+204*(values>>1);}

struct Kernel {
  // kind 0 = ordinary, 1 = even mirror, 2 = open edge including halo.
  Word eligible[3][4][8]{};
  Word alive[8]{};
  Word spread[256]{};
  Kernel(){
    for(U x=0;x<256;++x)spread[x]=deposit(x,0x0101010101010101ULL)*255;
    for(U i=0;i<512;++i){
      U a=i&7,b=(i>>3)&7,c=i>>6;
      U center=b>>1&1,n=std::popcount(i)-center;
      U y=((center?52:72)>>n)&1;
      Word z=Word(1)<<(i&63);
      if(y)alive[c]|=z;
      for(U kind=0;kind<3;++kind){
        if(kind==1 && ((i^(i>>1))&0111))continue;
        // At x=10 the only possible birth needs all three edge cells.
        if(kind==2 && (((a|b|c)&4) || (a&b&c&2)))continue;
        for(U out=1;out<=3;++out)if((out>>y)&1)eligible[kind][out][c]|=z;
      }
    }
  }
};

struct Gate {
  Word l,r,up,down;
  U c,target;
};
struct Projection {
  Word l=0,r=0,up=0,down=0;
  U c=0,target=0;
  Projection(const Kernel& k,U kind,const Gate& g){
    auto filters=k.eligible[kind][g.target];
    Word zero=0,one=0;
    for(U mask=g.c;mask;mask&=mask-1){
      U j=std::countr_zero(mask);
      U a=16*(j&3),b=16*(j>>1);
      Word v=filters[j]&g.up&k.spread[(g.down>>(8*j))&255]
             &left(g.l>>a)&right(g.r>>b);
      if(!v)continue;
      c|=1u<<j;
      one|=v&k.alive[j];zero|=v&~k.alive[j];
      up|=v;down|=Word(extract((v|((v>>1))|((v>>2))|((v>>3))|
                              (v>>4)|(v>>5)|(v>>6)|(v>>7)),0x0101010101010101ULL))<<(8*j);
      l|=Word(to_left(v))<<a;
      r|=Word(to_right(v))<<b;
    }
    target=bool(zero)+2*bool(one);
  }
};

// Each contact is a shared domain. A shrink only wakes the opposite
// endpoint. The initial row lists have one 3-cell contact per column.
template<U rows> struct Grid {
  static_assert(rows>=16 && rows<=40);
  static constexpr U cells=width*rows;
  std::array<Gate,cells> nodes;
  std::array<U,cells+5> todo;
  std::array<bool,cells+5> pending;
  U n,visits,checks;

  void mark(U i){
    if(!pending[i]){pending[i]=true;todo[n++]=i;}
  }
  void init(const Row* past,const Row* pins=nullptr,U last=0){
    visits=checks=0;n=0;
    pending.fill(false);
    for(U i=cells;i-->0;){
      U t=i/width,x=i%width;
      auto& g=nodes[i];
      g={~Word(0),~Word(0),~Word(0),~Word(0),255,3};
      if(t<8)g.up=Word(1)<<(triple(past[t],x)+8*triple(past[t+8],x));
      else if(t<16)g.up=0x0101010101010101ULL<<triple(past[t],x);
      if(t<5)g.target=1u<<((past[11+t]>>x)&1);
      if(t>=rows-last)g.c=1u<<triple(pins[t],x);
      mark(i);
    }
    for(U j=0;j<5;++j)mark(cells+j);
  }
  bool domain(std::span<const Row> d,U t){
    ++checks;
    U p[width]{};
    U start=t*width;
    bool any=false;
    for(Row y:d){
      U x=0;
      while(x<width && (nodes[start+x].c&(1u<<triple(y,x))))++x;
      if(x<width)continue;
      any=true;
      for(x=0;x<width;++x)p[x]|=1u<<triple(y,x);
    }
    if(!any)return false;
    for(U x=0;x<width;++x)if(auto& v=nodes[start+x].c;v!=p[x]){
      v=p[x];mark(start+x);
    }
    return true;
  }
  bool close(const Kernel& k,const Lists& lists){
    while(n){
      U i=todo[--n];pending[i]=false;
      if(i>=cells){
        if(!domain(lists[i-cells],i-cells))return false;
        continue;
      }
      ++visits;
      U x=i%width;
      auto& g=nodes[i];
      Projection a(k,x==0?1:x==width-1?2:0,g);
      if(!a.c)return false;
      if(x && a.l!=g.l){nodes[i-1].r=g.l=a.l;mark(i-1);}
      if(x+1<width && a.r!=g.r){nodes[i+1].l=g.r=a.r;mark(i+1);}
      if(i>=8*width && a.up!=g.up){nodes[i-8*width].down=g.up=a.up;mark(i-8*width);}
      if(i+8*width<cells && a.down!=g.down){nodes[i+8*width].up=g.down=a.down;mark(i+8*width);}
      if(a.target!=g.target){
        g.target=a.target;
        auto& prev=nodes[i-5*width];
        U c=prev.c&centers(a.target);
        if(!c)return false;
        if(c!=prev.c){
          prev.c=c;mark(i-5*width);
          if(i<10*width)mark(cells+(i/width-5));
        }
      }
      if(g.c!=a.c){
        g.c=a.c;
        if(i<5*width)mark(cells+i/width);
      }
      if(i+5*width<cells){
        auto& next=nodes[i+5*width];
        U z=possible(a.c)&next.target;
        if(!z)return false;
        if(z!=next.target){next.target=z;mark(i+5*width);}
      }
    }
    return true;
  }
  U unknown(const Row* truth=nullptr)const{
    U count=0;
    for(U i=0;i<cells;++i){
      U v=nodes[i].c;
      if(truth)require(v&(1u<<triple(truth[i/width],i%width)),"lost known answer");
      count+=possible(v)==3;
    }
    return count;
  }
};
} // namespace contact
