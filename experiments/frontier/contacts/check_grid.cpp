// Reference a single gate by enumerating literal physical neighborhoods.
// The four neighboring contacts have independent arbitrary restrictions.
#include "grid.hpp"
#include <random>
#include <iostream>
using namespace contact;
namespace {
Gate enumerate(U kind,const Gate& g){
  Gate out{};
  for(U a=0;a<8;++a)for(U b=0;b<8;++b)for(U c=0;c<8;++c){
    if(kind==1 && ((a&1)!=((a>>1)&1) || (b&1)!=((b>>1)&1) || (c&1)!=((c>>1)&1)))continue;
    if(kind==2 && ((a|b|c)>=4 || ((a&2)&&(b&2)&&(c&2))))continue;
    const auto center=(b>>1)&1;
    const auto n=std::popcount(a)+std::popcount(b)+std::popcount(c)-center;
    const bool alive=center?(n==2 || n==4 || n==5):(n==3 || n==6);
    const Word l=Word(1)<<((a%4)+4*(b%4)+16*(c%4));
    const Word r=Word(1)<<((a/2)+4*(b/2)+16*(c/2));
    const Word up=Word(1)<<(a+8*b),down=Word(1)<<(b+8*c);
    if((g.l&l) && (g.r&r) && (g.up&up) && (g.down&down) && (g.c&(1<<c)) && (g.target&(1<<alive))){
      out.l|=l;out.r|=r;out.up|=up;out.down|=down;
      out.c|=1<<c;out.target|=1<<alive;
    }
  }
  return out;
}
}
int main(){
  const Kernel k;
  std::mt19937_64 rng(6789);
  for(U kind=0;kind<3;++kind)for(U i=0;i<16384;++i){
    Gate g{rng(),rng(),rng(),rng(),U(rng()%256),1+U(rng()%3)};
    if(i<512)g={~Word(0),~Word(0),Word(1)<<(i%64),~Word(0),1u<<(i/64),3};
    auto a=enumerate(kind,g);
    Projection b(k,kind,g);
    require(a.l==b.l && a.r==b.r && a.up==b.up && a.down==b.down &&
            a.c==b.c && a.target==b.target,"gate projection mismatch");
  }
  std::cout<<"E20 gate projections passed\n";
}
