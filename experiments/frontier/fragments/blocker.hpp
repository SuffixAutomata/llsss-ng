#pragma once
#include "artifact.hpp"

namespace fragments {
// Local truth table, independent of trajectory geometry except for
// repeated variables and fixed zeros at a side wall. Term order is
// chronological (three input rows with the target just before the last).
struct Blocker {
  U k,states;
  vector<U> weight;
  vector<uint8_t> valid,possible,always;
  vector<R> clause,essential;
  static constexpr array odds{1u,3u,15u};
  array<vector<int32_t>,odds.size()> logmass;
  Blocker(Geo g,initializer_list<U> terms):k(terms.size()),states(1u<<k),weight(terms),
      valid(states),possible(states*states),always(states*states),clause(states*states),
      essential(states*states){

    for(U x=0;x<states;++x){
      U y=0;
      for(U m=x;m;m&=m-1)y+=weight[countr_zero(m)];
      require(y<36,"invalid equation encoding");
      valid[x]=g.value(y/9%2,y%9)==int(y/18);
      possible[(states-1)*states+x]=always[(states-1)*states+x]=valid[x];
    }
    // The remaining predicate depends on an input if some pair
    // differing only there gives opposite truth values. This table
    // is indexed by (fixed set, fixed live subset), no free bits set.
    for(U x=0;x<states;++x){
      U sensitive=0;
      for(U k=1;k<states;k*=2)if(valid[x]!=valid[x^k])sensitive|=k;
      for(U f=0;f<states;++f)essential[f*states+(f&x)]|=sensitive&~f;
    }
    // possible[F, v] asks whether the fixed bits F of v are
    // consistent. A mixed assignment never needs a search over rows.
    for(U f=states-1;f-->0;){
      U free=(states-1)^f,bit=free&-free;
      for(U x=0;x<states;++x){
        auto j=(f|bit)*states+(x&f);
        possible[f*states+x]=possible[j]||possible[j+bit];
        always[f*states+x]=always[j]&&always[j+bit];
      }
    }
    // If x violates the rule, block[F, x] is a smallest set of
    // additional x assignments that makes consistency impossible.
    // Every valid continuation agreeing on F must change one of them.
    for(U f=states;f-->0;)for(U x=0;x<states;++x){
      U j=f*states+x;
      if(valid[x]||!possible[j])continue;
      U chosen=0;
      for(U m=(states-1)^f;m;m&=m-1){
        U bit=m&-m;
        U next=bit|clause[j+bit*states];
        if(!chosen||popcount(next)<popcount(chosen))chosen=next;
      }
      require(chosen && !(chosen&f) && !possible[(f|chosen)*states+x],
              "inconsistent implication");
      clause[j]=chosen;
    }
    // Marginal scores on ONE factor. A reference match weighs m,
    // a difference 1. Only used to rank a teacher-disclosed label.
    vector<W> mass(states*states);
    for(U i=0;i<odds.size();++i){
      for(U f=states;f-->0;){
        U free=(states-1)^f,b=free&-free;
        for(U x=0;x<states;++x){
          U j=f*states+x,z=j+b*states;
          mass[j]=b?odds[i]*mass[z]+mass[z^b]:valid[x];
        }
      }
      logmass[i].resize(mass.size());
      for(U j=0;j<mass.size();++j){
        require(bool(mass[j])==bool(possible[j]),"local support mismatch");
        logmass[i][j]=mass[j]?lround(1024*log2(double(mass[j]))):-10000000;
      }
    }
  }
  U get(U fixed,U value)const{return clause[fixed*states+value];}
  void verify()const{
    // Check every possible subset and every smaller blocker.
    for(U f=0;f<states;++f)for(U x=0;x<states;++x){
      U free=(states-1)^f;
      U c=get(f,x);
      bool any=false,all=true;
      for(U z=free;;z=(z-1)&free){
        if(!valid[x^z])all=false;
        else {
          any=true;
          require(valid[x]||(z&c),"allowed local change misses clause");
        }
        if(!z)break;
      }
      require(any==possible[f*states+x] && all==always[f*states+x],"possibility mismatch");
      if(!c)require(valid[x]||!any,"missing clause");
      else {
        int k=popcount(c);
        for(U z=free;z;z=(z-1)&free)if(popcount(z)<k)
          require(possible[(f|z)*states+x],"non-minimum implication");
      }
    }
  }
};
inline auto blockers(Geo g){
  return array{
    Blocker(g,{1,1,1,1,9,1,18,1,1,1}), // interior
    Blocker(g,{2,1,10,1,18,2,1}),       // even reflection
    Blocker(g,{1,1,1,9,18,1,1}),        // open right edge
    Blocker(g,{1,1,1}),                 // exterior halo
    Blocker(g,{1,2,9,2,18,1,2}),        // odd reflection
    Blocker(g,{1,1,9,1,18,1,1})         // open left edge
  };
}
} // namespace fragments
