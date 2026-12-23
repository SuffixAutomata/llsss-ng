#pragma once
// A small proof system for the chronological 3c/8 projection. Each
// restriction has a set of sufficient premises. Conditional branches
// decide which sound restrictions to impose, never which premises to
// assert. The caller checks the resulting sets against every recorded
// child, including their ordering.
#include "tape.hpp"
#include <rlife/row_support.hpp>

namespace repr {
using Table=rlife::llsss::rows::Projection<16>;
inline auto make_table() {
  using namespace rlife::llsss;
  return Table(RuleTable::parse("B36/S245"),EdgeMode::Even,10,false);
}

// At the current cut the physical constraints for t=0..4 are
// summarized by D0..D4. T ranges from -11..-1. Bit 16 names the
// provisional equality X=x. The child can use t[-10..0] and D1..D5.
constexpr U D(U i) {return 1U<<(11+i);}
constexpr U X=1U<<16;
constexpr U T(int j) {return j==0 ? X : 1U<<(11+j);}
constexpr U past=2047;
constexpr U domains=65535-past;
using DomainIds=std::array<U,5>;

struct Deductions {
  const Table& rule;
  const Pool& pool;
  const Row* t=nullptr;
  Row x=0;
  std::array<Rows,5> old{};
  std::array<List,6> values;
  U reason[6]{};
  List full,vs,qs;
  // Which necessary condition failed, 1..5, for statistics only.
  U stage=0;
  bool simplify=true;
  explicit Deductions(const Table& table,const Pool& pool) : rule(table),pool(pool) {}
  void begin(const Row* end,const DomainIds& at) {
    t=end;
    for(U i=0;i<5;++i) old[i]=pool[at[i]];
  }
  Row r(int i) const {return i ? t[i] : x;}

  // On the first projection we can remove unsupported M values as
  // well. In all other steps propagate towards the target only.
  U propagate() {
    for(int i=5,step=0;;++step) {
      const bool project=i>=3;
      const int j=project ? i-2 : i+3;
      U edge=T(i-8);
      if(project) edge|=T(i-13)|T(i-5);
      auto& from=values[i];
      auto& to=values[j];
      const U before=to.size();
      const auto mid=t[i-8];
      const U cause=reason[i]|reason[j]|edge;
      if(!project) {
        std::erase_if(to,[&](Row y) {
          return !std::ranges::any_of(from,[&](Row v) {return rule.direct(mid,v,y);});
        });
      } else {
        const Row a=t[i-13], b=r(i-5);
        if(step==0 && from.size()>1 && to.size()<=8) {
          unsigned matched=0;
          const U size=from.size();
          std::erase_if(from,[&](Row v) {
            U hits=0;
            for(U k=0;k<to.size();++k)
              if(rule.through(mid,v,a,b,to[k])) hits|=1U<<k;
            matched|=hits;
            return !hits;
          });
          U n=0;
          for(;matched;matched&=matched-1) to[n++]=to[std::countr_zero(matched)];
          to.resize(n);
          if(from.size()!=size) reason[i]=cause;
        } else {
          std::erase_if(to,[&](Row z) {
            return !std::ranges::any_of(from,[&](Row v) {return rule.through(mid,v,a,b,z);});
          });
        }
      }
      if(to.empty()) return cause;
      if(before==to.size()) return 0;
      reason[j]=cause;
      i=j;
    }
  }

  // Z and M are kept only if some compatible Q exists. For small
  // products Q must also reach a Y. Record dependencies of negative
  // tests, never the values of the positive witnesses.
  U join() {
    auto& zs=values[2];
    auto& ms=values[5];
    const auto& ys=values[3];
    const auto product=old[2].size()*ms.size();
    const bool trim=product<=128;
    const bool deep=product*ys.size()<=128;
    const U ordinary=reason[2]|reason[5]|D(4)|T(-4)|T(-9)|T(-1)|T(-6);
    const U lower=reason[3]|T(-3)|T(-8)|X;
    // If a z/m pair loses only at the final three-transfer check,
    // include Y in its reason. Rejections before then need fewer facts.
    Word reached=0,needs_lower=0;
    U n=0,extra=0;
    for(auto m:ms) {
      bool hit=false;
      U use=0;
      for(U i=0;i<zs.size();++i) {
        Row z=zs[i];
        if(!rule.direct(t[-6],z,m)) continue;
        vs.clear();
        rule.materialize(t[-4],old[4],t[-9],t[-1],z,[&](Row v) {vs.push_back(v);});
        if(vs.empty()) continue;
        if(deep) {
          qs.clear();
          rule.materialize(t[-1],vs,t[-6],z,m,[&](Row q) {qs.push_back(q);});
          if(qs.empty()) continue;
          if(!rule.chain(z,qs,t[-3],m,t[-8],x,ys)) {
            use=lower;
            needs_lower|=Word(1)<<i;
            continue;
          }
        } else if(!std::ranges::any_of(vs,[&](Row v){return rule.through(t[-1],v,t[-6],z,m);}))
          continue;
        hit=true;
        reached|=Word(1)<<i;
        if(!trim) break;
      }
      if(hit) ms[n++]=m;
      else extra|=use;
    }
    if(!n) return ordinary|extra;
    if(trim && std::size_t(std::popcount(reached))<zs.size()) {
      reason[2]=ordinary|((needs_lower&~reached) ? lower : 0);
      U k=0;
      for(;reached;reached&=reached-1) zs[k++]=zs[std::countr_zero(reached)];
      zs.resize(k);
    }
    if(n==ms.size()) return 0;
    reason[5]=ordinary|extra;
    ms.resize(n);
    stage=5;
    return propagate();
  }

  // Return sufficient premises for a contradiction or zero on success.
  U step(Row choice) {
    x=choice;
    stage=1;
    if(!std::ranges::any_of(old[3],[&](Row y){return rule.direct(t[-8],x,y);}))
      return D(3)|T(-8)|X;
    stage=2;
    auto& ms=values[5];
    ms.clear();
    rule.materialize(t[-6],old[2],t[-11],t[-3],x,[&](Row m){ms.push_back(m);});
    reason[5]=X|T(-11)|T(-3)|D(2)|T(-6);
    if(simplify) {
      // Sometimes the incoming inverse alone bounds the domain.
      U count=0;
      rule.enumerate(t[-11],t[-3],x,[&](Row){++count;});
      if(count==ms.size()) reason[5]=X|T(-11)|T(-3);
    }
    if(ms.empty()) return reason[5];
    for(U i=1;i<5;++i) {
      reason[i]=D(i);
      values[i].assign(old[i].begin(),old[i].end());
    }
    stage=3;
    if(U bad=propagate()) return bad;
    if(old[2].size()>64 || ms.size()>128) return 0;
    stage=4;
    return join();
  }
  U lift(U child) const {
    U facts=(child&1023)<<1;
    if(child&T(-1)) facts|=X;
    for(U i=1;i<=5;++i)
      if(child&D(i-1)) facts|=reason[i];
    return facts;
  }
  void check(const Node& child) const {
    for(U i=1;i<=5;++i)
      require(std::ranges::equal(values[i],pool[child.dom[i-1]]),"child domain mismatch");
  }
};
} // namespace repr
