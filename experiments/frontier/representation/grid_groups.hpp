#pragma once
// Continue the same grid all the way to 24. Retire each H-row
// prefix for this pass as soon as a selected probe confirms.
// Compare a single pass and nested passes using the same phase.
#include "grid.hpp"

namespace repr::grid {
struct Groups {
  static constexpr U last=16;
  struct Hit {
    U index,level;
    bool before(Hit other) const {
      return level<other.level || (level==other.level && index<other.index);
    }
  };
  std::vector<Hit> list;
  void observe(U index,Interval a) {
    if(a.count(unit>>last)) list.push_back({index,a.first()});
  }
  static void header(std::ostream& out) {
    out<<"family,h,policy,b,groups,productive,trials,confirmed,caps,cost,"
          "fixed_trials,fixed_caps,fixed_cost,nested_trials,nested_caps,nested_cost,"
          "reference,ref_group,fixed_ref,nested_ref,peak,squares,ref_hits,fixed_rank,nested_rank\n";
  }
  struct Cost {
    Word n=0,caps=0,bill=0;
    void add(const Trial& t) {
      ++n;
      caps+=t.capped;
      bill+=t.probe;
    }
  };
  void report(std::ostream& out,const std::string& tag,const std::string& policy,
              const std::vector<Trial>& input,U ref) const {
    const bool full=policy=="all";
    for(U b=0;b<=(full?0:last);++b) {
      std::vector<Hit> chosen;
      if(full) {
        chosen.reserve(input.size());
        for(U j=0;j<input.size();++j) chosen.push_back({j,0});
      } else {
        for(auto x:list) if(x.level<=b) chosen.push_back(x);
        require(chosen.size()<=(1U<<b),"grid too wide");
      }
      auto within=[&](U i,U j,U h) {
        auto& x=input[i].path;
        return std::equal(x.begin(),x.begin()+h,input[j].path.begin());
      };
      for(U h=0;h<=24;h+=4) {
        U n=0,won=0,selected=0,prefix=0,one=0,seq=0;
        Word peak=0,squares=0,ref_hits=0,fixed_rank=0,nested_rank=0;
        Cost all,fixed,nested;
        for(U i=0,j;i<chosen.size();i=j) {
          ++n;
          Hit first{none,none},earliest=first,reference=first;
          Word hits=0;
          for(j=i;j<chosen.size() && within(chosen[i].index,chosen[j].index,h);++j) {
            Hit z=chosen[j];
            auto& t=input[z.index];
            all.add(t);
            if(z.index==ref) {++selected;reference=z;}
            if(t.alive && !t.capped) {
              ++hits;
              if(first.index==none) first=z;
              if(z.before(earliest)) earliest=z;
            }
          }
          if(first.index!=none) {
            ++won;
            peak=std::max(peak,hits);
            squares+=hits*hits;
            if(ref!=none && within(first.index,ref,h)) {++prefix;ref_hits=hits;}
            one+=first.index==ref;
            seq+=earliest.index==ref;
          }
          // Both orders inspect every member of a negative group.
          // Positive groups only spend up to and including their hit.
          for(U k=i;k<j;++k) {
            auto z=chosen[k];
            auto& t=input[z.index];
            if(reference.index!=none && t.alive && !t.capped) {
              fixed_rank+=z.index<=ref;
              nested_rank+=!reference.before(z);
            }
            if(z.index<=first.index) fixed.add(t);
            if(!earliest.before(z)) nested.add(t);
          }
        }
        U hits=0;
        for(auto z:chosen) hits+=input[z.index].alive && !input[z.index].capped;
        require(won<=hits && one<=selected && seq<=selected && prefix<=won,"hit mismatch");
        require(all.n==chosen.size() && fixed.bill<=all.bill && nested.bill<=all.bill,
                "stopping increased probe work");
        out<<tag<<','<<h<<','<<policy<<','<<b<<','<<n<<','<<won<<','<<all.n<<','<<hits<<','
           <<all.caps<<','<<all.bill<<','<<fixed.n<<','<<fixed.caps<<','<<fixed.bill<<','
           <<nested.n<<','<<nested.caps<<','<<nested.bill<<','<<selected<<','<<prefix<<','
           <<one<<','<<seq<<','<<peak<<','<<squares<<','<<ref_hits<<','<<fixed_rank<<','
           <<nested_rank<<'\n';
      }
    }
  }
};
} // namespace repr::grid
