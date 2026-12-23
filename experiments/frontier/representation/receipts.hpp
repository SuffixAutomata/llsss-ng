#pragma once
// Offline test of a compact list of already accounted endpoints.
// Each input is a complete archived T tape for one fixed 3c/8 even-20
// parent. No attempt here to checkpoint the solver or resolve a cap.
#include "grid.hpp"
#include "phase_code.hpp"

namespace repr::receipts {
using namespace grid;
constexpr U last=10;
using Path=decltype(Trial::path);
constexpr std::array fields={3,11,19,20,21,22,23};

// The parent and number of words are supplied separately.
struct Packed {
  std::vector<Byte> bytes;
  U count=0;
  void append(const Path& y) {
    U pos=70*count++;
    bytes.resize((70*count+7)/8);
    for(auto j:fields) for(U i=0;i<10;++i,++pos)
      bytes[pos/8]|=Byte(((y[j]>>i)&1)<<(pos%8));
  }
  bool matches(const Path& y,U index) const {
    if(index==count) return false;
    require(index<count,"receipt cursor past end");
    U pos=70*index;
    for(auto j:fields) {
      U x=0;
      for(U i=0;i<10;++i,++pos) x|=U((bytes[pos/8]>>(pos%8))&1)<<i;
      if(y[j]!=x) return false;
    }
    return true;
  }
};

// Verify injectivity over the whole recorded tape. All 17 omitted
// rows must be determined by the supplied seven and the fixed past.
template<class Table>
void reconstruct(const std::vector<Trial>& input,const Row* history,
                 const rlife::llsss::rows::Order& order,const Table& table) {
  PhasePlan plan(order,0,24);
  std::vector<int> offsets;
  plan.fields([&](int j){offsets.push_back(j);});
  std::sort(offsets.begin(),offsets.end());
  require(std::ranges::equal(offsets,fields),"unexpected set of phase fields");
  std::array<Row,40> work{};
  Row* y=work.data()+16;
  std::copy_n(history,16,work.begin());
  for(auto& trial:input) {
    for(auto j:fields) y[j]=trial.path[j];
    plan.equations([&](int i,int a,int b,int c){
      y[i]=table.evolve(y[a],y[b],y[c]);
      return true;
    });
    require(std::equal(trial.path.begin(),trial.path.end(),y),"receipt reconstruction failed");
  }
}

struct Check {
  struct Selected { U index; Interval interval; };
  std::vector<Selected> selected;
  void observe(U index,Interval interval) {
    if(interval.count(unit>>last)) selected.push_back({index,interval});
  }

  // Simulate one stream per completed level. A selected cap stands
  // for an exact transfer to pending work, never a proof of death.
  void run(const std::vector<Trial>& input,const std::string& f,const std::string& policy) const {
    require(selected.size()<=(1U<<last),"too many receipts");
    Packed combined;
    std::array<Packed,last+1> levels;
    U pending=0,confirmed=0;
    for(auto [i,a]:selected) {
      combined.append(input[i].path);
      levels[a.first()].append(input[i].path);
      pending+=input[i].capped;
      confirmed+=input[i].alive && !input[i].capped;
    }
    U pauses=0;
    for(U b=0;b<=last;++b) {
      Word step=unit>>b;
      U n=1U<<b;
      std::vector<U> exact(n,none);
      // Assign each point by direct containment. Count only the
      // first point in a newly selected interval as a probe.
      for(U k=0;k<n;++k) {
        Word z=(phase%step)+k*step;
        for(auto [i,a]:selected) if(z>=a.lo && z<a.lo+a.m) {
          if((!k || z-step<a.lo) && (!b || !a.count(2*step))) exact[k]=i;
          break;
        }
      }
      U done=0;
      for(U k=0;k<=n;++k) {
        ++pauses;
        U cursor=done;
        // Independently regenerate from the remaining ordinal range.
        for(auto [i,a]:selected) {
          auto ids=a.slots(step);
          if(ids.first<k || ids.first==ids.past || a.first()!=b) continue;
          require(exact.at(ids.first)==i && levels[b].matches(input[i].path,cursor++),
                  "lost endpoint on resume");
        }
        require(cursor==levels[b].count,"level restarted at wrong position");
        if(k<n && exact[k]!=none) ++done;
      }
    }
    U seen=0;
    std::array<U,last+1> cursors{};
    for(U i=0;i<input.size();++i) {
      const auto& path=input[i].path;
      bool skip=combined.matches(path,seen);
      require(skip==(seen<selected.size() && selected[seen].index==i),"incorrect endpoint skip");
      U hits=0;
      for(U b=0;b<=last;++b)
        if(levels[b].matches(path,cursors[b])) {++cursors[b];++hits;}
      require(hits==unsigned(skip),"merged levels disagree with direct selection");
      seen+=skip;
    }
    require(seen==selected.size(),"unmatched receipts");
    for(U b=0;b<=last;++b) require(cursors[b]==levels[b].count,"unmatched level");
    std::cerr<<f<<" "<<policy<<" checked "<<input.size()<<" endpoints, "
             <<seen<<" receipts ("<<combined.bytes.size()<<" bytes), "<<confirmed
             <<" confirmed, "<<pending<<" still pending, "<<pauses<<" restarts\n";
  }
};
} // namespace repr::receipts
