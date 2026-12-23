// Exhaust small integer cases for the interval policy, without CA data.
// Include empty leaves, multiple slots in one leaf, gaps and restarts.
#include "grid.hpp"
#include "../fragments/artifact.hpp"

namespace {
using namespace repr;
using namespace repr::grid;

void intervals(U width) {
  Word n=Word(1)<<width,q=unit/n;
  Word checked=0,offsets=0,pieces=0;
  for(Word l=0;l<=n;++l) for(Word h=l;h<=n;++h) {
    Interval a{q*l,q*(h-l)};
    ++checked;
    for(Word b=0;b<=width;++b) {
      Word step=unit>>b;
      Word hits=0;
      for(Word r=0;r<step;r+=q) {
        ++offsets;
        Word count=0;
        auto ids=a.slots(step,r);
        for(Word z=r;z<unit;z+=step) {
          auto i=z/step;
          bool inside=z>=a.lo && z<a.lo+a.m;
          require(inside==(i>=ids.first && i<ids.past),"ordinal range mismatch");
          count+=inside;
        }
        require(ids.past-ids.first==count && a.count(step,r)==count,"bad slot count");
        require(bool(count)==(a.first(r)<=b),"incorrect first exposure");
        hits+=count!=0;
        for(Word k=0;k<=unit/step;++k) {
          // Split at k. The owner is unique even if both must pass
          // through a shared ancestor.
          bool left=ids.intersects(0,k),right=ids.intersects(k,unit/step);
          require(bool(count)==(left || right),"missing partition");
          require((left && right)==(ids.first<k && k<ids.past),"wrong shared prefix");
          ++pieces;
        }
      }
      require(hits*q==std::min(step,a.m) && (a.sure()<=b)==(hits*q==step),"wrong hit measure");
    }
  }
  fragments::csv(std::cout,"interval",width,checked,offsets,pieces);
}
void groups(U width) {
  const U n=1u<<width;
  const Word q=unit/n;
  Word checked=0,offsets=0,pieces=0;
  Cover cover;
  // All subsets of a small alphabet, coalescing adjacent letters.
  for(U mask=0;mask<(1u<<n);++mask) {
    std::vector<Interval> intervals;
    for(U l=0;l<n;) {
      if(!(mask>>l&1)) {++l;continue;}
      U end=l+1;
      while(end<n && (mask>>end&1)) ++end;
      intervals.push_back({l*q,(end-l)*q});l=end;
    }
    ++checked;
    for(U b=0;b<=width;++b) {
      Word step=unit>>b,count=0;
      for(Word r=0;r<step;r+=q) {
        bool match=false;
        for(Word z=r;z<unit;z+=step) {
          match|=mask>>(z/q)&1;
          ++pieces;
        }
        ++offsets;
        count+=match;
      }
      require(cover.count(intervals,step)==count*q,"incorrect phase union");
    }
  }
  fragments::csv(std::cout,"union",width,checked,offsets,pieces);
}

void streams() {
  Word checked=0,pauses=0,leaves=0;
  for(Word id=1;id<=256;++id) {
    std::vector<Interval> layer{Interval{}};
    for(U d=0;d<4;++d) {
      std::vector<Interval> children;
      for(auto parent:layer) {
        Divider parts(parent);
        std::array<U,4> mass{};
        U n=0;
        for(auto& m:mass) {m=mix(++checked)%9;n+=m;}
        for(auto m:mass) children.push_back(parts.take(m,std::max(n,1u)));
      }
      layer.swap(children);
    }
    Word r=mix(id)%unit;
    std::vector<U> done(layer.size());
    for(U b=0;b<=7;++b) {
      Word step=unit>>b;
      std::vector<U> claimed(unit/step,none);
      for(U i=0;i<layer.size();++i) {
        auto a=layer[i];
        auto slots=a.slots(step,r);
        if(slots.first==slots.past) continue;
        require(i==0 || layer[i-1].lo+layer[i-1].m<=a.lo,"overlap");
        if(b && a.count(2*step,r)) {require(done[i]==1,"unprocessed old point");continue;}
        require(!done[i] && claimed[slots.first]==none,"repeated terminal");
        claimed[slots.first]=i;
        ++done[i];
      }
      // Reconstruct the new trial list from the point stream at a
      // pause, without retaining the list of already completed leaves.
      for(U cursor=0;cursor<=claimed.size();++cursor) {
        ++pauses;
        U leaf=0;
        for(U k=cursor;k<claimed.size();++k) {
          Word z=(r%step)+k*step;
          while(leaf<layer.size() && layer[leaf].lo+layer[leaf].m<=z) ++leaf;
          U found=none;
          if(leaf<layer.size() && layer[leaf].lo<=z) {
            auto a=layer[leaf];
            if((k==0 || z-step<a.lo) && (!b || !a.count(2*step,r))) found=leaf;
          }
          require(found==claimed[k],"restart would duplicate or miss a trial");
        }
      }
    }
    for(U i=0;i<layer.size();++i) {
      if(!layer[i].count(unit>>7,r)) ++done[i];
      require(done[i]==1,"complement does not partition the input");
      ++leaves;
    }
  }
  fragments::csv(std::cout,"stream",7,checked,pauses,leaves);
}
void division() {
  Word cases=0,hard=0;
  for(U j=1;j<=65536;++j) {
    Word parent=mix(j)%(unit+1),sum=1+(mix(2*j)>>1),score=mix(2*j+1)%(sum+1);
    Word expected=Word(Wide(parent)*score/sum);
    U shift=j%57;
    Wide big=Wide(score)<<shift;
    require(divide(parent,big,Wide(sum)<<shift)==expected,"inexact interval split");
    hard+=big>(~Wide(0)>>44);
    ++cases;
  }
  fragments::csv(std::cout,"quotient",44,cases,hard,0);
}
}
int main() {
  std::cout<<"kind,width,cases,offsets,tests\n";
  for(U i=0;i<=6;++i) intervals(i);
  for(U i=0;i<=4;++i) groups(i);
  streams();
  division();
}
