#pragma once
// Lower certificates for a union of rectangles with lost and spurious
// entries. See APPROX_RANK.md. All certificate inequalities use integers.
#include "../fragments/diagram.hpp"

namespace blocks {
using namespace std;
using fragments::require;
using U=uint32_t;
using W=uint64_t;
constexpr U scale=8192;
constexpr W scale2=W(scale)*scale;
constexpr U maximum=5000000;
constexpr array<pair<U,U>,9> prices{
    {{0,0},{1,0},{10,0},{50,0},{0,1},{0,10},{0,100},{1,1},{10,10}}};
struct Lower {
  string name;
  U n=0,area=0,lower=0,ignored=0,cap=0;
  W gain=0;
};
struct Upper {
  string name;
  U n=0,missed=0,extra=0,upper=~U(0);
};
struct Test {
  U miss,extra;
  Lower lo;
  Upper hi;
};
using Histogram=vector<pair<U,U>>; // (weight, multiplicity) in increasing weight
inline U root(W n) {
  U v=std::sqrt(double(n));
  while(W(v)*v>n) --v;
  while(W(v+1)*(v+1)<=n) ++v;
  return v;
}

struct Bounds {
  U entries;
  array<Test,prices.size()> tests{};
  explicit Bounds(U n):entries(n) {
    require(n && n<=maximum,"size outside certified arithmetic range");
    for(U i=0;i<prices.size();++i) {
      tests[i].miss=n*prices[i].first/100;
      tests[i].extra=n*prices[i].second/100;
    }
  }
  static vector<U> thresholds() {
    vector<U> v;
    for(U k=scale;k<=scale*2300;k+=k/16) v.push_back(k);
    return v;
  }
  // Under deletion the discounted weight per lost one decreases with
  // block size. Charge all of a partially lost block as a conservative
  // simplification when extra admissions are also allowed.
  void lower(const string& name,const Histogram& hist) {
    U total=0,area=0;
    vector<U> radical;
    for(auto [w,n]:hist) {
      total+=n;
      area+=w*n;
      radical.push_back(root(w*scale2));
    }
    require(area<=entries,"invalid submatrix size");
    static const vector<U> caps=thresholds();
    for(auto& [d,f,lo,hi]:tests) {
      if(d>=area) continue;
      U first=0,gone=0,left=d;
      while(hist[first].first*hist[first].second<=left) {
        auto [w,num]=hist[first++];
        left-=w*num;gone+=num;
      }
      U skip=left/hist[first].first;
      if(!f) {
        U count=total-gone-skip;
        if(count>lo.lower) lo={name,total,area,count,gone+skip,scale,scale2*count};
        continue;
      }
      skip+=left%hist[first].first!=0;
      const U ignored=gone+skip;
      U remain=total-ignored;
      W sum=0,squares=0;
      for(U c:caps) {
        while(first<hist.size() && radical[first]<c) {
          W b=radical[first],num=hist[first++].second-skip;
          sum+=b*num;
          squares+=b*b*num;
          remain-=num;
          skip=0;
        }
        // 2*c*sum <= 2 * (8192*2300) * (8192*5e6).
        // remain*c*c and squares are at most 8192^2 times the area.
        W base=W(c)*c,gain=W(remain)*base+2*c*sum-squares;
        W cost=scale2*f;
        if(gain>cost) {
          U rank=(gain-cost+base-1)/base;
          if(rank>lo.lower) lo={name,total,area,rank,ignored,c,gain};
        }
        if(first==hist.size() && W(c)*sum>=squares+cost) break;
      }
    }
  }
  // A partition into disjoint rectangles. Remove the smallest first.
  // Among rectangles of the same dimensions, pairwise merging costs
  // at most twice their common area in extra cells. Double both nominal
  // dimensions and repeat. Each successive merge has increasing cost.
  struct Piece {
    U area,rows,cols;
    auto operator<=>(const Piece&) const=default;
  };
  void upper(const string& name,const vector<pair<U,U>>& sizes) {
    vector<Piece> all;
    U total=0;
    for(auto [a,b]:sizes) if(a && b) {
      all.push_back({a*b,a,b});
      total+=a*b;
    }
    require(total==entries,"rectangles do not partition the relation");
    sort(all.begin(),all.end());
    vector<pair<Piece,U>> groups;
    for(auto p:all) {
      if(groups.empty() || groups.back().first!=p) groups.emplace_back(p,0);
      ++groups.back().second;
    }
    set<U> budgets;
    for(auto& t:tests) budgets.insert(t.miss);
    for(U d:budgets) {
      U left=d,omitted=0;
      vector<pair<U,U>> pairs;
      for(auto [p,n]:groups) {
        U skip=min(n,left/p.area);
        left-=skip*p.area;
        omitted+=skip;
        n-=skip;
        for(W w=p.area;n>=2 && 2*w<=entries;w*=4,n/=2)
          pairs.emplace_back(2*w,n/2);
      }
      sort(pairs.begin(),pairs.end());
      for(auto& [miss,f,lo,hi]:tests) if(miss==d) {
        U spare=f,count=all.size()-omitted;
        for(auto [cost,n]:pairs) {
          if(cost>spare) break;
          U k=min(n,spare/cost);
          count-=k;
          spare-=k*cost;
        }
        if(count<hi.upper) hi={name,U(all.size()),miss-left,f-spare,count};
      }
    }
  }
};
} // namespace blocks
