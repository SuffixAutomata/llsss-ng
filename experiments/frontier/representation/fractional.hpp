#pragma once
#include "blocks.hpp"
namespace blocks {
// Price every true edge, including those outside private rectangles.
// All rounded gains are rounded down. A lost or extra edge has its
// penalty rounded up. The largest integer product is 5,000,000 * 2^40.
constexpr W unit=1ULL<<40;
struct Certificate {
  U lower=0,t=0,cut=0;
  W gain=0;
  char side='-';
  void offer(U errors,char dir,U limit,U threshold,W s) {
    W cost=(unit*errors+threshold-1)/threshold;
    if(s<=cost) return;
    U r=(s-cost+unit-1)/unit;
    if(r>lower) *this={r,threshold,limit,s,dir};
  }
};
struct Dual {
  Certificate numerical,boolean;
};
using Degrees=vector<pair<U,U>>;
struct Pricing {
  vector<U> errors;
  vector<Dual> table;
  explicit Pricing(const Bounds& b) {
    for(auto& t:b.tests) errors.push_back(t.miss+t.extra);
    table.resize(errors.size());
  }
  // Cauchy at each retained column gives AA' <= diag(h), where h is
  // the sum of those columns' degrees at a row. Scale the rows down.
  // For fixed trimming, the optimal scale threshold is determined by
  // a quantile of h weighted by retained edge count.
  void diagonal(const Side& a,const Side& b,const vector<U>& degree,char dir,U n) {
    vector<U> counts(n+1),touched;
    U max_degree=*max_element(degree.begin(),degree.end());
    for(U cutoff : {1u,2u,4u,8u,16u,32u,64u,128u,512u,2048u,n}) {
      cutoff=min(cutoff,max_degree);
      touched.clear();
      for(U i=0;i<a.size();++i) {
        U h=0,mass=0;
        for(U j:a.neighbors(i)) if(degree[j]<=cutoff) {
          h+=degree[j]*b.weight[j];
          mass+=b.weight[j];
        }
        if(!mass) continue;
        if(!counts[h]) touched.push_back(h);
        counts[h]+=mass*a.weight[i];
      }
      sort(touched.begin(),touched.end());
      W total=0;
      for(U h:touched) total+=unit*counts[h]/h;
      U prefix=0;
      for(U h:touched) {
        U end=prefix+counts[h];
        for(U j=0;j<errors.size();++j) if(prefix<=errors[j] && errors[j]<end)
          table[j].numerical.offer(errors[j],dir,cutoff,h,total+unit*prefix/h);
        prefix=end;
        total-=unit*counts[h]/h;
        counts[h]=0;
      }
      require(!total && prefix<=n,"diagonal charge");
      if(cutoff==max_degree) break;
    }
  }
  // Boolean covers allow arbitrary edge weights z<=1/t as long as
  // sum_j z_ij * degree(j) <= 1 at each row i. Fill columns of small
  // degree first at every row, allowing a fractional last entry.
  void fractional(const Side& a,const Side& b,const vector<U>& degree,char dir,U n) {
    vector<U> cap;
    for(U p=1;p<=n;p*=2) {
      cap.push_back(p);
      if(p>1 && p+p/2<=n) cap.push_back(p+p/2);
    }
    if(cap.back()!=n) cap.push_back(n);
    vector<W> score(cap.size());
    Degrees data;
    for(U i=0;i<a.size();++i) {
      data.clear();
      for(U j:a.neighbors(i)) data.emplace_back(degree[j],b.weight[j]);
      sort(data.begin(),data.end());
      U full=0,cost=0,k=0;
      for(U index=0;index<cap.size();++index) {
        U t=cap[index];
        while(k<data.size() && cost+data[k].first*data[k].second<=t) {
          cost+=data[k].first*data[k].second;
          full+=data[k].second;
          ++k;
        }
        W weight=unit*full/t;
        if(k<data.size()) weight+=unit*(t-cost)/t/data[k].first;
        score[index]+=weight*a.weight[i];
      }
    }
    for(U j=0;j<errors.size();++j) for(U i=0;i<cap.size();++i)
      table[j].boolean.offer(errors[j],dir,0,cap[i],score[i]);
  }
  void run(const Matrix& m,U n) {
    diagonal(m.x,m.y,m.dy,'x',n);
    diagonal(m.y,m.x,m.dx,'y',n);
    fractional(m.x,m.y,m.dy,'x',n);
    fractional(m.y,m.x,m.dx,'y',n);
  }
};
} // namespace blocks
