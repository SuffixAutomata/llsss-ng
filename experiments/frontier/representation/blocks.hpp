#pragma once
#include "block_bound.hpp"

namespace blocks {
using fragments::View;
constexpr U none=UINT32_MAX;
inline U id(const View& a,U i) { return a.id.empty()?i:a.id[i]; }

// Collapse identical neighborhoods by exact comparison. A link in the
// quotient means every pair between its two classes is an original edge.
struct Side {
  U raw;
  vector<U> offset,link,cls,first,weight;
  U size() const { return weight.size(); }
  span<const U> neighbors(U i) const {
    return span(link).subspan(offset[i],offset[i+1]-offset[i]);
  }
  Side(const View& a,const View& b,U n):raw(a.n),offset(a.n+1),link(n),cls(a.n) {
    for(U i=0;i<n;++i) ++offset[id(a,i)];
    partial_sum(offset.begin(),offset.end(),offset.begin());
    for(U i=0;i<n;++i) link[--offset[id(a,i)]]=id(b,i);
    vector<U> dict(bit_ceil(2*raw),none);
    for(U i=0;i<raw;++i) {
      auto begin=link.begin()+offset[i],end=link.begin()+offset[i+1];
      sort(begin,end);
      W hash=0;
      U last=none;
      for(auto x:neighbors(i)) {
        require(x!=last,"non-injective coordinates");
        hash=hash*0x9e3779b97f4a7c15ULL+x+1;
        last=x;
      }
      U z=fragments::mix(hash)&(dict.size()-1);
      while(dict[z]!=none && !ranges::equal(neighbors(i),neighbors(dict[z])))
        z=(z+1)&(dict.size()-1);
      if(dict[z]==none) {
        dict[z]=i;
        cls[i]=first.size();
        first.push_back(i);
        weight.push_back(1);
      } else ++weight[cls[i]=cls[dict[z]]];
    }
  }
  void compact(const Side& other) {
    vector<U> start{0};
    U dest=0;
    for(U t=0;t<size();++t) {
      for(U x:neighbors(first[t])) {
        U k=other.cls[x];
        if(x==other.first[k]) link[dest++]=k;
      }
      start.push_back(dest);
    }
    link.resize(dest);
    offset=std::move(start);
  }
  vector<U> degree(const Side& other) const {
    vector<U> n(size());
    for(U i=0;i<size();++i)
      for(U j:neighbors(i)) n[i]+=other.weight[j];
    return n;
  }
};

struct Matrix {
  Side x,y;
  vector<U> dx,dy;
  Matrix(const View& a,const View& b,U n):x(a,b,n),y(b,a,n) {
    x.compact(y);y.compact(x);
    dx=x.degree(y);dy=y.degree(x);
    require(x.link.size()==y.link.size(),"quotient mismatch");
    require(inner_product(dx.begin(),dx.end(),x.weight.begin(),W(0))==n &&
            inner_product(dy.begin(),dy.end(),y.weight.begin(),W(0))==n,
            "invalid rectangle mass");
  }
  void upper(Bounds& bounds) const {
    vector<pair<U,U>> side;
    for(U i=0;i<x.size();++i) side.emplace_back(x.weight[i],dx[i]);
    bounds.upper("rows",side);
    side.clear();
    for(U i=0;i<y.size();++i) side.emplace_back(dy[i],y.weight[i]);
    bounds.upper("cols",side);
    // Each edge belongs to the more populous of its endpoint stars.
    // This partitions the edges even in ties.
    side.clear();
    vector<U> other(y.size());
    for(U i=0;i<x.size();++i) {
      U used=0;
      for(U j:x.neighbors(i)) {
        if(dx[i]*x.weight[i]>=dy[j]*y.weight[j]) used+=y.weight[j];
        else other[j]+=x.weight[i];
      }
      if(used) side.emplace_back(x.weight[i],used);
    }
    for(U j=0;j<y.size();++j) if(other[j]) side.emplace_back(other[j],y.weight[j]);
    bounds.upper("larger",side);
  }
};

struct Private {
  const Side &a,&b;
  vector<U> count,which;
  vector<bool> kept;
  explicit Private(const Side& x,const Side& y):
      a(x),b(y),count(y.size()),which(y.size()),kept(x.size(),true) {
    for(U i=0;i<a.size();++i) for(U j:a.neighbors(i)) {
      ++count[j]; which[j]^=i;
    }
  }
  // The opposite coordinates retained have exactly one adjacent
  // surviving class. This gives disjoint all-one rectangles.
  Histogram proof() const {
    vector<U> sizes(a.size());
    U max_area=0;
    for(U j=0;j<b.size();++j) if(count[j]==1) {
      require(kept[which[j]],"private column owner");
      sizes[which[j]]+=b.weight[j];
    }
    for(U i=0;i<a.size();++i) {
      sizes[i]*=a.weight[i];
      max_area=max(max_area,sizes[i]);
    }
    vector<U> hist(max_area+1);
    for(auto w:sizes) ++hist[w];
    Histogram out;
    for(U i=1;i<=max_area;++i) if(hist[i]) out.emplace_back(i,hist[i]);
    return out;
  }
  void drop(U i) {
    require(kept[i],"already removed");
    for(U j:a.neighbors(i)) {
      --count[j];which[j]^=i;
    }
    kept[i]=false;
  }
  void improve(bool reverse) {
    for(U i=0;i<a.size();++i) {
      U v=reverse?a.size()-1-i:i;
      if(!kept[v]) continue;
      U loss=0,gain=0;
      for(U j:a.neighbors(v)) {
        if(count[j]==1) loss+=a.weight[v]*b.weight[j];
        if(count[j]==2) gain+=a.weight[which[j]^v]*b.weight[j];
      }
      if(!loss || gain>loss) drop(v);
    }
  }
  // Make a column private for as many classes as possible without
  // ever destroying a witness. Choose a least contested neighbor.
  void reserve() {
    vector<bool> busy(b.size());
    for(U i=0;i<a.size();++i) if(kept[i]) {
      U at=none,price=none;
      for(U j:a.neighbors(i)) if(count[j]<price) {
        if(!busy[j]) {at=j;price=count[j];}
        if(price==1) break;
      }
      if(at==none) {drop(i);continue;}
      for(U j:a.neighbors(i)) busy[j]=true;
      for(U h:b.neighbors(at)) if(kept[h] && h!=i) drop(h);
    }
  }
};
} // namespace blocks
