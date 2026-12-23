#pragma once
// Three periods of a five-target 3c/8 strip. Only straight physical
// equations and the seed lists enter the two local counting models.
#include "deduction.hpp"
#include "../fragments/observed.hpp"

namespace repr {
constexpr U shapes=1U<<16;
constexpr U next_phase(U s) {return (s+3)%8;}
constexpr U previous(U s) {return (s+5)%8;}
constexpr U increment(U s) {return 1U<<(2*s);}

struct Shape {
  U id=0,depth=0,peak=0;
  int q[8]{};
  U pos[8]{};
  U n=0;
  std::vector<U> group;
  U at(U i) const {return group.empty()?i:group[i];}
  bool init(U code) {
    id=code;
    for(U s=0;s<8;++s) {
      U a=(code>>(2*s))&3;
      depth+=a;
      pos[s]=s+8*a;
      q[s]=int(s<5)+int((code>>(2*next_phase(s)))&3)-int(a);
      if(q[s]<0) return false;
      peak=std::max(peak,U(q[s]));
    }
    return std::accumulate(q,q+8,0)==5;
  }
  template<class Fn> void moves(Fn yield) const {
    for(U start=0;start<8;++start) {
      U x=start,after=id;
      for(U r=1;r<=8 && pos[x]<24;++r,x=next_phase(x)) {
        after+=increment(x);
        if(q[x]) {
          yield(start,after,r);
          break;
        }
      }
    }
  }
};

struct Cohort {
  U n;
  std::array<std::vector<Row>,24> row,one,two;
  Record root;
  explicit Cohort(std::string f,std::string pop,bool cost):root(seed(f)) {
    auto trials=fragments::observed(f,pop);
    n=trials.size();
    for(U j=0;j<24;++j) {
      row[j].resize(n);
      one[j].resize(n);two[j].resize(n);
    }
    const auto table=make_table();
    #pragma omp parallel for schedule(dynamic,1024)
    for(U i=0;i<n;++i) {
      auto& y=trials[i].path;
      auto read=[&](int t){return t<0?root.path[16+t]:y[t];};
      for(int j=0;j<24;++j) {
        row[j][i]=y[j];
        if(!cost) continue;
        auto a=read(j-16),b=read(j-8),c=read(j-5);
        require(table.evolve(a,b,y[j])==c,"illegal observed transition");
        U d=0,e=0;
        auto count=[&](Row x){
          ++d;
          if(j+3<24 && table.direct(b,x,read(j+3))) ++e;
        };
        if(j<5) {
          require(std::ranges::binary_search(root.domain[j],y[j]),"lost seed value");
          for(auto x:root.domain[j]) count(x);
        } else table.enumerate(a,b,c,count);
        require(d && (j+3>=24 || e),"observed support absent");
        one[j][i]=d;two[j][i]=e;
      }
    }
  }
};

struct Terrain {
  std::vector<Shape> cuts{shapes};
  std::array<std::vector<U>,25> levels;
  U maxq;
  explicit Terrain(U peak):maxq(peak) {
    for(U id=0;id<shapes;++id) {
      auto& a=cuts[id];
      if(a.init(id) && a.peak<=maxq) levels[a.depth].push_back(id);
      else a.peak=none;
    }
  }
  // Each group's representative is the first input in the group.
  // Extend a partition by one column of row symbols. The lists link
  // distinct child values at each parent. No hashes are used here.
  void make(const Cohort& data,U id,std::vector<U>& link) {
    auto& a=cuts[id];
    if(!id) {
      a.group.assign(data.n,0);
      a.n=1;
      return;
    }
    U column=0,top=0;
    const Shape* old=nullptr;
    for(U s=0;s<8;++s) if(a.pos[s]>=8) {
      auto& q=cuts[id-increment(s)];
      if(q.peak<=maxq && q.n>top) {
        top=q.n;old=&q;column=a.pos[s]-8;
      }
    }
    require(old,"no predecessor");
    if(top==data.n) {a.n=top;return;}
    const auto& v=data.row[column];
    link.resize(data.n);
    a.group.resize(data.n);
    U size=0;
    for(U i=0;i<data.n;++i) {
      U j=old->at(i);
      if(i==j) {
        a.group[i]=i;link[i]=0;++size;
      } else if(v[j]==v[i]) a.group[i]=j;
      else {
        U k=link[j];
        while(k && v[k]!=v[i]) k=link[k];
        if(!k) {
          link[i]=link[j];link[j]=k=i;
          ++size;
        }
        a.group[i]=k;
      }
    }
    a.n=size;
    if(size==data.n) std::vector<U>().swap(a.group);
  }
};
} // namespace repr
