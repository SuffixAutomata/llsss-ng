#pragma once

// Read-only analysis of the concrete, finite sets in archived traces.
// No solver code. The binary files made here are local scratch indexes.
#include "../even20_records.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <span>
#include <sstream>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <omp.h>

namespace fragments {
using namespace std;
using even20::require;
using R = uint16_t;
using U = uint32_t;
using W = uint64_t;
using Rows = vector<R>;
using Slice = span<const R>;
constexpr U NS=5;

template<class... T>
void csv(ostream& out,const auto& x,const T&... y) {
  out<<x;
  ((out<<','<<y),...);
  out<<'\n';
}

struct Geo {
  U p,k,w,mirror,birth,survive;  // mirror: zero, odd, even
  U slots() const {return p-k;}
  int bit(R row,int x) const {
    if (x>=int(w)) return 0;
    if (x<0) return mirror==0 ? 0 : (row>>(-x-(mirror==2)))&1;
    return (row>>x)&1;
  }
  int three(R r,int x) const {return bit(r,x-1)+bit(r,x)+bit(r,x+1);}
  int value(int center,int neighbors) const {
    return ((center ? survive : birth)>>neighbors)&1;
  }
  // Includes a one-cell dead halo at every open edge.
  bool valid(R a,R b,R c,R target) const {
    for(int x=mirror?0:-1;x<=int(w);++x) {
      const int live=bit(b,x);
      const int n=three(a,x)+three(b,x)+three(c,x)-live;
      if(value(live,n)!=bit(target,x))return false;
    }
    return true;
  }
  // Four bits, one for each possible sum of the three unknown inputs.
  // At a wrap they encode output live, otherwise encode satisfied.
  U mask(R a,R b,R target,int x,bool wrap) const {
    const int live=bit(b,x);
    const int n=three(a,x)+three(b,x)-live;
    U m=0;
    for(int t=0;t<4;++t)
      m|=(value(live,n+t)==(wrap ? 1 : bit(target,x)))<<t;
    return m;
  }
  bool operator==(const Geo&) const=default;
};

inline Geo geom(U p,U k,U w,string mirror,string rule) {
  require(p<=9 && p>k && p-k<=NS && w>=10 && w<=14,"unsupported width or period");
  require(mirror=="odd" || mirror=="even" || mirror=="bg","unrecognized edge");
  require(rule=="B36/S245" || rule=="B3/S23","unsupported rule");
  return Geo{p,k,w,mirror=="bg"?0u:mirror=="odd"?1u:2u,
             rule=="B36/S245"?72u:8u,rule=="B36/S245"?52u:12u};
}

struct Edge {
  U parent;
  R value;
  R sources;
};
struct Tip {
  U id,block,index;
  R source,bound;
  U d[NS];
  bool operator<(const Tip& b)const {
    return tie(id,source,block,index)<tie(b.id,b.source,b.block,b.index);
  }
  bool same(const Tip& b)const {
    return id==b.id && equal(d,d+NS,b.d);
  }
};

struct Domains {
  vector<U> offsets{0};
  Rows rows;
  U size()const {return offsets.size()-1;}
  Slice operator[](U i)const {
    return Slice(rows.data()+offsets.at(i),offsets.at(i+1)-offsets.at(i));
  }
};

// Lexicographic breadth-first order. Every distinct prefix occurs once.
// A bit in sources says a prefix is represented in that file, including
// when the full record from the file lies at a later depth.
struct Tree {
  Geo g{};
  vector<U> level;  // [level[h],level[h+1])
  vector<Edge> edge;
  vector<Tip> tips;
  Domains dom;
  U height() const {return level.size()-2;}
  U depth(U i) const {return upper_bound(level.begin(),level.end(),i)-level.begin()-1;}
  U up(U i,U n) const {
    while(n--)i=edge[i].parent;
    return i;
  }
  U past(U i,R* window,U n)const {
    while(n) {window[--n]=edge[i].value;i=edge[i].parent;}
    return i;
  }
  array<R,18> window(U i)const {
    array<R,18> v{};
    past(i,v.data(),2*g.p);
    return v;
  }
  vector<U> tip_ids(U h)const {
    vector<U> a;
    for(const auto& t:tips)
      if(t.id>=level.at(h)&&t.id<level.at(h+1)&&(a.empty()||t.id!=a.back()))a.push_back(t.id);
    return a;
  }
  void write(const string& path) const {
    ofstream out(path,ios::binary);
    auto put=[&](const auto& x){out.write((const char*)&x,sizeof(x));};
    auto data=[&](const auto& a){
      put(W(a.size()));
      out.write((const char*)a.data(),a.size()*sizeof(a[0]));
    };
    put(W{0x4146475200000001});put(g);
    data(level);data(edge);data(tips);data(dom.offsets);data(dom.rows);
    out.close();
    require(bool(out),"cannot write scratch index");
  }
  Tree()=default;
  explicit Tree(const string& path,bool read_tips=true) {
    ifstream in(path,ios::binary);
    auto get=[&](auto& x){
      require(bool(in.read((char*)&x,sizeof(x))),"scratch header missing or invalid");
    };
    auto data=[&](auto& a){
      W n;get(n);require(n<=UINT32_MAX,"scratch length out of range");
      a.resize(n);
      require(bool(in.read((char*)a.data(),n*sizeof(a[0]))),"truncated scratch index");
    };
    W magic;get(magic);
    require(magic==0x4146475200000001,"wrong scratch format");get(g);
    data(level);data(edge);
    if(read_tips){data(tips);data(dom.offsets);data(dom.rows);}
  }
};

inline W mix(W x) {
  x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;
  x^=x>>27;x*=0x94d049bb133111ebULL;
  return x^(x>>31);
}

inline W fingerprint(Slice d) {
  W h=d.size();
  for(auto r:d)h=mix(h^r);
  return h;
}

struct Intern {
  Domains& dom;
  unordered_map<W,U> ids;
  explicit Intern(Domains& d):dom(d){}
  U add(Slice d) {
    W key=fingerprint(d);
    while(true){
      auto [it,added]=ids.try_emplace(key,dom.size());
      if(added){
        require(dom.rows.size()+d.size()<UINT32_MAX,"too many domain values");
        dom.rows.insert(dom.rows.end(),d.begin(),d.end());
        dom.offsets.push_back(dom.rows.size());
        return it->second;
      }
      if(ranges::equal(dom[it->second],d))return it->second;
      ++key;
    }
  }
};

inline string trialname(string s) {
  require(s=="A"||s=="B","unknown trial");
  return s=="A"?"7986-54":"7927-243";
}
inline auto trialseed(string s) {
  return even20::read_seed("experiments/frontier/search-results/engine/late/"+trialname(s)+".txt");
}
inline auto trials(string s) {return even20::read_trials("build/wave/check-"+trialname(s)+".trials");}
} // namespace fragments
