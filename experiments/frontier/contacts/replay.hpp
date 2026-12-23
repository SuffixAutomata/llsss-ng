#pragma once
// Replay the exact 40-row probes already measured in late_replay.cpp.
// Rebuild each input by following its single recorded path, sharing
// common ancestors. Budget, lower bound and enumeration order are fixed.
#include "sample.hpp"
#if !defined(__AVX2__)
#error These E20 timings require the AVX2 chain dispatch in row_support.hpp.
#endif
namespace contact {
// Reproduce the nested transfer used when these traces were collected.
template<class Table> struct Nested:Table {
  using Table::Table;
  using Row=even20::Row;
  bool chain(Row z,const List& qs,Row c,Row m,Row e,Row x,const List& ys)const{
    for(auto y:ys){
      bool hit=false;
      this->materialize(c,{&m,1},e,x,y,[&](Row u){
        if(!hit)hit=std::ranges::any_of(qs,[&](Row q){return this->through(z,q,c,m,u);});
      });
      if(hit)return true;
    }
    return false;
  }
};
struct Metric{
  Word paths=0,choices=0,kept=0,capped=0,nodes=0;
};
template<class Transfer> struct Replay {
  using Impl=rows::ProjectedCycle<16,Transfer>;
  const rows::Order order{Geometry::parse("3c8-f2b")};
  const RuleTable rule=RuleTable::parse("B36/S245");
  const Impl cycle{order,rule,EdgeMode::Even,10,false};
  typename Impl::Payload payload;
  std::array<typename Impl::State,65> stack;
  std::array<Row,80> buf{};
  Row* const root=buf.data()+16;
  List bound;
  Metric metric;
  U visits=0,limit=0;
  bool cap=false;
  explicit Replay(const Record& s):bound(s.bound){
    std::copy_n(s.path.data(),16,buf.data());
    std::copy(s.domain.begin(),s.domain.end(),payload.begin());
    cycle.load(stack[0],payload);
  }

  bool walk(U j,bool matching){
    const U k=j%8;
    matching=matching && j<bound.size();
    for(Row x:*stack[j].lists[k]){
      if(matching && x<bound[j])continue;
      if(visits==8192){cap=true;return true;}
      require(++visits<=limit,"traversal diverged from saved cost");
      if(!cycle.extend(root+j,k,SIZE_MAX,stack[j],stack[j+1],x))continue;
      if(j==63 || walk(j+1,matching && x==bound[j]))return true;
    }
    return false;
  }
  bool probe(const Trial& t){
    visits=0;limit=t.probe;cap=false;
    bool match=bound.size()>24 && std::equal(t.path.begin(),t.path.end(),bound.begin());
    bool ok=walk(24,match);
    require(visits==t.probe && ok==bool(t.alive) && cap==bool(t.capped),"changed probe result");
    return ok;
  }
  void run(const std::vector<Trial>& records){
    metric={};
    U begin=0;
    for(auto& t:records){
      if(metric.paths){
        begin=std::mismatch(t.path.begin(),t.path.end(),root).first-t.path.begin();
        require(begin<24,"duplicate trace entry");
      }
      metric.nodes+=24-begin;
      for(U j=begin;j<24;++j)
        require(cycle.extend(root+j,j%8,SIZE_MAX,stack[j],stack[j+1],t.path[j]),"input mismatch");
      bool ok=probe(t);
      ++metric.paths;metric.choices+=visits;metric.kept+=ok;metric.capped+=cap;
    }
  }
};
inline auto subset(std::string family,U stride,U offset,U block){
  auto a=trials(family);
  if(stride==1)return a;
  // Sample whole blocks so that consecutive sibling queries stay adjacent.
  require(stride && offset<stride && block,"invalid block sample");
  std::vector<Trial> v;
  for(U i=0;i<a.size();++i)if(i/block%stride==offset)v.push_back(a[i]);
  require(!v.empty(),"no sampled records");
  return v;
}
} // namespace contact
