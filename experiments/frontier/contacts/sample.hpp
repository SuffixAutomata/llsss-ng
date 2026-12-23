#pragma once
#include "grid.hpp"
#include <rlife/row_support.hpp>
#include <iostream>
#include <chrono>

namespace contact {
using namespace rlife::llsss;
using Cycle=rows::ProjectedCycle<16>;
using Clock=std::chrono::steady_clock;
inline double elapsed(Clock::time_point t){
  return std::chrono::duration<double>(Clock::now()-t).count();
}
inline std::string tag(std::string family){
  require(family=="A"||family=="B","expected family A or B");
  return family=="A"?"7986-54":"7927-243";
}
inline Record seed(std::string family){
  return read_seed("experiments/frontier/search-results/engine/late/"+tag(family)+".txt");
}
inline auto trials(std::string family){
  return read_trials("build/wave/check-"+tag(family)+".trials");
}
inline Lists as_lists(const Domains& d){
  Lists v;
  std::copy(d.begin(),d.end(),v.begin());
  return v;
}
inline Lists as_lists(const Cycle::State& s,U offset=0){
  Lists v;
  for(U j=0;j<5;++j)v[j]=*s.lists[(offset+j)%8];
  return v;
}

struct Preparation {
  const rows::Order order{Geometry::parse("3c8-f2b")};
  const RuleTable rule=RuleTable::parse("B36/S245");
  const Cycle cycle{order,rule,EdgeMode::Even,10,false};
  Cycle::Payload payload;
  std::array<Cycle::State,65> stack;
  std::array<Row,80> buf{};
  Row* const root=buf.data()+16;
  explicit Preparation(const Record& s){
    std::copy_n(s.path.data(),16,buf.data());
    std::copy(s.domain.begin(),s.domain.end(),payload.begin());
    cycle.load(stack[0],payload);
  }
  Lists prepare(const Trial& t){
    for(U j=0;j<24;++j)require(cycle.extend(root+j,j%8,SIZE_MAX,stack[j],stack[j+1],t.path[j]),
                              "cannot recover domain");
    return as_lists(stack[24]);
  }
};
struct Case{
  const Trial* trace;
  Domains domains;
  const Row* past()const{return trace->path.data()+8;}
};
inline std::vector<Case> sample(Preparation& p,const std::vector<Trial>& a,U n){
  require(n && n<=a.size(),"invalid sample count");
  std::vector<Case> v;
  for(U j=0;j<n;++j){
    U i=(Word(j)*2+1)*a.size()/(2*n);
    const auto& t=a[i];
    auto& x=v.emplace_back();
    x.trace=&t;
    auto lists=p.prepare(t);
    for(U k=0;k<5;++k)x.domains[k].assign(lists[k].begin(),lists[k].end());
  }
  return v;
}
} // namespace contact
