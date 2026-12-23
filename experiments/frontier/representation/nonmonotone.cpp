// A trial 266885, choice 96. Small counterexample to monotonicity of
// the implementation with opportunistic second-pass source pruning.
// This input is self-contained so the source checkpoint is unnecessary.
#include "deduction.hpp"
#include "predictive.hpp"
using namespace repr;
int main() {
  Source src{"E20","","B36/S245","",fragments::geom(8,3,10,"even","B36/S245")};
  auto table=table_for(src);
  predict::Block block(*table);
  rlife::llsss::rows::Order order(rlife::llsss::Geometry::parse("3c8-f2b"));
  using Cycle=rlife::llsss::rows::ProjectedCycle<16>;
  Cycle cycle(order,rlife::llsss::RuleTable::parse(src.rule),rlife::llsss::EdgeMode::Even,10,false);
  std::array<Row,17> path{0,80,16,0,64,0,32,80,128,49,96,64,104,240,3,116,96};
  Row* t=path.data()+16;
  block.closure(t);
  Pool pool;
  Cycle::Payload small{{{96,97,100,104,160,161,164,168,176,177},{36,72,80,81,145},
                        {224,225,226,228,229,230},{7,23,39,71,135,151,263,279,295},{10,358}}},big;
  for(U j=0;j<5;++j) {
    big[j]=block.guess[j];
    require(std::ranges::includes(big[j],small[j]),"bad initial inclusion");
  }
  auto rule=make_table();
  std::cout<<"parent,initial_y,initial_m,forward_y,forward_m,join_m,final_m,contains_220\n";
  for(auto src:{&small,&big}) {
    auto& input=*src;
    Cycle::State start,child;
    cycle.load(start,input);
    require(cycle.extend(t,0,SIZE_MAX,start,child,96),"rejected old row");
    Deductions trace(rule,pool);
    trace.t=t;trace.x=96;
    for(U j=0;j<5;++j) {
      trace.old[j]=input[j];
      trace.values[j]=input[j];
    }
    auto& ms=trace.values[5];
    rule.materialize(t[-6],input[2],t[-11],t[-3],96,[&](Row m){ms.push_back(m);});
    auto before=ms.size();
    require(!trace.propagate(),"lost initial support");
    auto count=ms.size();
    const auto& ys=trace.values[3];
    auto forward=ys.size();
    require(input[2].size()*ms.size()*ys.size()>128 && ms.size()<=128,"expected the shallow join");
    List after;
    for(auto m:ms) for(auto z:trace.values[2]) {
      List vs;
      rule.materialize(t[-4],input[4],t[-9],t[-1],z,[&](Row v){vs.push_back(v);});
      if(std::ranges::any_of(vs,[&](Row v){return rule.through(t[-1],v,t[-6],z,m);})) {
        after.push_back(m);break;
      }
    }
    require(!trace.join(),"lost joint support");
    for(U j=1;j<=5;++j)
      require(*child.lists[j]==trace.values[j],"wrong propagation");
    bool contains=std::ranges::binary_search(ms,220);
    require(contains==(&input==&small) && std::ranges::binary_search(after,220),"changed counterexample");
    require(!std::ranges::any_of(ys,[&](Row y){return rule.through(t[-3],220,t[-8],96,y);}),
            "unexpected support for 220");
    fragments::csv(std::cout,&input==&small?"archive":"fresh",input[3].size(),before,forward,
                   count,after.size(),ms.size(),U(contains));
  }
}
