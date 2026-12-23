#pragma once
// A successful probe exposes a complete DFS traversal of every branch
// earlier than the winner at each node of the final spine. It reveals
// nothing about later branches except their visible values.
#include "tape.hpp"

namespace repr {
struct Step {
  U node;        // original frame
  Row cost;      // cost of all preceding siblings
  Row rank;      // winning rank among permitted rows
  Row width;     // number of permitted rows including any untried
  Row value;
};
struct Success {
  U trial,work;
  std::array<Step,40> steps;
};
struct Catalog {
  std::vector<Success> live;
  Word budget=0,success=0,dead=0,capped=0;
  explicit Catalog(const Tape& t) {
    for(U id=0;id<t.nodes.size();id=t.nodes[id].next) {
      auto& root=t.nodes[id];
      budget+=root.cost;
      if(root.status==Dead) {dead+=root.cost;continue;}
      if(root.status==Capped) {capped+=root.cost;continue;}
      success+=root.cost;
      auto& record=live.emplace_back();
      record.trial=root.parent;
      record.work=root.cost;
      U current=root.next-1;
      U prior=0;
      for(int h=39;h>=0;--h) {
        auto& node=t.nodes[current];
        require(node.depth==h && node.status==Live && node.tried,"bad positive spine");
        auto values=t.pool[node.dom[0]].subspan(node.skip);
        U k=node.tried-1;
        require(values.size()>k && node.cost>prior,"wrong winner");
        auto& step=record.steps[h];
        step={current,Row(node.cost-1-prior),Row(k),Row(values.size()),values[k]};
        require(step.cost>=k && (k || !step.cost),"bad cost decomposition");
        if(h<39)
          require(step.value==t.nodes[record.steps[h+1].node].row,"wrong path");
        current=node.parent;
        prior=node.cost;
      }
      require(record.steps[0].node==id && current==root.parent,"wrong trial");
    }
    require(budget==success+dead+capped,"incorrect bill");
  }
};
} // namespace repr
