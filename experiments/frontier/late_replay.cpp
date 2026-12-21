// Replay a chronological 24 + 40 step from a saved 3c/8 even-20 root.
// No scheduling, cache, checkpoint writes, or first-solution stopping.
#include "even20_records.hpp"
#include <rlife/row_support.hpp>
#include <iostream>

namespace {
using namespace even20;
using namespace rlife::llsss;
using Cycle=rows::ProjectedCycle<16>;

struct Replay {
  const rows::Order order{Geometry::parse("3c8-f2b")};
  const RuleTable rule=RuleTable::parse("B36/S245");
  const Cycle cycle{order,rule,EdgeMode::Even,10,false};
  Cycle::Payload input;
  std::array<Cycle::State,65> stack;
  std::array<Row,80> rows{};
  Row* const root=rows.data()+16;
  const List* bound=nullptr;
  std::ofstream output;
  Word choices=0,probes=0,generated=0,kept=0,capped=0;
  unsigned budget=0;
  bool cap=false;

  template<bool probe>
  bool visit(unsigned d,bool matching,unsigned blank) {
    auto& state=stack[d];
    auto& child=stack[d+1];
    const int r=d%8;
    matching=matching && d<bound->size();
    const Row lower=matching ? bound->at(d) : 0;
    for(Row x:*state.lists[r]) {
      if(x<lower) continue;
      if constexpr(probe) {
        if(!budget) {
          ++capped;
          cap=true;
          return true;
        }
        --budget;
        ++probes;
      }
      ++choices;
      if(!cycle.extend(root+d,r,SIZE_MAX,state,child,x)) continue;
      auto zeros=x?0:blank+1;
      require(zeros<16,"sample contains a completion");
      const bool equal=matching && x==lower;
      if constexpr(probe) {
        if(d+1==64 || visit<true>(d+1,equal,zeros)) return true;
      } else if(d+1<24) {
        visit<false>(d+1,equal,zeros);
      } else {
        ++generated;
        budget=8192;
        cap=false;
        bool alive=visit<true>(24,equal,zeros);
        kept+=alive;
        if(output.is_open()) {
          Trial t{};
          std::copy_n(root,24,t.path.begin());
          t.probe=8192-budget;
          t.alive=alive;
          t.capped=cap;
          output.write(reinterpret_cast<const char*>(&t),sizeof(t));
        }
      }
    }
    return false;
  }

  void run(const Record& r) {
    choices=probes=generated=kept=capped=0;
    const auto w=r.window();
    std::copy(w.begin(),w.end(),rows.begin());
    bound=&r.bound;
    std::copy(r.domain.begin(),r.domain.end(),input.begin());
    for(unsigned i=0;i<5;++i)
      for(auto x:input[i])
        require(cycle.table.evolve(w[i],w[i+8],x)==w[i+11],"invalid starting domain");
    cycle.load(stack[0],input);
    unsigned zeros=0;
    for(auto i=w.rbegin();i!=w.rend() && !*i;++i) ++zeros;
    require(zeros<16,"blank window");
    visit<false>(0,!bound->empty(),zeros);
    std::cout<<r.block<<','<<r.index<<','<<choices<<','<<generated<<','<<probes<<','<<kept<<','
             <<capped<<'\n'<<std::flush;
  }
};

void extract(const Record& record) {
  std::cout<<record.block<<' '<<record.index<<' '<<record.path.size()<<'\n';
  unsigned i=0;
  for(Row x:record.window())
    std::cout<<(i++?" ":"")<<x;
  std::cout<<'\n';
  auto write=[](const List& list) {
    std::cout<<list.size();
    for(auto x:list) std::cout<<' '<<x;
    std::cout<<'\n';
  };
  write(record.bound);
  for(auto& d:record.domain) write(d);
}
} // namespace

int main(int argc,char** argv) {
  if(argc==5 && std::string_view(argv[1])=="--extract") {
    const auto block=std::stoul(argv[3]),index=std::stoul(argv[4]);
    unsigned found=0;
    read_queue(argv[2],[&](const Record& r){
      if(r.block==block && r.index==index) {
        require(r.path.size()==1898,"wrong depth");
        extract(r);
        ++found;
      }
    });
    require(found==1,"missing or repeated record");
    return 0;
  }
  Replay replay;
  std::cout<<"block,index,choices,generated,probes,kept,capped\n";
  if(argc==5 && std::string_view(argv[1])=="--sample") {
    const auto stride=std::stoul(argv[3]),offset=std::stoul(argv[4]);
    require(offset<stride,"invalid sampling stride");
    Word n=0;
    read_queue(argv[2],[&](const Record& r){
      if(r.path.size()==1898 && n++%stride==offset)
        replay.run(r);
    });
    require(n==1185275,"wrong population");
  } else if(argc==3) {
    const auto seed=read_seed(argv[1]);
    replay.output.exceptions(std::ios::badbit|std::ios::failbit);
    replay.output.open(argv[2],std::ios::binary);
    replay.run(seed);
    replay.output.close();
  } else {
    throw std::invalid_argument("late_replay SEED TRIALS | --extract QUEUE BLOCK INDEX | --sample QUEUE STRIDE OFFSET");
  }
}
