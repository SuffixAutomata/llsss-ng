// Replay counters only. A sample at n is taken just before attempt n+1.
// If the probe ended at n there is no sample. Keep chronological
// budget semantics, including the index of the first untried choice.
#include "transducer.hpp"
#include <omp.h>

namespace {
using namespace repr;
struct Snapshot {
  U trial;
  Row spent, depth, peak, open, rest, bound, frames, log_count, high, sum, others, alternatives;
};
static_assert(sizeof(Snapshot)==28);

struct Progress {
  const Tape& tape;
  const InverseCount& count;
  std::vector<Snapshot> samples;
  U spent=0, peak=0, frames=0, trial=0;
  std::array<Row,24+40> rows{};
  Row* const t=rows.data()+24;
  Progress(const Tape& archive,const InverseCount& costs) : tape(archive),count(costs) {}

  void visit(U id,U pending,U mark,U bits,U largest) {
    const auto& node=tape.nodes[id];
    auto list=tape.pool[node.dom[0]];
    U d=node.depth;
    peak=std::max(peak,d);
    const U start=spent;
    ++frames;
    U child=id+1;
    U log=0;
    if(node.cost+spent>=16 && node.tried) log=count(t+d);
    for(U i=node.skip;i<node.skip+node.tried;++i) {
      auto x=list[i];
      U end=i ? d+1 : mark;
      U remain=list.size()-i;
      if(spent>=16 && std::has_single_bit(spent)) {
        auto& a=samples.emplace_back();
        a.trial=trial;
        a.spent=spent;
        a.depth=d;
        a.peak=peak;
        a.open=pending+remain;
        a.rest=remain;
        a.bound=end;
        a.frames=frames;
        a.log_count=bits+log;
        a.high=std::max(largest,log);
        a.sum=0;
        for(auto key:node.dom) a.sum+=tape.pool[key].size();
        a.others=a.sum-list.size();
        a.alternatives=list.size();
      }
      ++spent;
      if(child<node.next && tape.nodes[child].row==x) {
        t[d]=x;
        visit(child,pending+remain-1,end,bits+log,std::max(largest,log));
        child=tape.nodes[child].next;
      }
    }
    require(spent-start==node.cost && child==node.next,"invalid frame interval");
  }

  void run(U id) {
    trial=tape.nodes[id].parent;
    auto& z=tape.input[trial];
    if(z.probe<=16) return;
    std::copy(z.path.begin(),z.path.end(),rows.begin());
    spent=peak=frames=0;
    visit(id,0,0,0,0);
    require(spent==z.probe,"probe cost changed");
  }
};
}
int main(int argc,char** argv) {
  require(argc==2,"stop A|B");
  const std::string f=argv[1];
  const Tape t(f);
  std::vector<U> roots;
  for(U i=0;i<t.nodes.size();i=t.nodes[i].next) roots.push_back(i);
  const InverseCount count(fragments::geom(8,3,10,"even","B36/S245"));
  std::vector<std::vector<Snapshot>> blocks(omp_get_max_threads());
  #pragma omp parallel
  {
    Progress p(t,count);
    #pragma omp for schedule(static)
    for(U i=0;i<roots.size();++i) p.run(roots[i]);
    blocks[omp_get_thread_num()]=std::move(p.samples);
  }
  std::vector<Snapshot> result;
  for(auto& block:blocks) result.insert(result.end(),block.begin(),block.end());
  require(std::ranges::is_sorted(result,{},&Snapshot::trial),"order changed");
  save(scratch(f)+".stop",result);
  std::cerr<<f<<" samples "<<result.size()<<'\n';
}
