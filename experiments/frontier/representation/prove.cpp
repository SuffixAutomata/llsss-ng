#include "deduction.hpp"
#include "proofs.hpp"
#include <omp.h>

namespace {
using namespace repr;
struct Derive {
  Tape tape;
  Table rule=make_table();
  std::vector<U> offset;
  std::vector<Proof> p;
  std::vector<Branch> b;
  explicit Derive(std::string f) : tape(f),offset(offsets(tape)),p(tape.nodes.size()),b(offset.back()) {}

  void one(Deductions& solver,U i) {
    const auto& v=tape.nodes[i];
    auto w=tape.window(i);
    solver.begin(w.data()+16,v.dom);
    U next=i+1, mask=D(0), cut=0, work=0;
    for(U j=0;j<v.tried;++j) {
      Row x=solver.old[0][v.skip+j];
      U why=solver.step(x);
      auto& record=b[offset[i]+j];
      U cost=1;
      if(why) {
        require(next>=v.next || tape.nodes[next].row!=x,"missing valid branch");
        record.stage=solver.stage;
      } else if(next<v.next && tape.nodes[next].row==x) {
        const auto& child=tape.nodes[next];
        solver.check(child);
        if(child.failed()) {
          require(p[next].mask,"missing child proof");
          why=solver.lift(p[next].mask);
          require(why,"missing explanation");
        }
        cost+=p[next].work;
        next=child.next;
      } else require(v.depth==39 && v.status==Live && j+1==v.tried,"extra valid branch");
      record.mask=why;
      if(!cut) {
        work+=cost;
        if(why && !(why&X)) cut=why;
      }
      if(v.failed()) {
        require(why,"incomplete failure proof");
        mask|=why;
      }
    }
    require(next==v.next && work<=v.cost,"traversal disagreement");
    if(v.failed()) {
      require(v.skip==0 && v.tried==solver.old[0].size(),"incomplete parent");
      p[i].mask=cut ? cut : (mask&65535);
    } else work=v.cost; // A finite witness or a cap need not admit an infinite continuation.
    p[i].work=work;
  }
  void run(bool simplify) {
    std::vector<U> starts;
    for(U i=0;i<tape.nodes.size();i=tape.nodes[i].next) starts.push_back(i);
    #pragma omp parallel
    {
      Deductions solver(rule,tape.pool);
      solver.simplify=simplify;
      #pragma omp for schedule(dynamic,512)
      for(U j=0;j<starts.size();++j)
        for(U i=tape.nodes[starts[j]].next;i-->starts[j];) one(solver,i);
    }
  }
  void report(std::string f,std::string out) const {
    struct Stat {
      Word n=0,cost=0,used=0,len=0,rows=0,lists=0,jumps=0;
    };
    std::array<std::array<Stat,17>,15> hist{};
    std::array<Word,7> stages{};
    std::array<Word,65536> shapes{};
    Word cost=0,used=0,root_cost=0,root_used=0,bypass=0;
    Word cross[3]{},saved=0;
    for(U i=0;i<tape.nodes.size();++i) {
      auto& v=tape.nodes[i];
      U mask=p[i].mask;
      if(!v.depth) {
        cost+=v.cost;used+=p[i].work;
        if(v.failed()) {root_cost+=v.cost;root_used+=p[i].work;}
      }
      for(U j=offset[i];j<offset[i+1];++j)
        if(b[j].mask && !(b[j].mask&X)) {++cross[v.status];break;}
      if(!v.failed()) continue;
      if(!v.depth || !tape.nodes[v.parent].failed()) saved+=v.cost-p[i].work;
      ++shapes[mask];
      auto len=std::popcount(mask);
      auto& h=hist[std::bit_width(v.cost)][len];
      ++h.n;
      h.cost+=v.cost;
      h.used+=p[i].work;
      h.len+=len;
      h.rows+=std::popcount(mask&past);
      h.lists+=std::popcount(mask&domains);
      h.jumps+=!(mask&D(0));
    }
    for(auto& v:b) {
      ++stages[v.mask?v.stage:6];
      bypass+=v.mask && !(v.mask&X);
    }
    std::ofstream main(out+".proof.csv");
    main<<"family,choices,after_jumps,dead_root_work,dead_after_jumps,shapes,independent,child,successor,incoming,propagation,join,repropagation,unproved,dead_jump,live_jump,cap_jump,saved\n";
    main<<f<<','<<cost<<','<<used<<','<<root_cost<<','<<root_used<<','
        <<std::ranges::count_if(shapes,[](Word w){return w!=0;})<<','<<bypass;
    for(auto n:stages) main<<','<<n;
    main<<','<<cross[0]<<','<<cross[1]<<','<<cross[2]<<','<<saved<<'\n';
    std::ofstream file(out+".sizes.csv");
    file<<"min_cost,facts,n,cost,used,rows,lists,independent\n";
    for(U j=0;j<15;++j) for(U k=0;k<=16;++k) {
      auto& h=hist[j][k];
      if(!h.n) continue;
      file<<(j ? 1U<<(j-1) : 0)<<','<<k<<','<<h.n<<','<<h.cost<<','<<h.used<<','<<h.rows
          <<','<<h.lists<<','<<h.jumps<<'\n';
    }
    std::ofstream types(out+".masks.csv");
    types<<"mask,n\n";
    for(U i=0;i<65536;++i) if(shapes[i]) types<<i<<','<<shapes[i]<<'\n';
  }
};
}
int main(int argc,char** argv) {
  require(argc==3 || argc==4,"prove A|B output_stem [basic]");
  auto start=Clock::now();
  std::string f=argv[1];
  Derive m(f);
  m.run(argc==3);
  std::cerr<<f<<" replayed in "<<seconds(start)<<" s\n";
  m.report(f,argv[2]);
  if(argc==3) {
    save(scratch(f)+".claims",m.p);
    save(scratch(f)+".branches",m.b);
  }
}
