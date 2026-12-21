// Compact timeline for the offline viewer. Answers are signed site IDs
// shifted by one. Positive = live, negative = dead. The first cell of
// each step is the single disclosure, followed by its implications.
#include "trajectory.hpp"
using namespace fragments;

int main(int argc,char** argv){
  require(argc==3,"usage: example output_dir E20.rows");
  Known ship(argv[2]);
  require(ship.g==geom(8,3,10,"even","B36/S245") && ship.length==2120,"wrong example");
  Layout g(ship.g,ship.y.size());Record v(ship,g,6,true);
  ofstream out(string(argv[1])+"/E20.steps.csv");
  csv(out,"step","open","broken","first","last","by_row","factor","clause","answers");
  auto answers=[&](U first){
    ostringstream stream;
    for(U i=first;i<v.tape.size();++i){
      U id=v.tape[i];
      stream<<(i==first?"":" ")<<(ship.bit(id)?"":"-")<<(id+1);
    }
    return stream.str();
  };
  csv(out,-1,0,0,0,0,"",-1,"",answers(0));
  U step=0;
  while(!v.active.empty()){
    U open=v.open.size(),bad=v.active.size(),lo=*v.open.begin()/g.span,hi=*v.open.rbegin()/g.span;
    string hist(1+hi-lo,'0');
    for(U f:v.active)++hist[f/g.span-lo];
    for(auto& x:hist)if(x>'9')x+='a'-'9'-1;
    U prior=v.tape.size(),id=v.regulate();
    require(prior==v.tape.size(),"unexpected automatic retirement");
    int reason=-1;
    ostringstream clause;
    if(id==UINT32_MAX){
      auto s=v.next();id=s.id;
      for(U f:v.active){
        auto& gate=g.scope[f];
        U z=gate.table->get(v.c[f].fixed,v.c[f].index);
        if(U(popcount(z))!=s.count)continue;
        reason=f;
        bool hit=false;
        for(U m=z;m;m&=m-1){
          U other=gate.id[countr_zero(m)];
          clause<<(m==z?"":" ")<<other;hit|=other==id;
        }
        require(hit,"missing question");
        break;
      }
      require(reason>=0,"missing violated equation");
    }else require(id==v.cursor && open>200,"unexpected oldest-cell choice");
    v.set_value(id);v.propagate();
    csv(out,step++,open,bad,lo,hi,hist,reason,clause.str(),answers(prior));
  }
  require(out && v.ones==ship.pop,"bad timeline");
  cerr<<step<<" questions, "<<v.tape.size()<<" disclosures\n";
}
