// Choose a different variable per conditional relation. Compare to the
// optimal order shared by all nodes at a level and a sharing-aware bound.
#include "choice.hpp"

namespace {
using namespace language;
struct Fixed {
  Order order{};
  W nodes=0,arcs=~W(0);
  std::array<Order,31> per{};
  explicit Fixed(const Graph& g) {
    for(U m=0;m<full;++m)
      for(auto& x:g.layers[m].states) for(U v=0;v<5;++v) per[m][v]+=x.degree(v);
    Order choice{0,1,2,3,4};
    do {
      U m=0;
      W a=0,n=0;
      for(auto v:choice) {
        a+=per[m][v];
        n+=g.layers[m].states.size();
        m|=bit(v);
      }
      if(a<arcs) {arcs=a;nodes=n;order=choice;}
    } while(std::next_permutation(choice.begin(),choice.end()));
  }
};
}
int main(int argc,char** argv) {
  require(argc==4,"free A|B lag|all|kept file_stem");
  std::string f=argv[1],pop=argv[2],prefix=argv[3];
  auto data=read(f,pop);
  Graph g(data);
  Fixed fixed(g);
  std::ofstream catalogue(prefix+".contexts.csv");
  catalogue<<"chosen,prefixes,residuals,arcs0,arcs1,arcs2,arcs3,arcs4\n";
  for(U m=0;m<full;++m) {
    catalogue<<m<<','<<g.labels.v[m].n<<','<<g.layers[m].states.size();
    for(auto x:fixed.per[m]) catalogue<<','<<x;
    catalogue<<'\n';
  }
  g.release();
  Policy p(g);
  std::ofstream out(prefix+".free.csv");
  out<<"family,members,size,policy,pass,order,nodes,arcs,bound,substitutions,raw32,grouped32,"
        "set_entries,uses,unique_sets,terminal_arcs\n";
  out<<std::setprecision(15);
  W best=~W(0);
  double lower=p.dynamic(1.);
  for(std::string mode:{"fixed","tree","weight","middle"}) {
    if(mode=="fixed") {
      p.fixed(fixed.order);
      require(p.arcs==fixed.arcs && p.nodes==fixed.nodes,"fixed counts differ");
    } else p.dynamic(mode=="tree"?0:mode=="middle"?.5:1);
    U changes=0;
    for(U pass=0;;++pass) {
      if(pass && !(changes=p.improve(pass%2))) break;
      require(p.arcs+1e-5>=lower,"invalid lower bound");
      out<<f<<','<<pop<<','<<data.size()<<','<<mode<<','<<pass<<',';
      for(auto x:fixed.order) out<<x;
      out<<','<<p.nodes+1<<','<<p.arcs<<','<<lower<<','<<changes;
      auto c=p.storage();
      out<<','<<c.raw<<','<<c.grouped<<','<<c.total<<','<<c.reusable<<','<<c.sets<<','<<c.terminal<<'\n';
      require(pass<50,"improvement failed to settle");
    }
    if(p.arcs<best) {
      best=p.arcs;
      U missing=0;
      #pragma omp parallel for schedule(static) reduction(+:missing)
      for(U i=0;i<data.size();++i) missing+=!p.contains(data[i]);
      require(!missing,"changed membership");
    }
    std::cerr<<f<<' '<<pop<<' '<<mode<<' '<<p.arcs<<" bound "<<lower<<'\n';
    out.flush();
  }
}
