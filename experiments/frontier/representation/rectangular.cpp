// Replace the residual relation at selected contexts by a Cartesian
// product of its per-variable projections. Keep the holes explicitly
// for an exact encoding, or bill each extra tuple and refine later.
#include "choice.hpp"
#include "population.hpp"
#include <iomanip>

namespace {
using namespace language;
struct Rule {
  W box=0,mass=0;
  double price=0;
  U size=0;
  unsigned char v=0;
  bool seen=false;
};
constexpr U product=5;
struct Model {
  const Graph& g;
  const Population& p;
  std::array<std::vector<Rule>,32> rules;
  explicit Model(const Graph& graph,const Population& data):g(graph),p(data) {
    for(U m=0;m<32;++m) {
      auto& layer=g.layers[m];
      auto& a=rules[m];
      a.resize(layer.states.size());
      for(U i=0;i<a.size();++i) {
        auto& z=a[i];
        const auto& s=layer.states[i];
        W n=1;
        U cost=1;
        for(U j=0;j<5;++j) if(!(m&bit(j))) {
          U d=s.degree(j);
          cost+=d+1;
          n=n>empty/d ? empty : n*d;
        }
        require(n>=s.size,"projection undercount");
        z.box=n;
        z.size=cost;
      }
    }
    rules[full][0].mass=1;
  }
  // Modes 0..3: ordinary DD, exact products only, products with
  // exact holes, and outer products with per-extra penalty.
  void choose(U mode,double penalty) {
    for(U m=full;m--;) {
      auto& layer=g.layers[m];
      auto& a=rules[m];
      #pragma omp parallel for schedule(static)
      for(U i=0;i<a.size();++i) {
        auto& z=a[i];
        z.seen=false;
        const auto& s=layer.states[i];
        z.price=std::numeric_limits<double>::infinity();
        for(U j=0;j<5;++j) if(!(m&bit(j))) {
          const auto& next=rules[m|bit(j)];
          U width=(m|bit(j))==full?1:2;
          double cost=double(1+width*s.degree(j))/s.contexts;
          W mass=0;
          for(auto e:layer.links(s,j)) {
            cost+=next[e.child].price;
            mass+=next[e.child].mass;
          }
          if(cost<z.price) {
            z.price=cost;z.v=j;z.mass=mass;
          }
        }
        W excess=z.box-s.size;
        if(!mode || z.box==empty || (mode==1 && excess)) continue;
        double bill=double(z.size)/s.contexts;
        if(mode==2) bill+=double((5-std::popcount(m))*excess)/s.contexts;
        if(mode==3) bill+=penalty*excess;
        if(bill<z.price) {
          z.price=bill;z.v=product;z.mass=mode==3 ? z.box : s.size;
        }
      }
    }
  }
  struct Bill {
    W cost=0,states=0,boxes=0,exception_sets=0,holes=0;
  };
  void visit(U m,U i,U mode,Bill& b) {
    if(m==full || rules[m][i].seen) return;
    auto& z=rules[m][i];
    z.seen=true;
    auto& layer=g.layers[m];
    auto& s=layer.states[i];
    ++b.states;
    if(z.v==product) {
      ++b.boxes;
      b.cost+=z.size;
      if(z.box>s.size) {
        ++b.exception_sets;
        b.holes+=z.box-s.size;
        if(mode==2) b.cost+=(z.box-s.size)*(5-std::popcount(m));
      }
      return;
    }
    auto next=m|bit(z.v);
    b.cost+=1+s.degree(z.v)*(next==full?1:2);
    for(auto e:layer.links(s,z.v)) visit(next,e.child,mode,b);
  }
  bool accepts(const Key& w) const {
    U m=0,i=0;
    while(m<full) {
      auto& layer=g.layers[m];
      auto& s=layer.states[i];
      auto v=rules[m][i].v;
      if(v==product) {
        for(U j=0;j<5;++j) if(!(m&bit(j)))
          if(!std::ranges::binary_search(layer.links(s,j),w[j],{},&Edge::value)) return false;
        return true;
      }
      auto row=layer.links(s,v);
      auto it=std::ranges::lower_bound(row,w[v],{},&Edge::value);
      if(it==row.end() || it->value!=w[v]) return false;
      i=it->child;
      m|=bit(v);
    }
    return true;
  }
  void report(U mode,double penalty,bool physical,std::ostream& out) {
    choose(mode,penalty);
    Bill b;
    visit(0,0,mode,b);
    auto& root=rules[0][0];
    auto extra=root.mass-g.data.size();
    require(root.price<=b.cost+penalty*extra+1e-4,"bad objective bound");
    U errors=0,actual=0;
    W work=0;
    #pragma omp parallel for reduction(+:errors,actual,work) schedule(static)
    for(U i=0;i<(physical?p.words.size():p.n);++i) {
      bool y=physical?p.lag[i]:p.kept[i];
      auto hit=accepts(p.words[i]);
      if(y) errors+=!hit;
      if(hit && !y) {++actual;work+=p.work[i];}
    }
    // In mode 2 the raw product is measured before the holes are
    // removed. The exact answer follows by subtracting that explicit
    // difference. No missing tuple is treated as a witness.
    require(!errors && (mode==2 || actual<=extra),"outer support disagreement");
    out<<mode<<','<<penalty<<','<<g.data.size()<<','<<b.cost<<','<<b.states<<','<<b.boxes
       <<','<<b.exception_sets<<','<<b.holes<<','<<extra<<','<<actual<<','<<work<<','
       <<std::setprecision(12)<<root.price<<'\n';
  }
};
}
int main(int argc,char** argv) {
  require(argc==4,"rectangular A|B lag|kept file_stem");
  std::string f=argv[1],pop=argv[2];
  require(pop=="lag" || pop=="kept","bad language");
  Population p(f);
  auto data=read(f,pop);
  Graph g(data);
  g.release();
  Model model(g,p);
  std::ofstream out(std::string(argv[3])+".rectangular.csv");
  out<<"mode,penalty,count,words32,states,boxes,inexact,distinct_holes,extra_all,"
        "extra_test_before_correction,extra_work_before_correction,relaxed_objective_bound\n";
  for(U j=0;j<3;++j) model.report(j,0,pop=="lag",out);
  for(double price:{32.,8.,2.,.5,.125,.03125,.0078125,.001,.0001,.00001})
    model.report(3,price,pop=="lag",out);
}
