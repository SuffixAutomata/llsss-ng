// Fixed finite graph of probe frames. Measure backward reachability
// under a one-sided approximation, in one sweep and at convergence.
// No insertion of unobserved edges or assumption about absent states.
#include "tape.hpp"
#include <omp.h>
#include <cmath>
#include <sstream>

namespace {
using namespace repr;
struct State {
  U parent;
  Row cost;
  Byte depth, seed;
};
struct Graph {
  std::vector<State> a;
  std::vector<std::array<U,5>> domains;
  std::vector<Byte> exact;
  std::array<U,40> sizes{};
  std::vector<U> keys;
  std::string f;
  explicit Graph(std::string family,const std::string& method) : f(family) {
    bool structured=method=="structured";
    Tape t(f);
    if(structured) {
      domains.resize(t.nodes.size());
      // Replace variable-length offsets by dense list numbers.
      keys.resize(t.pool.data.size(),none);
      U next=0;
      for(U j=0;j<t.pool.data.size();j+=t.pool[j].size()+1) keys[j]=next++;
      require(next*Word(5)<t.nodes.size(),"unary bitmap overflow");
      std::cerr<<f<<" list ids "<<next<<'\n';
    }
    a.resize(t.nodes.size());
    exact.assign(a.size(),0);
    for(U i=0;i<t.nodes.size();++i) {
      const auto& v=t.nodes[i];
      a[i]={v.depth ? v.parent : none, v.cost, v.depth, Byte(!v.failed())};
      if(v.status && v.depth) a[v.parent].seed=0;
      ++sizes[v.depth];
      if(structured)
        for(U j=0;j<5;++j) domains[i][j]=keys[v.dom[j]];
    }
    for(U i=a.size();i--;) {
      const auto& v=a[i];
      exact[i]|=v.seed;
      require(bool(exact[i])==!t.nodes[i].failed(),"lost an exit");
      if(exact[i] && v.depth) exact[v.parent]=1;
    }
    if(method!="random") return;
    // Subtree sizes determine the independent-error comparison.
    std::vector<std::array<Word,4>> hist(8194);
    for(U i=0;i<t.nodes.size();++i) {
      if(exact[i]) continue;
      auto& r=hist.at(t.nodes[i].next-i);
      ++r[0];r[1]+=a[i].cost;
      if(!a[i].depth) {++r[2];r[3]+=a[i].cost;}
    }
    std::ofstream out(scratch(f)+".descendants.csv");
    out<<"size,dead,work,roots,root_work\n";
    for(U j=1;j<hist.size();++j) if(hist[j][0]) {
      out<<j;
      for(auto x:hist[j]) out<<','<<x;
      out<<'\n';
    }
  }
};
struct Spec {
  std::string method;
  unsigned lanes;
  double rate;
  unsigned seed;
};
struct Filter {
  std::vector<Word> data;
  std::array<Word,40> begin{};
  std::array<U,40> length{};
  explicit Filter(const Graph& g,const Spec& p) {
    Word n=0;
    U maxd=p.method=="levels" || p.method=="equal" ? 40 : 1;
    for(U d=0;d<maxd;++d) {
      double size=maxd==1 ? g.a.size() : g.sizes[d];
      if(p.method=="equal") size=g.a.size()/40.;
      auto width=std::max(1.,std::round(p.rate*size/p.lanes));
      require(width<none,"filter lane too long");
      length[d]=width;
      begin[d]=n;
      n+=Word(p.lanes)*length[d];
    }
    if(maxd==1) length.fill(length[0]);
    data.assign((n+63)/64,0);
  }

  template<bool write> bool random(U i,Byte depth,U k,U seed) {
    const Word width=length[depth];
    Word offset=begin[depth];
    Word x=(Word(seed)<<32)|i;
    for(U j=0;j<k;++j,offset+=width) {
      x+=0x9e3779b97f4a7c15ULL;
      Word address=offset+((Word(U(mix(x)))*width)>>32);
      Word m=Word(1)<<(address&63);
      if constexpr(write) data[address>>6]|=m;
      else if(!(data[address>>6]&m)) return false;
    }
    return true;
  }

  template<bool write> bool structured(const std::array<U,5>& d,U k,U kind) {
    const Word width=length[0];
    Word offset=0;
    for(U j=0;j<k;++j,offset+=width) {
      // One full conjunction of observations. Within one lane,
      // collisions can only enlarge the possible set.
      Word z=d[j];
      if(kind==1) z=(z<<32)|d[(j+3)%5];
      if(kind==2) z=(z<<32)|d[(j+1)%5];
      if(kind==5) z=(z<<32)|d[4];
      const Word address=offset+(kind==7 ? z : ((Word(U(mix(z+0x9e3779b97f4a7c15ULL)))*width)>>32));
      auto bit=Word(1)<<(address&63);
      if constexpr(write) data[address>>6]|=bit;
      else if(!(data[address>>6]&bit)) return false;
    }
    return true;
  }
  Word ones() const {
    Word result=0;
    for(auto x:data) result+=std::popcount(x);
    return result;
  }
};

struct Simulation {
  const Graph& g;
  Spec p;
  Filter filter;
  std::vector<Byte> flag;
  std::ostringstream out;
  U kind;
  Simulation(const Graph& g,Spec spec) : g(g),p(spec),filter(g,p),flag(g.a.size()),kind(p.seed) {}
  enum { inserted=1,seen=2 };
  template<bool write> bool query(U i) {
    if(g.domains.empty()) return filter.random<write>(i,g.a[i].depth,p.lanes,p.seed);
    return filter.structured<write>(g.domains[i],p.lanes,kind);
  }

  void emit(std::string policy,U passes) {
    Word roots=0,added=0,extra=0,work=0,forced=0,kept=0;
    for(U i=0;i<g.a.size();++i) {
      require(!g.exact[i] || (flag[i]&seen),"false rejection");
      forced+=!!(flag[i]&inserted);
      if(flag[i]&seen) {
        ++kept;
        if(!g.a[i].depth) ++roots;
        if(!g.exact[i]) {
          ++added;
          if(!g.a[i].depth) {++extra;work+=g.a[i].cost;}
        }
      }
    }
    out<<g.f<<','<<p.method<<','<<p.rate<<','<<p.lanes<<','<<p.seed<<','<<policy<<','
       <<passes<<','<<filter.data.size()*64<<','<<filter.ones()<<','<<forced<<','<<kept
       <<','<<added<<','<<roots<<','<<extra<<','<<work<<'\n';
  }

  std::string run() {
    // Static filters see correct labels and do no recursive propagation.
    for(U i=0;i<g.a.size();++i) if(g.exact[i]) query<true>(i);
    for(U i=0;i<g.a.size();++i) {
      if(g.exact[i]) flag[i]=inserted|seen;
      else if(query<false>(i)) flag[i]=seen;
    }
    emit("static",0);
    std::fill(filter.data.begin(),filter.data.end(),0);
    std::fill(flag.begin(),flag.end(),0);
    // Only the recorded exits and incomplete frames seed the sweep.
    // In reverse preorder a child always precedes its parent.
    for(U pass=1;;++pass) {
      U more=0;
      for(U i=g.a.size();i--;) {
        if(flag[i]&seen) continue;
        const auto& v=g.a[i];
        if(v.seed || (flag[i]&inserted)) {
          flag[i]|=inserted;
          query<true>(i);
        } else if(!query<false>(i)) continue;
        ++more;
        flag[i]|=seen;
        if(v.depth) flag[v.parent]|=inserted;
      }
      if(pass==1) emit("stream",pass);
      if(!more) {emit("closure",pass-1); break;}
      require(pass<1000,"failed convergence");
    }
    return out.str();
  }
};
}

int main(int argc,char** argv) {
  require(argc==3,"escape A|B random|structured|repeat|equal");
  std::string method=argv[2];
  Graph graph(argv[1],method);
  std::vector<Spec> runs;
  if(method=="random") {
    for(double rate: {.125,.1875,.25,.3125,.375,.5,.75,1.,2.,4.})
      for(U k:{1,2,4,6,8}) runs.push_back({"random",k,rate,23});
    for(double rate:{.125,.1875,.25,.3125,.375,.5,1.})
      for(U k:{2,4,6}) runs.push_back({"levels",k,rate,23});
  } else if(method=="equal") {
    for(double rate:{.125,.1875,.25,.3125,.375,.5,.75,1.})
      for(U k:{2,4,6,8}) runs.push_back({"equal",k,rate,23});
  } else if(method=="repeat") {
    for(double rate:{.1875,.25,.3125,.375})
      for(U k:{4,6})
        for(U seed:{41,57,114}) runs.push_back({"random",k,rate,seed});
  } else if(method=="structured") {
    runs.push_back({"exact_D0",1,1.,7});
    runs.push_back({"exact_unary",5,1.,7});
    for(double rate:{.5,1.,4.,16.}) {
      runs.push_back({"D0",1,rate,0});
      runs.push_back({"unary",5,rate,0});
      runs.push_back({"phase_pairs",5,rate,1});
      runs.push_back({"adjacent",5,rate,2});
      runs.push_back({"D4_pairs",4,rate,5});
    }
  } else throw std::invalid_argument("unknown mode");
  std::vector<std::string> result(runs.size());
  #pragma omp parallel for schedule(dynamic,1)
  for(U i=0;i<runs.size();++i)
    result[i]=Simulation(graph,runs[i]).run();
  std::cout<<"family,method,bits_per_frame,lanes,seed,policy,passes,bits,set_bits,inserted,kept,"
              "extra,roots,extra_roots,extra_work\n";
  for(auto& r:result) std::cout<<r;
}
