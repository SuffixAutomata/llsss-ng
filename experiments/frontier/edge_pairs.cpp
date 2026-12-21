// Approximate the set of windows reaching a blank tail using eight
// binary relations on adjacent physical phases. Start either at the
// blank window or at the universe. Only use a completed fixed point.
#include "edge_rule.hpp"
#include <bitset>
#include <iostream>

namespace {
using namespace even20;
using namespace even20::edge;

template<unsigned W> struct Pairs {
  static constexpr Id q=1U<<W,n=q*q;
  using Set=std::bitset<n>;
  using Matrix=std::vector<Set>;
  using Ring=std::array<Matrix,8>;
  using Edges=std::vector<std::vector<Id>>;
  const bool mirror;
  // A label on u=(B_s,X_s) names all A_s producing a given output.
  std::vector<std::array<Id,q/2>> label;
  Ring allowed;

  Pairs(bool side,bool top):mirror(side),label(n) {
    for(auto& r:allowed) {
      r.resize(n);
      if(top)
        for(auto& row:r) row.set();
      else r[0].set(0);
    }
    for(Id u=0;u<n;++u)
      for(Id a=0;a<q;++a) {
        auto y=image<W>(mirror,a,u/q,u%q);
        if(y!=unknown) label[u][y]|=1U<<a;
      }
  }
  static Id target(unsigned j,Id v) {
    // Output lies in X of the successor after a wrap, B otherwise.
    return (phase[j]>=5?v:v/q) & (q/2-1);
  }
  Word count() const {
    Word total=0;
    for(auto& r:allowed)
      for(auto& s:r) total+=s.count();
    return total;
  }
  bool admits(const Row* tape) const {
    auto id=[&](int j) {
      return encode<W>(tape[j],mirror)*q+encode<W>(tape[j+8],mirror);
    };
    for(unsigned j=0;j<8;++j)
      if(!allowed[j][id(phase[j])].test(id(phase[(j+1)%8]))) return false;
    return true;
  }

  // For a closed walk u->v->w->...->u, the first two links carry
  // independent A labels. Project their product onto the corresponding
  // adjacent pair of (A,B) symbols. Union over all such walks.
  void advance(bool top) {
    Ring out;
    std::array<Edges,8> arcs;
    for(unsigned j=0;j<8;++j) {
      arcs[j].resize(n);
      for(Id u=0;u<n;++u)
        for(Id v=0;v<n;++v)
          if(allowed[j][u][v] && label[u][target(j,v)])
            arcs[j][u].push_back(v);
    }
    for(unsigned j=0;j<8;++j) {
      const unsigned k=(j+1)%8;
      out[j].resize(n);
      // Which u can each w reach around the other six links?
      Matrix reach(n),prev(n);
      for(Id u=0;u<n;++u) reach[u].set(u);
      for(int l=7;l>=2;--l) {
        for(Id u=0;u<n;++u) {
          prev[u].reset();
          for(Id v:arcs[(j+l)%8][u]) prev[u]|=reach[v];
        }
        prev.swap(reach);
      }
      std::vector<std::array<Set,q/2>> back(n);
      for(Id v=0;v<n;++v)
        for(Id w:arcs[k][v])
          back[v][target(k,w)]|=reach[w];
      for(Id u=0;u<n;++u) {
        for(Id v:arcs[j][u]) {
          Id b=0;
          for(Id y=0;y<q/2;++y)
            if(back[v][y][u]) b|=label[v][y];
          if(!b) continue;
          for(Id a=label[u][target(j,v)];a;a&=a-1) {
            auto& row=out[j][std::countr_zero(a)*q+u/q];
            for(Id m=b;m;m&=m-1)
              row.set(std::countr_zero(m)*q+v/q);
          }
        }
      }
      for(Id u=0;u<n;++u) {
        auto both=allowed[j][u]&out[j][u];
        require(both==(top?out[j][u]:allowed[j][u]),"non-monotone phase projection");
      }
    }
    allowed.swap(out);
  }
};

template<unsigned W> void run(const List& ref,const std::array<std::vector<Trial>,2>& data) {
  for(bool mirror:{false,true}) {
    std::array<typename Pairs<W>::Matrix,8> bottom;
    for(bool top:{false,true}) {
      Pairs<W> p(mirror,top);
      unsigned steps=0;
      Word old;
      do {
        old=p.count();
        p.advance(top);
        require(++steps<=128,"incomplete fixed point");
      } while(p.count()!=old);
      if(!top) bottom=p.allowed;
      Word gap=0;
      for(int j=0;j<8;++j)
        for(Id u=0;u<p.n;++u) {
          auto extra=p.allowed[j][u]^bottom[j][u];
          require((extra&bottom[j][u]).none(),"inconsistent fixed points");
          gap+=extra.count();
        }
      for(unsigned h=16;h<=ref.size();++h)
        require(p.admits(ref.data()+h-16),"lost ship window");
      for(int i=0;i<2;++i) {
        Word bad=0,work=0,live=0,capped=0;
        for(auto& t:data[i]) {
          if(p.admits(t.path.data()+8)) continue;
          ++bad;
          work+=t.probe;
          live+=t.alive&&!t.capped;
          capped+=t.capped;
        }
        std::cout<<(mirror?"mirror":"outer")<<','<<W<<','<<(top?"open":"return")<<','
                 <<steps<<','<<p.count()<<','<<8ULL*p.n*p.n<<','<<gap<<','<<(i?7927:7986)<<','
                 <<data[i].size()<<','<<bad<<','<<work<<','<<live<<','<<capped<<'\n'<<std::flush;
      }
    }
  }
}
} // namespace

int main(int argc,char** argv) {
  if(argc!=5)
    throw std::invalid_argument("edge_pairs WIDTH REFERENCE.rows|- TRIALS_A TRIALS_B");
  List ref;
  if(std::string_view(argv[2])!="-") {
    std::ifstream in(argv[2]);
    std::string line;
    std::getline(in,line);
    require(line=="B36/S245 3 8 even 10","wrong reference");
    ref.resize(16);
    for(Row x;in>>x;) ref.push_back(x);
    require(ref.size()==2136,"wrong length");
    ref.resize(ref.size()+16);
  }
  const std::array data{read_trials(argv[3]),read_trials(argv[4])};
  std::cout<<"side,width,goal,steps,allowed,total,gap,block,paths,fail,saved,confirmed,capped\n";
  switch(std::stoi(argv[1])) {
    case 2: run<2>(ref,data); break;
    case 3: run<3>(ref,data); break;
    case 4: run<4>(ref,data); break;
    case 5: run<5>(ref,data); break;
    default: throw std::invalid_argument("expected 2..5 columns");
  }
}
