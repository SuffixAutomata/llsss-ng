// Exhaust all 3 by 4 Boolean relations, all admissible output relations,
// and all nontrivial error budgets. The oracle knows no private blocks.
#include "fractional.hpp"
namespace {
using namespace blocks;
template<U nr,U nc> void check() {
  constexpr U N=U(1)<<(nr*nc);
  vector<U> rect;
  for(U x=1;x<(1u<<nr);++x) for(U y=1;y<(1u<<nc);++y) {
    U z=0;
    for(U i=0;i<nr;++i) if(x>>i&1) z|=y<<(i*nc);
    rect.push_back(z);
  }
  // Minimum number of rectangles for each possible *answer*.
  vector<U> optimum(N,nr+nc);
  optimum[0]=0;
  for(U m=0;m<N;++m) for(U v:rect)
    optimum[m|v]=min(optimum[m|v],1+optimum[m]);
  U items=0,both=0,above=0,below=0;
  for(U mask=1;mask<N;++mask) {
    View a,b;
    U left[nr]{},right[nc]{};
    for(U i=0;i<nr;++i) for(U j=0;j<nc;++j) if(mask>>(nc*i+j)&1) {
      if(!left[i]) left[i]=++a.n;
      if(!right[j]) right[j]=++b.n;
      a.id.push_back(left[i]-1);
      b.id.push_back(right[j]-1);
    }
    U n=popcount(mask),extra=nr*nc-n;
    Matrix g(a,b,n);
    vector<Histogram> proof;
    for(U rev=0;rev<=1;++rev) {
      Private p(rev?g.y:g.x,rev?g.x:g.y),q=p;
      proof.push_back(p.proof());
      p.improve(false);p.improve(true);
      proof.push_back(p.proof());
      q.reserve();
      proof.push_back(q.proof());
    }
    U best[nr*nc+1][nr*nc+1]{};
    for(auto& row:best) fill(begin(row),end(row),nr+nc);
    for(U pred=0;pred<N;++pred) {
      auto& v=best[popcount(mask&~pred)][popcount(pred&~mask)];
      v=min(v,optimum[pred]);
    }
    vector<pair<U,U>> budgets;
    for(U d=0;d<n;++d) for(U f=0;f<=extra;++f) {
      auto& v=best[d][f];
      if(d) v=min(v,best[d-1][f]);
      if(f) v=min(v,best[d][f-1]);
      budgets.emplace_back(d,f);
    }
    for(U j=0;j<budgets.size();j+=prices.size()) {
      Bounds z(n);
      U m=min<U>(prices.size(),budgets.size()-j);
      for(U i=0;i<prices.size();++i) {
        auto [d,f]=budgets[j+i%m];
        z.tests[i].miss=d;
        z.tests[i].extra=f;
      }
      for(auto& hist:proof) z.lower("",hist);
      g.upper(z);
      Pricing pressure(z);
      pressure.run(g,n);
      for(U i=0;i<m;++i) {
        auto& t=z.tests[i];
        U v=best[t.miss][t.extra];
        auto& dual=pressure.table[i];
        U l=max({1u,t.lo.lower,dual.numerical.lower,dual.boolean.lower}),h=t.hi.upper;
        require(l<=v && v<=h,"error allowance bound disagrees with exhaustive optimum");
        require(t.hi.missed<=t.miss && t.hi.extra<=t.extra,"allowance exceeded");
        ++items;
        both+=l==h;
        above+=h==v;
        below+=l==v;
      }
    }
  }
  fragments::csv(cout,nr,nc,N-1,N,W(N-1)*N,items,below,above,both);
}
}
int main() {
  cout<<"rows,cols,relations,answers,pairs,budgets,lower_tight,upper_tight,both_tight\n";
  check<2,2>();check<2,3>();check<3,3>();check<3,4>();
}
