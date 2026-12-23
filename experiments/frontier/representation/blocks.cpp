// Robust lower and constructive upper bounds on the size of an interface.
// Every edge is a recorded 24-row path. No new CA transitions are tested.
#include "fractional.hpp"
#include <sstream>
namespace {
using namespace blocks;
using fragments::Diagram;
using fragments::Trial;
using Row=fragments::R;
struct Output {
  string summary,hist;
};
struct Input {
  string family,population;
  vector<Trial> data;
  U n;
  Input(string f,string pop):family(f),population(pop),data(fragments::observed(f,pop)),n(data.size()) {}
  Output price(string kind,U cut,const View& left,const View& right) const {
    Matrix mat(left,right,n);
    Bounds bounds(n);
    mat.upper(bounds);
    Pricing prices2(bounds);
    prices2.run(mat,n);
    ostringstream summaries,detail;
    // Save the distributions at five representative cuts so the
    // lightweight independent checker can reconstruct the inequalities.
    const bool keep=(kind=="word" && cut==3) || (kind=="basis" && cut==7) ||
                    (kind=="time" && cut==19) || (kind=="space" && cut==5) ||
                    (kind=="overlap" && cut==3);
    for(U flip=0;flip<2;++flip) {
      string sign=flip?"y":"x";
      const Side &a=flip?mat.y:mat.x,&b=flip?mat.x:mat.y;
      auto test=[&](const Private& q,string method) {
        auto hist=q.proof();
        bounds.lower(sign+method,hist);
        if(keep) for(auto [w,m]:hist) fragments::csv(detail,family,population,kind,cut,sign+method,w,m);
      };
      Private q(a,b);
      test(q,"raw");
      q.improve(false);
      q.improve(true);
      test(q,"peel");
      Private p(a,b);
      p.reserve();
      test(p,"reserve");
    }
    for(U j=0;j<prices.size();++j) {
      auto& [d,f,l,h]=bounds.tests[j];
      if(!l.lower) l={"nonempty",1,n,1,0,0,0};
      auto& y=prices2.table[j];
      auto& r=y.numerical;
      auto& b=y.boolean;
      U real=max({1u,r.lower,f?0u:l.lower});
      U lower=max({real,l.lower,b.lower});
      require(lower<=h.upper && lower && h.upper<=min(mat.x.size(),mat.y.size()),"bounds crossed");
      fragments::csv(summaries,family,population,kind,cut,n,left.n,right.n,mat.x.size(),mat.y.size(),
                     mat.x.link.size(),prices[j].first,prices[j].second,d,f,lower,h.upper,real,l.lower,l.name,l.n,l.area,
                     l.ignored,l.cap,l.gain,h.name,h.n,h.missed,h.extra,r.lower,r.side,r.cut,r.t,r.gain,b.lower,b.side,b.t,b.gain);
    }
    return {summaries.str(),detail.str()};
  }
  View project(U begin,U end,U mask) const {
    // The hash has no role in correctness. Compare all indicated bits.
    View v;
    v.id.resize(n);
    vector<U> slots(bit_ceil(2*n),none);
    for(U i=0;i<n;++i) {
      auto& x=data[i].path;
      W h=0;
      for(U j=begin;j<end;++j) h=(h+1+(x[j]&mask))*0x9e3779b97f4a7c15ULL;
      U k=fragments::mix(h)&(slots.size()-1);
      while(slots[k]!=none) {
        auto& y=data[slots[k]].path;
        U diff=0;
        for(U j=begin;j<end;++j) diff|=x[j]^y[j];
        if(!(diff&mask)) break;
        k=(k+1)&(slots.size()-1);
      }
      if(slots[k]==none) {slots[k]=i;v.id[i]=v.n++;}
      else v.id[i]=v.id[slots[k]];
    }
    return v;
  }
  vector<Output> planes(string what) const {
    U count=what=="time"?23:what=="space"?9:7;
    vector<Output> ans(count);
    #pragma omp parallel for schedule(dynamic,1)
    for(U j=1;j<=count;++j) {
      View a,b;
      if(what=="time") {
        a=project(0,j,1023);
        b=project(j,24,1023);
      } else {
        a=project(0,24,(1u<<(j+2*(what=="overlap")))-1);
        b=project(0,24,1024-(1u<<j));
      }
      ans[j-1]=price(what,j,a,b);
    }
    return ans;
  }
  vector<Output> symbols(string what) const {
    U dim=what=="word"?5:7;
    Diagram diagrams(dim,n);
    #pragma omp parallel for schedule(dynamic,1)
    for(U j=0;j<dim;++j)
      diagrams.column(j,[&](U i)->U {
        const U basis[]={3,11,19,20,21,22,23};
        return dim==5 ? fragments::key(data[i])[j] : data[i].path[basis[j]];
      });
    for(U k=2;k<dim;++k) {
      #pragma omp parallel for schedule(dynamic,1)
      for(U m=1;m<diagrams.F;++m)
        if(U(popcount(m))==k) diagrams.project(m);
    }
    vector<Output> ans(diagrams.F);
    #pragma omp parallel for schedule(dynamic,1)
    for(U m=1;m<diagrams.F;++m)
      if(U(popcount(m))<=dim/2)
        ans[m]=price(what,m,diagrams.v[m],diagrams.v[diagrams.F^m]);
    return ans;
  }
};
}
int main(int argc,char** argv) {
  require(argc==4,"blocks A|B all|lag|kept output_stem");
  string f=argv[1],pop=argv[2],dst=argv[3];
  require((f=="A" || f=="B") && (pop=="kept" || pop=="all" || pop=="lag"),"unknown corpus");
  double begin=omp_get_wtime();
  Input in(f,pop);
  ofstream summary(dst+".blocks.csv"),hist(dst+".weights.csv");
  summary<<"family,population,kind,cut,n,rows,cols,row_types,col_types,links,drop,add,miss,extra,"
           "lower,upper,real,private,method,blocks,area,ignored,cap,gain,cover,terms,omitted,spurious,"
           "diagonal,dir,trim,threshold,mass,fractional,side,price,value\n";
  hist<<"family,population,kind,cut,method,area,multiplicity\n";
  for(string mode:{"word","basis","time","space","overlap"}) {
    auto out=(mode=="word" || mode=="basis")?in.symbols(mode):in.planes(mode);
    for(auto& z:out) {summary<<z.summary;hist<<z.hist;}
    summary.flush();hist.flush();
    require(summary && hist,"block tables write error");
    cerr<<f<<' '<<pop<<' '<<mode<<" in "<<omp_get_wtime()-begin<<" s\n";
  }
}
