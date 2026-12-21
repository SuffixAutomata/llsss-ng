#include "flips.hpp"
using namespace fragments;
namespace {
void report(const Ports& g,const vector<W>& edges,bool port,string mode,
            ostream& out,ostream& cover,ostream& by_degree) {
  Dsu d(edges.size());
  W active=0,count=0,wedges=0,closed=0,disjoint=0,both=0,choices=0,affected=0,
    success=0,opposite=0,costly=0,costly_active=0;
  array<W,bits+1> hist{},work{},fwd{},back{};
  array<W,bits> mask{};
  for(U j=0;j<bits;++j)mask[j]=far(j);
  for(U i=0;i<edges.size();++i) {
    W z=edges[i];
    U deg=popcount(z);++hist[deg];
    active+=deg>0;count+=deg;
    if(!port){
      auto& t=g.a[i];work[deg]+=t.probe;choices+=t.probe;
      if(deg)affected+=t.probe;
      if(t.probe>=1024){costly+=t.probe;if(deg)costly_active+=t.probe;}
    }
    while(z){
      U b=countr_zero(z);z&=z-1;
      U j=g.across(i,b,port);
      require(j!=empty_id && (edges[j]>>b&1),"asymmetric mutation edge");
      W joint=edges[j]&z;
      wedges+=popcount(z);closed+=popcount(joint);
      disjoint+=popcount(z&mask[b]);both+=popcount(joint&mask[b]);
      if(i<j){
        d.join(i,j);
        if(!port){
          success+=g.a[i].alive&&g.a[j].alive;
          opposite+=g.a[i].alive!=g.a[j].alive;
        }
      }
      if(!port){
        fwd[deg]+=g.a[i].alive;
        back[deg]+=g.a[i].alive && g.a[j].alive;
      }
    }
  }
  W components=0,large=0,biggest=0;
  for(int u:d.parent)if(u<0){++components;biggest=max(biggest,W(-u));large+=u<=-32?-u:0;}
  require(!(count%2) && !(closed%4),"incomplete edge count");
  string type=port?"ports":"literal";
  csv(out,mode,type,edges.size(),active,count/2,components,biggest,large,wedges,closed,disjoint,
      both,choices,affected,costly,costly_active,success,opposite);
  for(U i=0;i<=bits;++i)if(hist[i])csv(by_degree,mode,type,i,hist[i],work[i],fwd[i],back[i]);

  // Exact disjoint cube partition by successive equal-face merges.
  // Never infer a missing corner from pairwise evidence.
  for(U method=0;method<2;++method){
    array<U,bits> order{};iota(order.begin(),order.end(),0);if(method)reverse(order.begin(),order.end());
    vector<W> cube(edges.size());
    const W removed=~W(0);
    for(U b:order){
      W bit=W(1)<<b;
      for(U i=0;i<edges.size();++i){
        if(cube[i]==removed || !(edges[i]&bit))continue;
        U j=g.across(i,b,port);
        if(cube[i]==cube[j] && i!=j){
          // Retain the corner with all merged bits zero.
          if(g.p[port?i:g.owner[i]].v&bit)continue;
          cube[i]|=bit;cube[j]=removed;
        }
      }
    }
    array<W,51> bins{};
    W n=0;
    for(W v:cube)if(v!=removed){++bins[popcount(v)];n+=W(1)<<popcount(v);}
    require(n==edges.size(),"incorrect cube cover size");
    for(U i=0;i<=bits;++i)if(bins[i])csv(cover,mode,type,method,i,bins[i],bins[i]<<i);
  }
}

int main_impl(string root,string base){
  ofstream flips(base+".flips.csv"),impact(base+".impact.csv"),cube(base+".cubes.csv"),
           degree(base+".degree.csv");
  csv(flips,"group","type","vertices","active","edges","components","largest","in_32",
      "wedges","squares_times4","separate","separate_closed","work","active_work",
      "large_work","large_active","two_kept","one_kept");
  csv(impact,"group","tail_bit","pairs","literal","cyclic","sum_bits","sum_width","sum_span",
      "p50","p95","max");
  csv(cube,"group","type","reverse","dimension","cubes","members");
  csv(degree,"group","type","degree","vertices","work","from_kept","to_kept");
  for(string name:{"lag","all","kept"}){
    auto v=observed(root,name);
    Ports index(v);
    Links e(index);
    report(index,e.literal,false,name,flips,cube,degree);
    report(index,e.port,true,name,flips,cube,degree);
    Edit total;
    auto emit=[&](int b,const Edit& t){
      csv(impact,name,b,t.unique,t.literal,t.loops,t.cells,t.width,t.span,
          t.quant(.5),t.quant(.95),t.quant(1));
    };
    for(U i=0;i<bits;++i){emit(i,e.edits[i]);total.add(e.edits[i]);}
    emit(-1,total);
    flips.flush();cube.flush();impact.flush();degree.flush();
    cerr<<root<<' '<<name<<" flip incidence\n";
  }
  return 0;
}
} // namespace
int main(int argc,char** argv){
  require(argc==4,"usage: flips scratch_dir output_dir root");
  return main_impl(argv[3],string(argv[2])+"/"+argv[3]);
}
