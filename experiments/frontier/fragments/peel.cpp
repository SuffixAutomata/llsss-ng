// Incremental unit implications, evaluated only on the two existing
// collections of recorded 24-row strings. No branch is tried. Every
// inference agrees with the record or the measurement aborts.
#include "causal.hpp"
#include "support.hpp"
using namespace fragments;
using namespace fragments::band;
namespace {
struct Totals {
  W n=0,zero=0,live=0,empty=0,sum=0,peak=0;
  array<W,cells+1> freq{};
  void add(U count,U other=0){
    ++n;zero+=count==0;empty+=other==0;live+=other;sum+=count;
    peak=max<W>(peak,count);++freq[count];
  }
  void see(const State& a,const Trial& t){
    U activity=0;
    for(U i=0;i<19;++i)activity+=popcount(U(a.unknown[i]&t.path[i]));
    add(a.left(),activity);
  }
  void merge(const Totals& b){
    n+=b.n;zero+=b.zero;live+=b.live;empty+=b.empty;sum+=b.sum;peak=max(peak,b.peak);
    for(U i=0;i<freq.size();++i)freq[i]+=b.freq[i];
  }
  U quantile(U q)const{
    W count=0;
    for(U i=0;i<freq.size();++i){count+=freq[i];if(100*count>=n*q)return i;}
    return UINT32_MAX;
  }
  void emit(ostream& out,string sample,string kind,U k)const{
    csv(out,sample,kind,k,n,zero,sum,live,empty,quantile(5),quantile(50),quantile(95),peak);
  }
};
struct Study {
  array<Totals,12> pins;
  Totals hints,feedback,units,first,loops;
  array<Totals,18> order;
  void merge(const Study& b){
    for(U i=0;i<pins.size();++i)pins[i].merge(b.pins[i]);
    hints.merge(b.hints);feedback.merge(b.feedback);units.merge(b.units);
    first.merge(b.first);loops.merge(b.loops);
    for(U i=0;i<order.size();++i)order[i].merge(b.order[i]);
  }
  void emit(ostream& out,string sample)const{
    for(U i=0;i<pins.size();++i)pins[i].emit(out,sample,"end",5+i);
    hints.emit(out,sample,"hints",5);feedback.emit(out,sample,"phase",5);
    units.emit(out,sample,"phase_reveal",5);
    first.emit(out,sample,"chronological_reveal",5);
    loops.emit(out,sample,"cyclic",5);
    for(U i=0;i<order.size();++i){
      U phase=i/3;
      string mode=phase?"r"+to_string(phase+2):"any";
      order[i].emit(out,sample,mode+"_"+array{"first","last","pressure"}[i%3],5);
    }
  }
};
void measure(ostream& out,string root,string sample){
  auto a=observed(root,sample);
  auto seed=trialseed(root);
  Layout layout(even_geo(),24);
  Circuit q(layout,seed);
  vector<Study> local(omp_get_max_threads());
  #pragma omp parallel
  {
    auto& stat=local[omp_get_thread_num()];
    Influence causal(even_geo());
    #pragma omp for schedule(dynamic,256)
    for(U i=0;i<a.size();++i){
      auto& t=a[i];
      State v(q,t);
      if(i%128==63){
        // Minimum phase within each directed component. Disclosing a
        // feedback set always suffices, independent of observed support.
        auto f=causal.analyze<true>(v.unknown);
        require(!f.ports && f.upper<=20,"uncovered terminal cell");
        stat.loops.add(f.cyclic);
        stat.feedback.add(f.upper);
        for(U j=0;j<stat.order.size();++j){
          U phase=j/3;
          stat.order[j].add(v.disclose(q,t,phase?phase+2:0,j%3));
        }
        State z=v;
        U count=0;
        for(U id:causal.cuts)if(z.free(id)){
          ++count;z.add(id);z.close(q,t);
        }
        require(!z.left(),"feedback did not cover the equations");
        stat.units.add(count);
        z=v;count=0;
        for(U j=0;j<190 && z.left();++j)if(z.free(j)){
          ++count;z.add(j);z.close(q,t);
        }
        require(!z.left(),"unanswered port");
        stat.first.add(count);
      }
      State z=v;
      if(root=="A"){z.add(120);z.add(90);}
      else{z.add(173);z.add(54);}
      z.close(q,t);
      stat.hints.see(z,t);
      for(U j=0;j<12;++j){
        if(j && v.left()){v.row(19-j);v.close(q,t);}
        if(i%65536==44)v.verify(layout,seed,t,5+j);
        stat.pins[j].see(v,t);
      }
    }
  }
  Study sum;
  for(auto& v:local)sum.merge(v);
  sum.emit(out,sample);out.flush();
  cerr<<root<<' '<<sample<<" closures "<<a.size()<<'\n';
}
} // namespace

int main(int argc,char** argv){
  require(argc==4,"usage: peel scratch_dir output_dir A|B");
  ofstream out(string(argv[2])+"/"+argv[3]+".peel.csv");
  csv(out,"population","metric","pinned_rows","n","zero","sum","free_live","no_free_live",
      "p05","p50","p95","peak");
  for(string sample:{"kept","all","lag"})measure(out,argv[3],sample);
  require(bool(out),"writing output failed");
}
