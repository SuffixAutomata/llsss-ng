#include "causal.hpp"
#include "observed.hpp"
using namespace fragments;

struct S {
  W groups=0,paths=0,vars=0,ports=0,cycle=0,comps=0,maxcomp=0,phase=0,cut=0,single=0,
    dag=0,dagpaths=0,cyclic_paths=0,ambig=0,port_patterns=0,port_collision=0,worst=0,needed=0,
    weighted_vars=0,weighted_ports=0,weighted_cut=0;
  double information=0;
  void add(const S& s){
    groups+=s.groups;paths+=s.paths;vars+=s.vars;ports+=s.ports;cycle+=s.cycle;comps+=s.comps;
    maxcomp+=s.maxcomp;phase+=s.phase;cut+=s.cut;single+=s.single;dag+=s.dag;dagpaths+=s.dagpaths;
    cyclic_paths+=s.cyclic_paths;ambig+=s.ambig;port_patterns+=s.port_patterns;
    port_collision+=s.port_collision;worst=max(worst,s.worst);needed+=s.needed;
    weighted_vars+=s.weighted_vars;weighted_ports+=s.weighted_ports;weighted_cut+=s.weighted_cut;
    information+=s.information;
  }
  void see(Feedback a,U n,U unique,U maximum,U repeated) {
    ++groups;paths+=n;vars+=a.variables;ports+=a.ports;cycle+=a.cyclic;comps+=a.components;
    maxcomp+=a.largest;phase+=a.phase;cut+=a.upper;single+=a.singleton_inputs;
    dag+=a.cyclic==0;dagpaths+=a.cyclic==0?n:0;
    cyclic_paths+=a.cyclic?n:0;
    port_patterns+=unique;port_collision+=repeated;ambig+=maximum>1;
    worst=max<W>(worst,maximum);needed+=bit_width(maximum-1);
    weighted_vars+=W(a.variables)*n;weighted_ports+=W(a.ports)*n;weighted_cut+=W(a.upper)*n;
    information+=log2(n);
    require((maximum==1 || a.cyclic) && U(bit_width(maximum-1))<=a.upper,"missing feedback");
  }
  void emit(ostream& f,string name,U d,U bin)const{
    if(groups)csv(f,name,d,bin,groups,paths,vars,ports,cycle,comps,maxcomp,phase,cut,single,dag,
        dagpaths,ambig,port_patterns,port_collision,worst,needed,information,weighted_vars,
        weighted_ports,weighted_cut);
  }
};
struct Census {
  array<S,size(bins)> cell;
  U h=0;
  void add(const Census& c) {for(U i=0;i<cell.size();++i)cell[i].add(c.cell[i]);}
  void emit(ostream& f,string name,U d)const{
    for(U i=0;i<cell.size();++i)cell[i].emit(f,name,d,bins[i]);
  }
};

struct Work {
  Influence graph;
  Rows first,mask,row;
  vector<Bits<2>> keys;
  Work(Geo g,U d):graph(g),first(d),mask(d),row(d){}
  template<class F>
  void observe(Census& c,Range range,F load){
    auto [l,r]=range;
    U d=mask.size(),n=r-l;
    if(n<2)return;
    auto& g=graph.g;
    auto& cell=c.cell[upper_bound(begin(bins),end(bins),n)-begin(bins)-1];
    load(l,first.data());
    fill(mask.begin(),mask.end(),0);keys.resize(n);
    U tail=min(g.slots(),d);
    keys[0]=pack<Bits<2>>(first.data()+d-tail,tail,g.w);
    for(U j=l+1;j<r;++j){
      load(j,row.data());
      for(U i=0;i<d;++i)mask[i]|=first[i]^row[i];
      keys[j-l]=pack<Bits<2>>(row.data()+d-tail,tail,g.w);
    }
    auto info=n>=512?graph.analyze<true>(mask):graph.analyze(mask);
    if(!info.cyclic){cell.see(info,n,n,1,0);return;}
    sort(keys.begin(),keys.end());
    U total=0,maximum=0,repeated=0;
    for(U i=0;i<n;){
      U j=i+1;while(j<n && keys[j]==keys[i])++j;
      maximum=max(maximum,j-i);repeated+=j-i>1?j-i:0;
      ++total;i=j;
    }
    cell.see(info,n,total,maximum,repeated);
  }
};

void trace(ostream& f,span<const Trial> a,string mode,U d) {
  auto parts=families(a,d);
  vector<Census> local(omp_get_max_threads());
  #pragma omp parallel
  {
    Work w(even_geo(),d);
    #pragma omp for schedule(dynamic,128)
    for(U i=0;i<parts.size();++i) {
      w.observe(local[omp_get_thread_num()],parts[i],[&](U j,R* p){
        copy_n(a[j].path.data()+24-d,d,p);
      });
    }
  }
  Census sum;
  for(auto& s:local)sum.add(s);
  sum.emit(f,mode,d);f.flush();
}

void layers(ostream& f,const Tree& t,U d,bool all) {
  vector<Census> level(t.height()+1);
  vector<uint8_t> is_tip(level.size(),0);
  U h=0;
  for(auto& s:t.tips){while(s.id>=t.level[h+1])++h;is_tip[h]=1;}
  #pragma omp parallel
  {
    Work w(t.g,d);
    #pragma omp for schedule(dynamic,1)
    for(U h=2*t.g.p+d;h<=t.height();++h){
      if(!all && !is_tip[h])continue;
      for(auto group:families(t,h,d))
        w.observe(level[h],group,[&](U i,R* p){t.past(i,p,d);});
    }
  }
  Census sum;
  for(U h=0;h<level.size();++h){
    if(all)sum.add(level[h]);
    if(is_tip[h] && t.level[h+1]-t.level[h]>=10000)level[h].emit(f,to_string(h),d);
  }
  if(all)sum.emit(f,"tree",d);
  f.flush();
}
int main(int argc,char** argv) {
  require(argc==4,"usage: causal scratch_dir output_dir series");
  string series=argv[3];
  ofstream f(string(argv[2])+"/"+series+".causal.csv");
  csv(f,"cohort","rows","min_size","groups","paths","variables","ports","cyclic","components",
      "max_component","phase","feedback","one_input","acyclic","acyclic_paths","ambiguous",
      "port_patterns","colliding_paths","worst","bits_needed","log_size","weighted_vars",
      "weighted_ports","weighted_feedback");
  if(series=="A"||series=="B"){
    for(string name:{"all","kept","lag"}){
      auto a=observed(series,name);
      if(name=="lag")sort(a.begin(),a.end(),[](auto& x,auto& y){return x.path<y.path;});
      for(U d:{8,10,12,14,16,18,20,22,24})trace(f,a,name,d);
      cerr<<series<<' '<<name<<'\n';
    }
  }else{
    Tree t(string(argv[1])+"/"+series+".bin");
    for(U d:{t.g.p,t.g.p+4,2*t.g.p,3*t.g.p}) {
      layers(f,t,d,true);cerr<<series<<" d="<<d<<'\n';
    }
    if(series=="E20")for(U d:{32,48,64,96})layers(f,t,d,false);
  }
}
