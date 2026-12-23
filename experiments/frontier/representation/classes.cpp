// A lossy beam keeping one actual representative per projected class.
// Compare to preserving all roots and omitting a lookahead only after
// a previously confirmed success in that class.
#include "features.hpp"
#include <omp.h>
#include <sstream>

namespace {
using namespace repr;
struct Data {
  const std::vector<Trial> t;
  const std::vector<Feature> a;
  const U ref;
  explicit Data(std::string f) : t(trials(f)),a(load<Feature>(scratch(f)+".features")),ref(reference(f,t)) {
    require(a.size()==t.size(),"feature mismatch");
  }
};
struct Group {
  U first, product, cycles, count=0, live=0, cap=0;
  Word work=0;
};
struct Score {
  Word work=0,live=0,cap=0;
  bool ref=false;
  void add(const Data& d,U i) {
    auto& x=d.t[i];
    work+=x.probe; live+=x.alive && !x.capped; cap+=x.capped; ref|=i==d.ref;
  }
  void emit(std::ostream& out) const {
    out<<','<<work<<','<<live<<','<<cap<<','<<ref;
  }
};
struct Spec {
  std::string label;
  U start,len,columns,lists;
  template<class F> void each(const Data& d,U i,F yield) const {
    for(U j=start;j<start+len;++j) yield(d.t[i].path[j]&columns);
    for(U j=0;j<5;++j) if(lists>>j&1) yield(d.a[i].ids[j]);
  }
  Word hash(const Data& d,U i) const {
    Word z=0;
    each(d,i,[&](U value) {z=z*0x9e3779b97f4a7c15ULL+value;});
    return mix(z);
  }
  bool same(const Data& d,U a,U b) const {
    for(U j=start;j<start+len;++j)
      if((d.t[a].path[j]^d.t[b].path[j])&columns) return false;
    for(U j=0;j<5;++j)
      if((lists>>j&1) && d.a[a].ids[j]!=d.a[b].ids[j]) return false;
    return true;
  }
};

std::string run(const Data& d,const Spec& spec) {
  U mask=std::bit_ceil(U(d.t.size())*2)-1;
  std::vector<U> table(mask+1,none);
  std::vector<Group> groups;
  groups.reserve(d.t.size());
  Word skip=0, saved=0, false_keep=0, ref_skip=0;
  for(U i=0;i<d.t.size();++i) {
    U slot=spec.hash(d,i)&mask;
    while(table[slot]!=none && !spec.same(d,i,groups[table[slot]].first)) slot=(slot+1)&mask;
    if(table[slot]==none) {
      table[slot]=groups.size();
      groups.push_back({i,i,i});
    }
    auto& group=groups[table[slot]];
    auto& t=d.t[i];
    if(group.live) {
      ++skip;
      saved+=t.probe;
      false_keep+=!t.alive;
      ref_skip+=i==d.ref;
    }
    if(d.a[i].product>d.a[group.product].product) group.product=i;
    if(d.a[i].cycles>d.a[group.cycles].cycles) group.cycles=i;
    ++group.count;
    group.live+=t.alive && !t.capped;
    group.cap+=t.capped;
    group.work+=t.probe;
  }
  std::array<Score,3> scores{};
  Word positive=0, together=0, pairs=0, live_pairs=0;
  double random_work=0, random_live=0, random_cap=0, random_ref=0;
  for(auto& g:groups) {
    scores[0].add(d,g.first);
    scores[1].add(d,g.product);
    scores[2].add(d,g.cycles);
    positive+=!!g.live;
    together+=Word(g.live)*(g.live-1);
    live_pairs+=Word(g.live)*(g.count-1);
    pairs+=Word(g.count)*(g.count-1);
    random_work+=double(g.work)/g.count;
    random_live+=double(g.live)/g.count;
    random_cap+=double(g.cap)/g.count;
    if(d.ref!=none && spec.same(d,d.ref,g.first)) random_ref=1./g.count;
  }
  std::ostringstream out;
  out<<std::setprecision(11)<<spec.label<<','<<spec.start<<','<<spec.len<<','<<spec.columns<<','<<spec.lists
     <<','<<groups.size()<<','<<positive<<','<<pairs<<','<<live_pairs<<','<<together;
  for(auto& s:scores) s.emit(out);
  out<<','<<random_work<<','<<random_live<<','<<random_cap<<','<<random_ref
     <<','<<skip<<','<<saved<<','<<false_keep<<','<<ref_skip<<"\n";
  return out.str();
}
} // namespace

int main(int argc,char** argv) {
  require(argc==2,"classes A|B");
  const Data d(argv[1]);
  std::vector<Spec> specs;
  for(U i:{4,8,12,14,16,17,18,19,20,21,22,23,24}) specs.push_back({"prefix",0,i,1023,0});
  for(U i=1;i<=6;++i) specs.push_back({"suffix",24-i,i,1023,0});
  for(U i=1;i<=31;++i) specs.push_back({"lists",0,0,0,i});
  for(U i:{1,2,3,4,5,6,7,8,9}) {
    for(U start: {0U,(10-i)/2,10-i}) {
      for(U len:{4,8,16}) specs.push_back({"stripe",24-len,len,((1u<<i)-1)<<start,0});
      if(i==9) break;
    }
  }
  for(U j=1;j<=4;++j) for(U i:{1,2,4,8,16,5,10,9,15,31})
    specs.push_back({"mixed",24-j,j,1023,i});
  std::vector<std::string> records(specs.size());
  #pragma omp parallel for schedule(dynamic,1)
  for(U i=0;i<specs.size();++i) records[i]=run(d,specs[i]);
  std::cout<<"kind,start,length,columns,lists,groups,positive,pairs,live_pairs,both_live";
  for(auto m:{"first","product","cycles","random"})
    for(auto k:{"work","live","cap","reference"}) std::cout<<','<<m<<'_'<<k;
  std::cout<<",skip_lookahead,saved_lookahead,extra_roots,reference_skipped\n";
  for(auto& line:records) std::cout<<line;
}
