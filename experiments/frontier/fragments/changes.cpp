#include "causal.hpp"
#include "observed.hpp"
using namespace fragments;

namespace {
using Cols=Bits<2>;
struct Pattern {
  U h=0,x=0,y=0,w=0,cells=0,loops=0,cyclic=0,cut=0;
  Rows delta,side;
  explicit Pattern(Slice a,Slice b,Geo g){
    x=g.w;y=a.size();
    U hi=0,top=0;
    Rows mask(a.size());
    for(U i=0;i<a.size();++i)if(R v=a[i]^b[i]){
      mask[i]=v;cells+=popcount(v);
      x=min(x,U(countr_zero(v)));y=min(y,i);
      hi=max(hi,U(bit_width(v)));top=i+1;
    }
    require(cells,"equal endpoints");
    h=top-y;w=hi-x;
    Rows second;
    for(U i=y;i<top;++i){
      delta.push_back(mask[i]>>x);
      side.push_back((a[i]&mask[i])>>x);
      second.push_back((b[i]&mask[i])>>x);
    }
    if(second<side)side.swap(second);
    auto info=Influence(g).analyze<true>(mask);
    require(info.ports==0 && info.cyclic>0,"change at an open port");
    loops=info.components;cyclic=info.cyclic;cut=info.upper;
  }
};
string word(const Rows& r){
  ostringstream o;
  for(U i=0;i<r.size();++i){if(i)o<<'.';o<<hex<<r[i];}
  return o.str();
}
struct Record {
  string cohort;
  U h,a,b;
  Pattern p;
};
struct Counters {
  map<Rows,U> unsigned_shape;
  map<pair<Rows,Rows>,U> signed_shape;
  map<tuple<U,U,Rows,Rows>,U> anchored;
  vector<Record> records;
  U add(string group,U h,U i,U j,Slice a,Slice b,Geo g) {
    auto& p=records.emplace_back(Record{group,h,i,j,Pattern(a,b,g)}).p;
    ++unsigned_shape[p.delta];
    ++signed_shape[{p.delta,p.side}];++anchored[{p.x,p.y,p.delta,p.side}];
    return p.cells;
  }
  void emit(ostream& out,ostream& summary,string group){
    for(auto& r:records) {
      auto& p=r.p;
      csv(out,r.cohort,r.h,r.a,r.b,p.x,p.y,p.w,p.h,p.cells,p.loops,p.cyclic,p.cut,
          word(p.delta),word(p.side),unsigned_shape[p.delta],signed_shape[{p.delta,p.side}],
          anchored[{p.x,p.y,p.delta,p.side}]);
    }
    vector<U> size;
    for(auto& r:records)size.push_back(r.p.cells);
    sort(size.begin(),size.end());
    auto kth=[&](U pct){return size.empty()?0:size[(size.size()-1)*pct/100];};
    U common=0,top=0;
    for(auto& [key,n]:signed_shape){
      if(n>1)common+=n;
      top=max(top,n);
    }
    csv(summary,group,size.size(),unsigned_shape.size(),signed_shape.size(),anchored.size(),
        kth(0),kth(50),kth(95),kth(100),common,top);
  }
};
struct Port {
  Cols bits;
  U id;
  auto operator<=>(const Port&)const=default;
};

void traces(string root,string mode,ostream& out,ostream& summary,ostream& hits){
  auto v=observed(root,mode);
  vector<Port> p;
  for(U i=0;i<v.size();++i)p.push_back({pack<Cols>(v[i].path.data()+19,5,10),i});
  sort(p.begin(),p.end());
  Counters c;
  vector<Bits<4>> diffs;
  for(U i=1;i<p.size();++i)if(p[i-1].bits==p[i].bits){
    U a=p[i-1].id,b=p[i].id;
    c.add(mode,24,a,b,v[a].path,v[b].path,even_geo());
    diffs.push_back(pack<Bits<4>>(v[a].path.data(),24,10)^pack<Bits<4>>(v[b].path.data(),24,10));
    require(i<2||p[i-2].bits!=p[i].bits,"more than two interiors");
  }
  c.emit(out,summary,mode);
  // Which fixed cell locations suffice to tell all collisions apart?
  // Greedy upper bound. A disjoint packing gives a lower bound.
  sort(diffs.begin(),diffs.end(),[](auto a,auto b){
    if(a.weight()!=b.weight())return a.weight()<b.weight();
    return a<b;
  });
  Bits<4> taken{};
  U floor=0;
  for(auto d:diffs)if(!(taken&d).any()){taken|=d;++floor;}
  U step=0;
  while(!diffs.empty()){
    array<U,190> freq{};
    for(auto d:diffs)for(U j=0;j<freq.size();++j)freq[j]+=d.bit(j);
    U m=max_element(freq.begin(),freq.end())-freq.begin();
    csv(hits,root,mode,floor,++step,m/10,m%10,freq[m],diffs.size()-freq[m]);
    erase_if(diffs,[&](auto d){return d.bit(m);});
  }
}
void tree(const Tree& t,ostream& out,ostream& summary){
  Geo g=t.g;
  U d=3*g.p;
  vector<Counters> results(t.height()+1);
  #pragma omp parallel for schedule(dynamic,1)
  for(U h=2*g.p+d;h<=t.height();++h){
    vector<Port> p;
    Rows a(d),b(d);
    for(auto [l,r]:families(t,h,d)){
      if(l+1==r)continue;
      p.resize(r-l);
      for(U i=l;i<r;++i){
        t.past(i,a.data(),g.slots());
        p[i-l]={pack<Cols>(a.data(),g.slots(),g.w),i};
      }
      sort(p.begin(),p.end());
      for(U i=1;i<p.size();++i)
        for(U j=i;j>0 && p[j-1].bits==p[i].bits;--j){
          U u=p[j-1].id,v=p[i].id;
          t.past(u,a.data(),d);t.past(v,b.data(),d);
          results[h].add("tree",h,u,v,a,b,g);
        }
    }
  }
  Counters total;
  for(auto& c:results){
    for(auto& [k,n]:c.unsigned_shape)total.unsigned_shape[k]+=n;
    for(auto& [k,n]:c.signed_shape)total.signed_shape[k]+=n;
    for(auto& [k,n]:c.anchored)total.anchored[k]+=n;
    for(auto& r:c.records)total.records.push_back(move(r));
  }
  total.emit(out,summary,"tree");
}
} // namespace

int main(int argc,char** argv) {
  require(argc==4,"usage: changes scratch_dir output_dir series");
  string s=argv[3],base=string(argv[2])+"/"+s;
  ofstream out(base+".changes.csv"),summary(base+".exceptions.csv");
  csv(out,"group","height","a","b","x","y","width","span","cells","sccs","cyclic","feedback",
      "delta_hex","one_side_hex","same_support","same_signed","same_anchored");
  csv(summary,"group","pairs","support","signed","anchored","min","median","p95","max","shared","top");
  if(s=="A"||s=="B"){
    ofstream hits(base+".clues.csv");
    csv(hits,"root","group","packing","step","row","x","separated","left");
    for(string mode:{"all","kept","lag"})traces(s,mode,out,summary,hits);
  }else tree(Tree(string(argv[1])+"/"+s+".bin",false),out,summary);
}
