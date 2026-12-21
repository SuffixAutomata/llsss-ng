#include "switches.hpp"
using namespace fragments;
namespace {
constexpr U horizon=24;
constexpr U ages[]={0,4,5,7,8,10,12,15,16,20,24};
struct Event{U h,left,right;};
struct Patch {
  array<R,25> delta{},before{};
};
struct Interval{U start,end;};
struct Census {
  W n=0,changed=0,groups=0,root=0,alone=0,several=0,joint=0,one=0,neither=0,
    root_one=0,span=0;
  void add(const Census& b){
    n+=b.n;changed+=b.changed;groups+=b.groups;root+=b.root;alone+=b.alone;
    several+=b.several;joint+=b.joint;one+=b.one;neither+=b.neither;
    root_one+=b.root_one;span+=b.span;
  }
  void emit(ostream& out,string type,U t)const{
    csv(out,type,t,n,changed,groups,root,alone,several,joint,one,neither,root_one,span);
  }
};
struct Children {
  const Tree& t;
  vector<U> begin,pre,sub;
  explicit Children(const Tree& tree):t(tree),begin(t.edge.size()+1),pre(t.edge.size()),
                                         sub(t.edge.size(),1){
    // The expanded tree's siblings and all children of consecutive
    // parents are consecutive, including across layer boundaries.
    for(U i=t.edge.size()-1;i;--i){
      auto p=t.edge[i].parent;sub[p]+=sub[i];++begin[p+1];
    }
    begin[0]=1;
    partial_sum(begin.begin(),begin.end(),begin.begin());
    require(sub[0]==t.edge.size() && begin.back()==t.edge.size(),"bad tree");
    for(U i=1;i<t.edge.size();++i){
      U p=t.edge[i].parent;
      require(i>=begin[p] && i<begin[p+1],"non-consecutive siblings");
      pre[i]=i==begin[p]?pre[p]+1:pre[i-1]+sub[i-1];
    }
  }
  // Is a component exchange represented in the archived prefix set?
  // Only dictionary lookups. No completion or rule evaluation.
  bool present(U parent,const R* past,const Patch& p,U k)const{
    for(U i=0;i<=k;++i){
      U l=begin[parent],r=begin[parent+1];
      while(l<r && (t.edge[l].value^past[i])!=p.delta[i])++l;
      if(l==r)return false;
      parent=l;
    }
    return true;
  }
};

void measure(const Children& c,Switches& groups,U j,U parent,U flip,
             const R* a,const R* b,Patch& p,Census& q) {
  ++q.n;q.changed+=groups.atoms;q.groups+=groups.parts;
  q.root+=groups.size(flip);q.alone+=groups.parts==1;
  q.root_one+=groups.size(flip)==1;
  U id=groups.root(flip),lo=10,hi=0;
  for(U t=0;t<=j;++t){
    U row=0;
    for(U z=a[t]^b[t];z;z&=z-1){
      U x=countr_zero(z);
      if(groups.root(10*t+x)==id)row|=1u<<x;
    }
    p.delta[t]=row;p.before[t]=row&a[t];
    if(row){lo=min<U>(lo,countr_zero(row));hi=max<U>(hi,bit_width(row));}
  }
  q.span+=hi-lo;
  if(groups.parts>1){
    ++q.several;
    bool left=c.present(parent,a,p,j),right=c.present(parent,b,p,j);
    q.joint+=left&&right;q.one+=left!=right;q.neither+=!left&&!right;
  }
}

void dictionary(ostream& out,U age,const vector<Patch>& v,const vector<Interval>& range,bool sign){
  vector<U> order(v.size());iota(order.begin(),order.end(),0);
  auto cmp=[&](U i,U j){
    auto r=memcmp(v[i].delta.data(),v[j].delta.data(),2*(age+1));
    if(!r && sign)r=memcmp(v[i].before.data(),v[j].before.data(),2*(age+1));
    return r<0;
  };
  sort(order.begin(),order.end(),cmp);
  W n=0,others=0,seen=0,top=0;
  for(U l=0;l<order.size();){
    U r=l+1;
    while(r<order.size() && !cmp(order[l],order[r]))++r;
    ++n;top=max<W>(top,r-l);seen+=r-l>1?r-l:0;
    // Two earlier anchors are incomparable iff their subtree
    // intervals are disjoint. Test against all others by extremes.
    U latest=0,earliest=UINT32_MAX;
    for(U i=l;i<r;++i){
      auto a=range[order[i]];
      latest=max(latest,a.start);earliest=min(earliest,a.end);
    }
    for(U i=l;i<r;++i){
      auto a=range[order[i]];
      others+=a.start>=earliest || a.end<=latest;
    }
    l=r;
  }
  csv(out,sign?"signed":"support",age,v.size(),n,seen,others,top);
}
} // namespace

int main(int argc,char** argv){
  require(argc==3,"usage: bursts scratch_dir output_dir");
  string name=string(argv[2])+"/E20";
  Tree t(string(argv[1])+"/E20.bin",false);
  ifstream f(string(argv[1])+"/E20.events",ios::ate|ios::binary);
  require(f && f.tellg()>0 && f.tellg()%sizeof(Event)==0,"missing fork table");
  vector<Event> e(f.tellg()/sizeof(Event));
  f.seekg(0);f.read((char*)e.data(),sizeof(Event)*e.size());
  require(bool(f),"event input incomplete");
  Children child(t);Guards gate(t.g);
  array<vector<Patch>,size(ages)> changes;
  for(auto& a:changes)a.resize(e.size());
  vector<Interval> ranges(e.size());
  using Layers=array<array<Census,2>,size(ages)>;
  vector<Layers> local(omp_get_max_threads());
  #pragma omp parallel for schedule(dynamic,512)
  for(U i=0;i<e.size();++i){
    auto [h,l,r]=e[i];auto& v=local[omp_get_thread_num()];
    R x[41],y[41];
    t.past(l,x,41);t.past(r,y,41);
    const R *a=x+16,*b=y+16;
    U parent=t.up(l,25),anchor=t.up(parent,64);
    require(t.depth(l)==h+24 && parent==t.up(r,25) && popcount(U(*a^*b))==1,"wrong fork");
    ranges[i]={child.pre[anchor],child.pre[anchor]+child.sub[anchor]};
    Switches basic,reduced;
    U next=0,flip=countr_zero(U(*a^*b));
    for(U j=0;j<=horizon;++j){
      gate.extend(basic,reduced,a,b,j);
      if(j!=ages[next])continue;
      require(reduced.parts>=basic.parts && reduced.size(flip)<=basic.size(flip),"incorrect partition");
      Patch p;
      measure(child,basic,j,parent,flip,a,b,p,v[next][0]);
      measure(child,reduced,j,parent,flip,a,b,changes[next][i],v[next][1]);++next;
    }
  }
  ofstream out(name+".components.csv"),d(name+".motifs.csv");
  csv(out,"method","age","events","all_bits","components","initial_bits","connected","split",
      "both_mixes","one_mix","no_mix","single_cell","span");
  csv(d,"method","age","events","keys","repeated","unrelated","largest");
  for(U k=0;k<size(ages);++k)for(U j=0;j<2;++j){
    Census q;
    for(auto& l:local)q.add(l[k][j]);
    q.emit(out,j?"counts":"incidence",ages[k]);
  }
  vector<ostringstream> lines(2*size(ages));
  #pragma omp parallel for schedule(dynamic,1)
  for(U i=0;i<lines.size();++i)
    dictionary(lines[i],ages[i/2],changes[i/2],ranges,i%2);
  for(auto& s:lines)d<<s.str();
}
