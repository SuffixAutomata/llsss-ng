#pragma once
#include "observed.hpp"
namespace fragments {
using Patch=Bits<4>;
struct Seam {
  Patch left,common,right;
  string shape;
  U width;
};
inline Seam make_seam(U w,U d,span<const U> start,U width) {
  Seam s{};s.width=width;
  for(U b:start)s.shape+=char(b<10?'0'+b:'A'+b-10);
  for(U i=0;i<d;++i){
    U b=start[i%start.size()];
    require(b>0 && b+width<w,"empty exclusive region");
    s.left.put(w*i,(1u<<b)-1);
    s.common.put(w*i,((1u<<width)-1)<<b);
    s.right.put(w*i,(1u<<w)-(1u<<(b+width)));
  }
  return s;
}
inline vector<Patch> patches(span<const Trial> v) {
  vector<Patch> p(v.size());
  for(U i=0;i<v.size();++i)p[i]=pack<Patch>(v[i].path.data(),24,10);
  return p;
}

// Intern projected strings. Hashes are only slot hints. Every accepted
// hit is compared on all the selected bits and any extra discriminator.
template<class B=Patch>
class Index {
  span<const B> a;
  B mask;
  vector<U> table;
  U count=0;
 public:
  Index(span<const B> v,B m):a(v),mask(m),table(bit_ceil(v.size()*3/2+1),UINT32_MAX){}
  template<class Tag>
  U lookup(U i,Tag tag) {
    const auto b=a[i]&mask;
    W z=tag(i),h=z;
    for(W x:b.a)h=mix(h^x);
    U slot=h&(table.size()-1);
    while(true){
      U key=table[slot];
      if(key==UINT32_MAX){table[slot]=i;++count;return i;}
      if((a[key]&mask)==b && tag(key)==z)return key;
      slot=(slot+1)&(table.size()-1);
    }
  }
  U lookup(U i){return lookup(i,[](U){return W(0);});}
  U size()const{return count;}
};
inline U projection(span<const Patch> v,Patch m){
  Index x(v,m);
  for(U i=0;i<v.size();++i)x.lookup(i);
  return x.size();
}

// A finite bipartite relation conditioned on a common observation.
// Each half of an edge is an exact projection of an archived member.
struct Link {
  U sid,u,v;
  auto operator<=>(const Link&)const=default;
};
struct Side {
  U n=0,classes=0,entries=0,fooling=0;
};
struct Neighbors {
  vector<U> offset,index,seen;
  U tag=0;
  explicit Neighbors(U n):seen(n){}
  // Input is in row, column order. Select a row if it contains an
  // element absent from all selected earlier rows. These selected
  // edges are pairwise incompatible in any all-ones rectangle.
  Side analyze(span<const Link> a){
    offset.clear();
    offset.push_back(0);
    for(U i=1;i<a.size();++i)if(a[i].u!=a[i-1].u)offset.push_back(i);
    offset.push_back(a.size());
    Side s;
    s.n=offset.size()-1;
    if(++tag==0){fill(seen.begin(),seen.end(),0);++tag;}
    if(s.n==a.size()) {
      for(auto& e:a)if(seen[e.v]!=tag){seen[e.v]=tag;++s.classes;}
      s.fooling=s.entries=s.classes;
      return s;
    }
    index.resize(s.n);iota(index.begin(),index.end(),0);
    auto degree=[&](U i){return offset[i+1]-offset[i];};
    auto cmp=[&](U i,U j){
      if(degree(i)!=degree(j))return degree(i)<degree(j);
      for(U k=0;k<degree(i);++k) {
        U x=a[offset[i]+k].v,y=a[offset[j]+k].v;
        if(x!=y)return x<y;
      }
      return false;
    };
    sort(index.begin(),index.end(),cmp);
    for(U t=0;t<s.n;++t){
      U i=index[t];
      if(t && !cmp(index[t-1],i))continue;
      ++s.classes;s.entries+=degree(i);
      bool has=false;
      for(U j=offset[i];j<offset[i+1];++j){
        has|=seen[a[j].v]!=tag;
        seen[a[j].v]=tag;
      }
      s.fooling+=has;
    }
    return s;
  }
};

struct Census {
  W n=0,states=0,ls=0,rs=0,inflated=0,one_edge=0,one_side=0,
    rectangles=0,full=0,partial=0,lower=0,upper=0,left_labels=0,right_labels=0,
    max_upper=0,at_most_two=0,at_most_four=0,at_least_five=0,encoded=0;
  double log_gap=0;
  void add(span<Link> edges,Neighbors& aux) {
    W k=edges.size();
    n+=k;++states;
    if(k==1){
      ++ls;++rs;++inflated;++one_edge;++lower;++upper;
      ++left_labels;++right_labels;++encoded;++at_most_two;++at_most_four;
      max_upper=max(W(1),max_upper);
      return;
    }
    // Each input group is a simple graph. It may be reordered here.
    for(U j=1;j<k;++j)require(edges[j]!=edges[j-1],"duplicate edge within boundary");
    Side a=aux.analyze(edges);
    for(auto& e:edges)swap(e.u,e.v);
    sort(edges.begin(),edges.end());
    Side b=aux.analyze(edges);
    ls+=a.n;rs+=b.n;
    W possible=W(a.n)*b.n;
    inflated+=possible;
    if(a.n==1 || b.n==1)one_side+=k;
    else if(k==possible){++rectangles;full+=k;}
    else partial+=k;
    U low=max({a.fooling,b.fooling,U(bit_width(max(a.classes,b.classes)))}),
      high=min(a.classes,b.classes);
    require(low<=high && (possible==k)==(high==1),"inconsistent rectangle bounds");
    lower+=low;upper+=high;
    left_labels+=a.classes;right_labels+=b.classes;
    max_upper=max(max_upper,W(high));
    at_most_two+=high<=2?k:0;at_most_four+=high<=4?k:0;
    at_least_five+=low>=5?k:0;
    // Counts of unit incidences, choosing raw edges or one orientation
    // of disjoint stars of identical neighborhoods separately per key.
    encoded+=min<W>({k,a.n+a.entries,b.n+b.entries});
    log_gap+=k*log2(double(possible)/k);
  }
  static void header(ostream& out){
    csv(out,"cohort","width","shape","condition","members","seams","left","right","join","single",
        "star","rectangles","full","partial","lower","upper","left_classes","right_classes",
        "max_upper","le2","le4","ge5","encoded","mean_gap_bits");
  }
  void emit(ostream& out,string cohort,const Seam& s,string cond)const{
    csv(out,cohort,s.width,s.shape,cond,n,states,ls,rs,inflated,one_edge,one_side,rectangles,full,
        partial,lower,upper,left_labels,right_labels,max_upper,at_most_two,at_most_four,at_least_five,
        encoded,log_gap/n);
  }
};

inline Census census(span<const Patch> p,const Seam& s,span<const W> tag={}) {
  U n=p.size();
  vector<Link> edges(n);
  auto project=[&](Patch m,auto store,auto get){
    Index x(p,m);
    for(U i=0;i<n;++i)store(i,x.lookup(i,get));
  };
  auto zero=[](U){return W(0);};
  project(s.left,[&](U i,U v){edges[i].u=v;},zero);
  project(s.right,[&](U i,U v){edges[i].v=v;},zero);
  project(s.common,[&](U i,U v){edges[i].sid=v;},[&](U i){return tag.empty()?0:tag[i];});
  sort(edges.begin(),edges.end());
  Neighbors aux(n);
  Census result;
  for(U i=0;i<n;){
    U j=i+1;
    while(j<n && edges[i].sid==edges[j].sid)++j;
    result.add(span<Link>(edges.data()+i,j-i),aux);
    i=j;
  }
  return result;
}

// Distinguish left prefixes with different allowed right suffixes in the
// initial five domains. A Cartesian product at equal (seam, tags) then
// preserves each domain exactly. Only the original lists are consulted.
struct DomainTags {
  array<array<U,1024>,5> tag{};
  array<R,5> mask{};
  DomainTags(const even20::Record& seed,const Seam& s){
    auto left=s.left|s.common;
    for(U i=0;i<5;++i) {
      mask[i]=left.get(10*i)&1023;
      map<R,Rows> suffixes;
      for(auto r:seed.domain[i])suffixes[r&mask[i]].push_back(r&~mask[i]);
      map<Rows,U> ids;
      for(auto& [r,v]:suffixes)tag[i][r]=ids.try_emplace(v,ids.size()+1).first->second;
    }
  }
  W operator()(const Trial& t)const {
    W z=0;
    for(U i=0;i<5;++i){
      U n=tag[i][t.path[i]&mask[i]];
      require(n>0 && n<=1024,"unknown left domain segment");
      z=(z<<10)|(n-1);
    }
    return z;
  }
};
} // namespace fragments
