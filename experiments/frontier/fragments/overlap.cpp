// Repeatedly intersect supports of shared inputs of local equations.
// All disclosures come from the single supplied 24-row path. No other
// path through these constraints is constructed or tested.
#include "support.hpp"

using namespace fragments;
using namespace fragments::band;
namespace {
constexpr U wf=11,height=24,ports=5,nmax=equations+ports;
constexpr U degree_limit=11,edge_limit=4*nmax;
enum Direction: U { single=0, across=1, along=2, list=4 };
constexpr array schemes{"bits","horizontal","vertical","both","lists","lists_x","lists_y","full"};
constexpr W all(U k){return k==6?~W(0):(W(1)<<(1u<<k))-1;}

// Relax a message to the Cartesian product of its unary projections.
constexpr W ones(U i){
  W v=0;
  for(U j=0;j<64;++j)if((j>>i)&1)v|=W(1)<<j;
  return v;
}
constexpr array<W,6> patterns{ones(0),ones(1),ones(2),ones(3),ones(4),ones(5)};
inline W weaken(W relation,U k){
  W result=all(k);
  for(U i=0;i<k;++i){
    W p=patterns[i];
    if(!(relation&p))result&=~p;
    if(!(relation&~p))result&=p;
  }
  return result;
}

struct Arc{
  U to,edge,kind,k,mask;
  const W* codes;
};
struct Site{
  U factor=0,bit=0;
};
struct Factor {
  vector<U> vars;
  vector<R> allowed;
  vector<Arc> links;
};
struct Graph{
  U count,edges=0,multi=0,max_shared=0;
  array<Factor,nmax> f;
  array<Site,cells> owner{};
  array<vector<W>,1024> cache;  // compact projection on any <=6 local bits
  array<U,7> contact{};
  Graph(const Graph&)=delete;
  Graph& operator=(const Graph&)=delete;
  static U index(const Factor& r,U u){
    auto i=find(r.vars.begin(),r.vars.end(),u);
    return i==r.vars.end()?0:1u<<(i-r.vars.begin());
  }
  static U shared(const Factor& r,const Factor& s){
    U mask=0;
    for(auto v:s.vars)mask|=index(r,v);
    return mask;
  }
  const W* lookup(U mask){
    auto& v=cache[mask];
    if(v.empty()){
      v.resize(1024);
      for(U i=0;i<1024;++i){
        U z=0;
        for(U m=mask,j=1;m;m&=m-1,j*=2)if(i&(m&-m))z|=j;
        v[i]=W(1)<<z;
      }
    }
    return v.data();
  }
  void connect(U a,U b,U kind){
    auto& left=f[a];auto& right=f[b];
    U m=shared(left,right),n=shared(right,left);
    U k=popcount(m);
    require(k>=1 && k<=6 && U(popcount(n))==k && edges<edge_limit,"bad intersection");
    left.links.push_back({b,edges,kind,k,m,lookup(m)});
    right.links.push_back({a,edges,kind,k,n,lookup(n)});
    ++edges;++contact[k];max_shared=max(max_shared,k);
  }
  // Verify that every nonempty pair intersection is preserved along
  // a path. Equality of the stored projections thus implies agreement
  // on all pair intersections, including the ones we omit.
  void check(){
    for(U i=0;i<count;++i){
      auto& a=f[i];
      require(a.links.size()<=degree_limit && is_sorted(a.vars.begin(),a.vars.end()) &&
              adjacent_find(a.vars.begin(),a.vars.end())==a.vars.end(),"invalid local scope");
      for(U j=0;j<i;++j){
        U m=shared(a,f[j]);
        if(!m)continue;
        ++multi;
        array<bool,nmax> seen{};
        U todo[nmax]{i},n=1;seen[i]=true;
        for(U t=0;t<n && !seen[j];++t)for(auto& e:f[todo[t]].links){
          if(seen[e.to] || (shared(a,f[e.to])&m)!=m)continue;
          seen[e.to]=true;todo[n++]=e.to;
        }
        require(seen[j],"an omitted intersection lost variables");
      }
    }
  }
  Graph(const Layout& g,const even20::Record& seed,bool lists):count(equations+lists*ports){
    for(U i=0;i<equations;++i){
      auto& sc=g.scope[i];auto& a=f[i];
      U fixed=0,base=0;
      for(U j=0;j<sc.table->k;++j){
        int u=sc.id[j];
        if(u<0){
          ++fixed;
          base|=U((seed.path[(160+u)/10]>>((160+u)%10))&1)<<j;
        }else a.vars.push_back(u);
      }
      for(U v=0;v<(1u<<a.vars.size());++v)
        if(sc.table->valid[base|(v<<fixed)])a.allowed.push_back(v);
    }
    for(U i=equations;i<count;++i){
      auto& a=f[i];a.allowed=seed.domain[i-equations];
      for(U j=0;j<10;++j)a.vars.push_back(10*(i-equations)+j);
    }
    for(U i=0;i<equations;++i){
      U x=i%wf,t=i/wf;
      if(x<10)connect(i,i+1,across);
      if(t>=8)connect(i,i-8*wf,along);
      if(x<10 && t>=5)connect(i,i-5*wf,single);
      if(lists && t<ports)connect(i,equations+t,list);
      if(x<10){
        U site=t*10+x;
        owner[site]={i,index(f[i],site)};
        require(owner[site].bit,"missing cell");
      }
    }
    check();
  }
};

struct Values{
  array<R,512> tuples;
  U size,change,common;
};
struct Effort{
  W pops=0,scans=0,tuples=0,filtered=0,sent=0,nonproduct=0;
  void add(const Effort& z){
    pops+=z.pops;scans+=z.scans;tuples+=z.tuples;
    filtered+=z.filtered;sent+=z.sent;nonproduct+=z.nonproduct;
  }
};
struct Working{
  const Graph& g;
  U policy;
  array<Values,nmax> d{};
  array<W,edge_limit> msg{};
  array<U,nmax> todo{};
  array<bool,nmax> scheduled{};
  U n=0;
  Effort e;
  void mark(U i){
    if(!scheduled[i]){
      scheduled[i]=true;todo[n++]=i;
    }
  }
  explicit Working(const Graph& graph,U u):g(graph),policy(u){
    for(U i=0;i<g.count;++i){
      auto& a=g.f[i];auto& v=d[i];
      v.size=a.allowed.size();
      require(v.size && v.size<=512,"too many entries for this sample");
      copy(a.allowed.begin(),a.allowed.end(),v.tuples.begin());
      for(auto& arc:a.links)msg[arc.edge]=all(arc.k);
      mark(i);
    }
    close();
  }
  void close(){
    while(n){
      U i=todo[--n];scheduled[i]=false;
      auto& v=d[i];auto& links=g.f[i].links;
      ++e.pops;e.scans+=v.size;
      U kept=0,one=0,zero=0;
      for(U j=0;j<v.size;++j){
        U y=v.tuples[j];
        bool ok=true;
        for(auto& l:links)if(!(l.codes[y]&msg[l.edge])){ok=false;break;}
        if(ok){
          v.tuples[kept++]=y;
          one|=y;zero|=~y;
        }
      }
      require(kept,"lost all local tuples");
      e.filtered+=v.size-kept;v.size=kept;
      v.change=zero&one;v.common=one&~zero;
      for(auto& l:links){
        W proj=0;
        for(U j=0;j<kept;++j)proj|=l.codes[v.tuples[j]];
        e.tuples+=kept;
        W& m=msg[l.edge];
        require(proj && !(proj&~m),"inconsistent intersection");
        if(l.k>1 && !(l.kind&policy))proj=weaken(proj,l.k);
        if(proj!=m){
          ++e.sent;
          e.nonproduct+=l.k>1 && proj!=weaken(proj,l.k);
          m=proj;mark(l.to);
        }
      }
    }
  }
  void pin(U id,const Trial& t){
    auto [f,b]=g.owner[id];
    auto& v=d[f];
    bool answer=(t.path[id/10]>>(id%10))&1;
    if(!(v.change&b)){
      require(answer==bool(v.common&b),"pin contradicts an implication");
      return;
    }
    U n=0;
    for(U i=0;i<v.size;++i){
      U val=v.tuples[i];
      if(bool(val&b)==answer)v.tuples[n++]=val;
    }
    require(n,"pin not supported");
    v.size=n;mark(f);
  }
  array<R,24> free_mask(const Trial& t)const{
    array<R,24> mask{};
    for(U i=0;i<cells;++i){
      auto [f,b]=g.owner[i];auto& v=d[f];
      if(v.change&b)mask[i/10]|=1u<<(i%10);
      else require(bool(v.common&b)==bool((t.path[i/10]>>(i%10))&1),"incorrect implication");
    }
    return mask;
  }
  // Independent test of retained support at every equation.
  void verify(const Trial& t)const{
    for(U i=0;i<g.count;++i){
      auto& a=g.f[i];auto& v=d[i];
      U word=0;
      for(U k=0;k<a.vars.size();++k){
        U id=a.vars[k];
        word|=U((t.path[id/10]>>(id%10))&1)<<k;
        auto [f,b]=g.owner[id];
        require(bool(v.change&(1u<<k))==bool(d[f].change&b),"unary disagreement");
      }
      require(find(v.tuples.begin(),v.tuples.begin()+v.size,word)!=v.tuples.begin()+v.size,
              "observed tuple was removed");
      for(auto& l:a.links){
        W u=0;
        for(U j=0;j<v.size;++j)u|=l.codes[v.tuples[j]];
        if(l.k>1 && !(l.kind&policy))u=weaken(u,l.k);
        require(u==msg[l.edge],"unfinished semijoin");
      }
    }
  }
};

struct Stats{
  W n=0,total=0,zero=0,values=0,live=0,nonproduct=0;
  U low=UINT32_MAX,peak=0;
  array<U,cells+1> hist{};
  Effort cost{};
  void add(const Working& w,const array<R,24>& free,const Trial& t){
    ++n;
    U count=0;
    for(U i=0;i<24;++i){
      count+=popcount(free[i]);
      live+=popcount(U(free[i]&t.path[i]));
    }
    total+=count;zero+=!count;
    low=min(low,count);peak=max(peak,count);++hist[count];
    for(U i=0;i<w.g.count;++i)values+=w.d[i].size;
    for(U i=0;i<w.g.count;++i)for(auto& l:w.g.f[i].links)
      if(i<l.to && l.k>1 && w.msg[l.edge]!=weaken(w.msg[l.edge],l.k))++nonproduct;
    cost.add(w.e);
  }
  void merge(const Stats& z){
    n+=z.n;total+=z.total;zero+=z.zero;values+=z.values;live+=z.live;
    nonproduct+=z.nonproduct;low=min(low,z.low);peak=max(peak,z.peak);
    cost.add(z.cost);
    for(U i=0;i<hist.size();++i)hist[i]+=z.hist[i];
  }
  U quantile(U q)const{
    W count=0;
    for(U i=0;i<hist.size();++i){
      count+=hist[i];
      if(100*count>=n*q)return i;
    }
    return UINT32_MAX;
  }
};
using Report=array<Stats,17>;
using Marks=array<array<R,24>,17>;
void measure(ostream& out,const Graph& g,const Circuit& q,const vector<Trial>& a,
             U method,vector<Marks>& reference){
  Working base(g,method);
  vector<Report> local(omp_get_max_threads());
  #pragma omp parallel for schedule(dynamic,2)
  for(U i=0;i<a.size();++i){
    auto& s=local[omp_get_thread_num()];
    auto w=base;auto& t=a[i];
    State check(q,t,0);
    for(U j=0;j<=16;++j){
      if(j){
        for(U x=0;x<10;++x)w.pin((24-j)*10+x,t);
        w.close();
        if(!method){check.row(24-j);check.close(q,t);}
      }
      auto m=w.free_mask(t);
      if(!method){
        require(m==check.unknown,"unary closure discrepancy");
        reference[i][j]=m;
      }else{
        for(U k=0;k<24;++k)require(!(m[k]&~reference[i][j][k]),"weaker than unary");
      }
      if((i&63)==0)w.verify(t);
      s[j].add(w,m,t);
    }
  }
  for(U j=0;j<=16;++j){
    Stats z;
    for(auto& v:local)z.merge(v[j]);
    auto& e=z.cost;
    csv(out,g.count-equations,schemes[method],g.count,g.multi,g.edges,g.max_shared,j,
        z.n,z.zero,z.total,z.live,z.low,z.quantile(50),z.quantile(95),z.peak,
        z.values,z.nonproduct,e.pops,e.scans,e.tuples,e.filtered,e.sent,e.nonproduct);
    if(j==8 || j==10)cerr<<g.count<<' '<<schemes[method]<<' '<<j<<' '<<z.zero
      <<" / "<<z.n<<", mean "<<double(z.total)/z.n<<'\n';
  }
  out.flush();
}
} // namespace

int main(int argc,char** argv){
  require(argc==4 || argc==5,"usage: overlap scratch_dir output_dir A|B [samples]");
  string root=argv[3];U n=argc==5?stoul(argv[4]):2048;
  auto seed=trialseed(root);Layout layout(even_geo(),24);
  ofstream out(string(argv[2])+"/"+root+".overlap.csv");
  csv(out,"lists","scheme","factors","intersections","edges","max_shared","pinned","n","zero",
      "sum","live","min","p50","p95","max","entries","correlated","visits","scans",
      "reports","removed","messages","joint_messages");
  auto a=trials(root);
  require(n>=1 && n<a.size(),"wrong sample count");
  vector<Trial> examples;
  for(U j=0;j<n;++j)examples.push_back(a[(2*W(j)+1)*a.size()/(2*n)]);
  vector<Marks> reference(n);
  for(bool lists:{false,true}){
    Graph g(layout,seed,lists);Circuit q(layout,seed,lists);
    for(U i=0;i<(lists?8u:4u);++i)measure(out,g,q,examples,i,reference);
  }
  require(bool(out),"writing results failed");
}
