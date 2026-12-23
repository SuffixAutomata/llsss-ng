// Construct an actual diagram with one central symbol, a deterministic
// prefix automaton and a deterministic suffix automaton read backwards.
// Dropping states from either side can only remove recorded paths.
#include "blocks.hpp"
namespace {
using namespace blocks;
using fragments::Diagram;
using fragments::Trial;
using fragments::Key;
using fragments::key;

struct Classes {
  vector<U> ranks,counts;
  void init(const View& v,const View& w,U n) {
    Side s(v,w,n);
    U size=s.size();
    vector<U> ids(size),p(size),mass(size);
    for(U j=0;j<size;++j) mass[j]=s.weight[j]*s.neighbors(s.first[j]).size();
    iota(ids.begin(),ids.end(),0);
    stable_sort(ids.begin(),ids.end(),[&](U x,U y){return mass[x]>mass[y];});
    counts.resize(size+1);
    for(U i=0;i<size;++i) {
      p[ids[i]]=i;
      counts[i+1]=counts[i]+mass[ids[i]];
    }
    require(counts.back()==n,"residual count");
    ranks.resize(n);
    for(U i=0;i<n;++i) ranks[i]=p[s.cls[id(v,i)]];
  }
  U loss(U k) const {return k>=counts.size()?0:counts.back()-counts[k];}
};

struct Plan {
  U width,loss,previous,center;
  string left,right;
};
struct Transition {
  U from,letter,to;
  auto operator<=>(const Transition&) const=default;
};
struct Ledger {
  U n=0,kept=0,confirmed=0,known=0;
  W work=0;
  void add(const Trial& t) {
    ++n;
    kept+=t.alive;
    confirmed+=t.alive && !t.capped;
    known+=t.probe>0;
    work+=t.probe;
  }
};
struct Graph {
  const vector<Trial>& data;
  U n,d,full,reference;
  Diagram diagram;
  vector<Classes> residual;
  Graph(const vector<Trial>& rows,U dim,U ref):
      data(rows),n(rows.size()),d(dim),full((1u<<d)-1),reference(ref),diagram(d,n),residual(full) {
    #pragma omp parallel for schedule(dynamic,1)
    for(U j=0;j<d;++j) diagram.column(j,[&](U i)->U {
      const U basis[]={3,11,19,20,21,22,23};
      return d==5?key(rows[i])[j]:rows[i].path[basis[j]];
    });
    for(U k=2;k<d;++k) {
      #pragma omp parallel for schedule(dynamic,1)
      for(U m=1;m<full;++m) if(U(popcount(m))==k) diagram.project(m);
    }
    #pragma omp parallel for schedule(dynamic,1)
    for(U m=1;m<full;++m) residual[m].init(diagram.v[m],diagram.v[full^m],n);
    for(U m=1;m<full;++m) if(popcount(m)>1) vector<U>().swap(diagram.v[m].id);
    residual[0].ranks.resize(n);
  }
  Plan price(U width) const {
    vector<U> cost(full);
    vector<string> path(full);
    for(U m=1;m<full;++m) {
      cost[m]=none;
      for(U j=0;j<d;++j) if(m>>j&1) {
        U prev=m^(1u<<j);
        if(cost[prev]<cost[m]) {
          cost[m]=cost[prev];
          path[m]=path[prev]+char('0'+j);
        }
      }
      cost[m]+=residual[m].loss(width);
    }
    Plan ans{width,none,0,0,"",""};
    for(U j=0;j<d;++j) for(U m=0;m<full;++m) if(!(m>>j&1)) {
      U other=full^m^(1u<<j);
      if(cost[m]+cost[other]<ans.loss)
        ans={width,cost[m]+cost[other],0,j,path[m],path[other]};
    }
    return ans;
  }
  Plan choose(U percent) const {
    U allowed=n*percent/100;
    U lo=0,hi=n;
    while(hi>lo+1) {
      U mid=(lo+hi)/2;
      if(price(mid).loss<=allowed) hi=mid;
      else lo=mid;
    }
    Plan p=price(hi);
    p.previous=price(hi-1).loss;
    require(p.loss<=allowed && p.previous>allowed,"width threshold");
    return p;
  }
  template<class Body> void each(const string& arm,Body fn) const {
    U m=0;
    for(auto ch:arm) {
      U j=ch-'0',next=m|(1u<<j);
      fn(m,j,next);
      m=next;
    }
  }
  void test(const string& f,const string& pop,U percent) const {
    auto p=choose(percent);
    vector<uint8_t> lost(n);
    for(auto& arm:{p.left,p.right}) each(arm,[&](U,U,U next) {
      for(U i=0;i<n;++i) lost[i]|=residual[next].ranks[i]>=p.width;
    });
    Ledger all,omit;
    for(U i=0;i<n;++i) {all.add(data[i]);if(lost[i]) omit.add(data[i]);}
    require(omit.n<=p.loss,"unsafe union estimate");
    U states=2,peak=1;
    W arcs=0;
    // Sort transitions of the actual retained paths. Count all words
    // admitted by the resulting diagram to detect invented combinations.
    vector<Transition> edges;
    edges.reserve(n-omit.n);
    auto block=[&](U from,U pos,U to) {
      edges.clear();
      auto& code=diagram.v[1u<<pos];
      auto &a=residual[from].ranks,&b=residual[to].ranks;
      for(U i=0;i<n;++i) if(!lost[i]) edges.push_back({a[i],id(code,i),b[i]});
      sort(edges.begin(),edges.end());
      edges.erase(unique(edges.begin(),edges.end()),edges.end());
      arcs+=edges.size();
    };
    auto arm=[&](const string& order,U& mask) {
      vector<U> ways(1,1);
      each(order,[&](U m,U j,U next) {
        mask=next;
        block(m,j,next);
        vector<U> counts(p.width);
        U used=0;
        U a=none,b=none;
        for(auto& e:edges) {
          require(e.from!=a || e.letter!=b,"nondeterministic arm");
          a=e.from;b=e.letter;
          require(a<ways.size() && ways[a] && e.to<counts.size(),"unreachable state");
          if(!counts[e.to]) ++used;
          counts[e.to]+=ways[a];
        }
        states+=used;
        peak=max(peak,used);
        ways=std::move(counts);
      });
      return ways;
    };
    U x=0,y=0;
    auto left=arm(p.left,x),right=arm(p.right,y);
    require((x|y|(1u<<p.center))==full && !(x&y),"cut overlap");
    block(x,p.center,y);
    W paths=0;
    for(auto& e:edges) paths+=W(left.at(e.from))*right.at(e.to);
    require(paths==n-omit.n,"spurious word");
    string order=p.left+"|"+to_string(p.center)+"|"+string(p.right.rbegin(),p.right.rend());
    fragments::csv(cout,f,pop,d==5?"word":"basis",percent,all.n,all.known,all.kept,all.confirmed,all.work,
                   p.width,p.previous,p.loss,order,peak,states,arcs,paths,omit.n,omit.known,omit.kept,omit.confirmed,
                   omit.work,reference==none?0:1,reference==none?0:int(lost[reference]));
    cout.flush();
  }
};

void process(string f,string pop) {
  auto seed=fragments::trials(f);
  auto data=fragments::observed(f,pop);
  if(pop=="lag") {
    auto words=fragments::recorded_keys(f);
    require(words.size()==data.size(),"record mismatch");
    for(auto& trial:seed) {
      auto v=key(trial);
      auto where=lower_bound(words.begin(),words.end(),v);
      if(where!=words.end() && *where==v) {
        auto& t=data[where-words.begin()];
        require(t.path==trial.path && !t.probe,"lag/physical mismatch");
        t=trial;
      } else require(!trial.alive,"lost supported trial");
    }
  }
  U ref=none;
  if(f=="A") {
    for(U i=0;i<data.size();++i) if(data[i].path==seed[817249].path) ref=i;
    require(ref!=none && data[ref].alive && !data[ref].capped,"missing ship");
  }
  for(U d:{5u,7u}) {
    auto start=omp_get_wtime();
    Graph g(data,d,ref);
    for(U pct:{0u,1u,10u,50u}) g.test(f,pop,pct);
    cerr<<f<<' '<<pop<<' '<<d<<" in "<<(omp_get_wtime()-start)<<"s\n";
  }
}
}
int main(int argc,char** argv) {
  require(argc>=2,"thin kept [all lag]");
  cout<<"family,population,kind,drop,n,probed,kept,confirmed,work,width,previous,union_bound,order,"
        "peak,states,arcs,paths,lost,lost_probed,lost_kept,lost_confirmed,lost_work,reference,lost_reference\n";
  for(int i=1;i<argc;++i) for(string f:{"A","B"}) process(f,argv[i]);
}
