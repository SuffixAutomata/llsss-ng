// Construct the phase graph directly from a fixed two-period window,
// before the row search has enumerated any of its paths. For each arc
// of this graph every witness for the next period becomes a vertex of
// the next graph. The incoming and outgoing contacts of that vertex are
// the old arc's endpoints. Only --save exports the projected paths.
#include "even20_records.hpp"
#include "rlife/row_projection.hpp"
#include <chrono>
#include <iostream>
#include <numeric>
#include <limits>

namespace {
using namespace even20;
using namespace rlife::llsss;
using Table=rows::Projection<16>;
using Id=unsigned;
constexpr int slots[]={5,3,6,4,7};
constexpr Id none=~0U;
constexpr Word max_pairs=5'000'000'000, max_edges=350'000'000, max_nodes=25'000'000;
struct Limit {};
struct Node {
  Id left,right;
  Row a,b,c,d;
  Id arc=none;
  Row first=0;
};
struct Layer {
  std::vector<Node> words;
  std::vector<Id> start,to;
  std::vector<bool> used;
  std::vector<std::vector<Id>> follows;
  Id reference=none;
};
using Cycle=std::array<Layer,5>;

// First discard words without a predecessor or without a successor.
// These cheap passes can also be used if full closure is too expensive.
Word trim(Cycle& c,int defer=-1) {
  std::array<std::vector<char>,5> alive;
  for(int j=0;j<5;++j) alive[j].assign(c[j].words.size(),1);
  bool changed=true;
  while(changed) {
    changed=false;
    for(int j=0;j<5;++j) {
      if(j==defer) continue;
      auto k=(j+1)%5;
      const auto& a=c[j];
      std::vector<char> hit(alive[k].size());
      for(unsigned u=0;u<a.words.size();++u) {
        if(!alive[j][u]) continue;
        bool any=false;
        for(auto e=a.start[u];e<a.start[u+1];++e)
          if(alive[k][a.to[e]]) {
            any=true;
            hit[a.to[e]]=1;
          }
        if(!any) {
          alive[j][u]=0;
          changed=true;
        }
      }
      for(unsigned u=0;u<hit.size();++u) {
        if(!hit[u] && alive[k][u]) {
          alive[k][u]=0;
          changed=true;
        }
      }
    }
  }
  Word total=0;
  for(int j=0;j<5;++j) {
    auto& a=c[j];
    Id p=0;
    for(unsigned u=0;u<a.words.size();++u) {
      auto e=a.start[u];
      a.start[u]=p;
      if(!alive[j][u]) continue;
      for(;e<a.start[u+1];++e)
        if(alive[(j+1)%5][a.to[e]]) a.to[p++]=a.to[e];
    }
    a.start.back()=p;
    a.to.resize(p);
    a.used.resize(p);
    total+=p;
  }
  return total;
}

// A contact between layers consists of equal previous-level words.
// Test existence of one more row across this contact before keeping it.
bool accepts(const Table& table,const Node& a,Row b) {
  return a.c==rows::invalid ? table.direct(a.a,a.b,b) : table.through(a.a,a.b,a.c,a.d,b);
}
void connect(const Table& table, Layer& from,const Layer& to,Word& pairs,Word& edges,Word& candidates) {
  Id n=0;
  for(auto& x:to.words)
    n=std::max(n,x.left+1);
  std::vector<Id> start(n+1),order(to.words.size());
  for(auto& x:to.words) ++start[x.left];
  std::partial_sum(start.begin(),start.end(),start.begin());
  for(Id i=0;i<to.words.size();++i) order[--start[to.words[i].left]]=i;
  for(auto& a:from.words) {
    from.start.push_back(from.to.size());
    if(a.right>=n) continue;
    candidates+=start[a.right+1]-start[a.right];
    if(candidates>max_pairs) throw Limit{};
    const auto* allow=from.follows.empty()?nullptr:&from.follows[a.arc];
    auto remaining=allow?allow->size():0;
    // Target ids are scanned in decreasing order, as are their
    // parent arcs. Skip pairs without a simultaneous parent witness.
    for(Id i=start[a.right];i<start[a.right+1];++i) {
      auto v=order[i];
      if(allow) {
        while(remaining && (*allow)[remaining-1]>to.words[v].arc) --remaining;
        if(!remaining) break;
        if((*allow)[remaining-1]!=to.words[v].arc) continue;
      }
      ++pairs;
      Row b=to.words[v].b;
      if(accepts(table,a,b)) {
        if(++edges>max_edges) throw Limit{};
        from.to.push_back(v);
      }
    }
  }
  from.start.push_back(from.to.size());
  from.follows.clear();
  from.used.resize(from.to.size());
}

// Color reachable vertices by the starting value. A backward sweep
// restricted to those vertices marks exactly the arcs on closed paths.
// Counts saturate, but a nonzero count remains nonzero.
Word cycles(Cycle& cycle) {
  auto root=std::min_element(cycle.begin(),cycle.end(),[](auto& a,auto& b){
    return a.to.size()<b.to.size();
  })-cycle.begin();
  Word total=0;
  std::array<std::vector<Word>,6> count;
  std::array<std::vector<Id>,6> active;
  for(unsigned j=0;j<=5;++j)
    count[j].resize(cycle[(root+j)%5].words.size());
  auto add=[](Word& a,Word b){a+=std::min(b,~Word{0}-a);};
  Word work=0;
  for(Id seed=0;seed<count[0].size();++seed) {
    if(cycle[root].start[seed]==cycle[root].start[seed+1]) continue;
    count[0][seed]=1;
    active[0].push_back(seed);
    for(unsigned j=0;j<5;++j) {
      const auto& a=cycle[(root+j)%5];
      for(Id u:active[j]) {
        work+=a.start[u+1]-a.start[u];
        if(work>2'000'000'000) throw Limit{};
        for(Id e=a.start[u];e<a.start[u+1];++e) {
          const Id v=a.to[e];
          if(count[j+1][v]==0)
            active[j+1].push_back(v);
          add(count[j+1][v],count[j][u]);
        }
      }
    }
    add(total,count[5][seed]);
    for(auto v:active[5])
      if(v!=seed) count[5][v]=0;
    for(int j=4;j>=0;--j) {
      auto& a=cycle[(root+j)%5];
      for(Id u:active[j]) {
        bool hit=false;
        for(Id e=a.start[u];e<a.start[u+1];++e) {
          if(!count[j+1][a.to[e]]) continue;
          a.used[e]=true;
          hit=true;
        }
        if(!hit) count[j][u]=0;
      }
    }
    for(int j=0;j<=5;++j) {
      for(auto u:active[j]) count[j][u]=0;
      active[j].clear();
    }
  }
  return total;
}

struct Reverse {
  std::vector<Id> start,from,edge;
  Reverse(const Layer& a,const Layer& b) : start(b.words.size()+1),from(a.to.size()),edge(a.to.size()) {
    for(auto x:a.to) ++start[x];
    std::partial_sum(start.begin(),start.end(),start.begin());
    for(Id u=0;u<a.words.size();++u) {
      for(auto e=a.start[u];e<a.start[u+1];++e) {
        auto i=--start[a.to[e]];
        from[i]=u;
        edge[i]=e;
      }
    }
  }
};

// Work represented by one fixed pivot. Closing with a fixed A leaves a
// path from A back to A, so an arc on any such path can be retained.
struct Part {
  Word paths=0,arcs=0,words=0,contacts=0;
};
struct Sizing {
  struct Cost {
    std::vector<Id> weight;
    std::vector<Word> in,out;
  };
  const Cycle& graph;
  std::array<Cost,5> costs;
  std::vector<std::pair<int,Id>> reset;
  Part current;
  std::vector<Part> parts;
  Word adjacent=0;
  Sizing(const Cycle& c,const Table& table) : graph(c) {
    for(int j=0;j<5;++j) {
      auto& cost=costs[j];
      auto& l=c[j];
      cost.in.resize(l.words.size());
      cost.out.resize(l.words.size());
      cost.weight.resize(l.to.size());
      for(Id u=0;u<l.words.size();++u) {
        const auto& x=l.words[u];
        for(auto i=l.start[u];i<l.start[u+1];++i) {
          Row y=c[(j+1)%5].words[l.to[i]].b;
          auto add=[&](Row){++cost.weight[i];};
          if(x.c==rows::invalid)
            table.enumerate(x.a,x.b,y,add);
          else
            table.enumerate(x.c,x.d,y,[&](Row tag){table.enumerate(x.a,x.b,tag,add);});
          require(cost.weight[i],"empty witness list");
        }
      }
    }
  }
  void visit(int j,Id u,Id arc) {
    j%=5;
    const auto k=(j+1)%5;
    auto v=graph[j].to[arc],w=costs[j].weight[arc];
    current.words+=w;
    ++current.arcs;
    if(!costs[j].out[u]) reset.emplace_back(j,u);
    costs[j].out[u]+=w;
    costs[k].in[v]+=w;
  }
  void end(Word paths) {
    current.paths=paths;
    for(auto [j,u]:reset) {
      auto& a=costs[j];
      require(a.in[u] && a.out[u],"open arc in the pivot subgraph");
      current.contacts+=a.in[u]*a.out[u];
      a.in[u]=a.out[u]=0;
    }
    reset.clear();
    parts.push_back(current);
    current={};
  }
  void report(Id block,int s) {
    Part sum;
    for(auto member : {&Part::paths,&Part::arcs,&Part::words,&Part::contacts}) {
      Word max=0;
      for(auto& p:parts) {
        sum.*member+=p.*member;
        max=std::max(max,p.*member);
      }
      std::cerr<<"size,"<<block<<','<<s<<','<<parts.size()<<','
               <<(member==&Part::paths?"paths":member==&Part::arcs?"arcs":
                  member==&Part::words?"words":"contacts")<<','
               <<sum.*member<<','<<max<<','<<adjacent<<'\n';
    }
    parts.clear();
    adjacent=0;
  }
};

// A lifted vertex is an arc of the preceding graph plus one new row.
// Fix A's old arc a->b. In a walk A->B->C->D->E->A, the old arcs
// of C and D now give c->d and d->e. This identifies all five old
// vertices. Count a parent once regardless of B,E or the new rows.
// Vertices of A with the same old arc are contiguous by construction.
struct Parents {
  Id last=none;
  std::vector<Word> pairs;
  Word joins=0,count=0;
  using Key=std::array<Id,5>;
  bool save=false;
  std::vector<Key> keys,pending;
  void finish() {
    if(save) {
      std::sort(pending.begin(),pending.end());
      auto end=std::unique(pending.begin(),pending.end());
      keys.insert(keys.end(),pending.begin(),end);
      pending.clear();
    }
    std::sort(pairs.begin(),pairs.end());
    count+=std::unique(pairs.begin(),pairs.end())-pairs.begin();
    pairs.clear();
  }
  void begin(Id arc) {
    if(arc==last) return;
    require(last==none || last<arc,"noncontiguous parent ranges");
    finish();
    last=arc;
  }
  void observe(int start,const Node& a,const Node& c,const Node& d) {
    ++joins;
    pairs.push_back((Word{c.arc}<<32)|d.arc);
    if(save) {
      Key k{a.left,a.right,c.left,c.right,d.right};
      std::rotate(k.begin(),k.begin()+(5-start)%5,k.end());
      pending.push_back(k);
    }
  }
};

struct Deferred {
  const Table& table;
  int slot;
  Word products=0;
};

// For a fixed A in A->B->C->D->E->A, count arrivals at C and
// departures at D. Join at C->D, and then mark the two short arms.
// Test the previous-level contact before inspecting any of C's arcs.
Word middle(Cycle& cycle,int rotation=-1,Sizing* sizing=nullptr,Parents* parents=nullptr,
            Deferred* lazy=nullptr) {
  std::array<Word,5> lengths{};
  for(int j=0;j<5;++j) {
    auto& next=cycle[(j+1)%5];
    for(auto u:cycle[j].to)
      lengths[j]+=next.start[u+1]-next.start[u];
  }
  int best=0;
  auto estimate=[&](int i){return lengths[i]+lengths[(i+3)%5];};
  for(int i=1;i<5;++i)
    if(estimate(i)<estimate(best)) best=i;
  if(rotation>=0) best=rotation;
  if(lazy) best=(lazy->slot+3)%5;
  if(estimate(best)>30'000'000'000ULL) throw Limit{};
  auto& a=cycle[best];
  auto& b=cycle[(best+1)%5];
  auto& c=cycle[(best+2)%5];
  auto& d=cycle[(best+3)%5];
  auto& e=cycle[(best+4)%5];
  if(rotation>=0 && !sizing) a.follows.resize(a.to.size());
  const Reverse ea(e,a),de(d,e);
  std::vector<Id> forward(c.words.size()),back(d.words.size()),lc,ld;
  std::vector<char> accept_c(c.words.size()),accept_d(d.words.size());
  Id limit=0;
  for(auto& w:d.words) limit=std::max(limit,w.left+1);
  for(auto& w:c.words) limit=std::max(limit,w.right+1);
  std::vector<Id> seen(limit,none);
  std::vector<Id> head(lazy?limit:0),next(lazy?d.words.size():0);
  Word triangles=0,total=0;
  for(Id x=0;x<a.words.size();++x) {
    if(a.start[x]==a.start[x+1]) continue;
    if(parents) parents->begin(a.words[x].arc);
    const auto before=total;
    for(Id k=a.start[x];k<a.start[x+1];++k) {
      Id y=a.to[k];
      for(Id l=b.start[y];l<b.start[y+1];++l) {
        Id z=b.to[l];
        if(!forward[z]++) lc.push_back(z);
      }
    }
    for(Id k=ea.start[x];k<ea.start[x+1];++k) {
      Id y=ea.from[k];
      for(Id l=de.start[y];l<de.start[y+1];++l) {
        Id z=de.from[l];
        if(!back[z]++) {
          ld.push_back(z);
          auto contact=d.words[z].left;
          if(lazy) {
            next[z]=seen[contact]==x ? head[contact] : none;
            head[contact]=z;
          }
          seen[contact]=x;
        }
      }
    }
    bool hit=false;
    for(Id u:lc) {
      if(seen[c.words[u].right]!=x) continue;
      auto observe=[&](Id v) {
        const Word ways=Word{forward[u]}*back[v];
        require(ways<=~Word{0}-total,"path count overflow");
        total+=ways;
        if(parents) parents->observe(best,a.words[x],c.words[u],d.words[v]);
        accept_c[u]=accept_d[v]=1;
        hit=true;
      };
      if(lazy) {
        // The other four links already establish a common parent
        // witness. Only the contact and the physical test remain.
        for(Id v=head[c.words[u].right];v!=none;v=next[v]) {
          if(++lazy->products>max_pairs) throw Limit{};
          if(accepts(lazy->table,c.words[u],d.words[v].b))
            observe(v);
        }
      } else {
        triangles+=c.start[u+1]-c.start[u];
        if(triangles>20'000'000'000ULL) throw Limit{};
        for(Id k=c.start[u];k<c.start[u+1];++k) {
          const Id v=c.to[k];
          if(!back[v]) continue;
          observe(v);
          c.used[k]=true;
          if(sizing) sizing->visit(best+2,u,k);
        }
      }
    }
    if(hit) {
      for(Id k=a.start[x];k<a.start[x+1];++k) {
        Id y=a.to[k];
        bool found=false;
        for(Id l=b.start[y];l<b.start[y+1];++l)
          if(accept_c[b.to[l]]) {
            a.used[k]=b.used[l]=true;
            if(sizing) {
              found=true;
              sizing->visit(best+1,y,l);
              sizing->adjacent+=Word{sizing->costs[best].weight[k]}*sizing->costs[(best+1)%5].weight[l];
            } else if(rotation>=0) a.follows[k].push_back(l);
          }
        if(found) sizing->visit(best,x,k);
      }
      for(Id k=ea.start[x];k<ea.start[x+1];++k) {
        Id y=ea.from[k];
        bool found=false;
        for(Id l=de.start[y];l<de.start[y+1];++l)
          if(accept_d[de.from[l]]) {
            e.used[ea.edge[k]]=d.used[de.edge[l]]=true;
            if(sizing) {
              found=true;
              sizing->visit(best+3,de.from[l],de.edge[l]);
            }
          }
        if(found) sizing->visit(best+4,y,ea.edge[k]);
      }
      if(sizing) sizing->end(total-before);
    }
    for(Id u:lc) forward[u]=accept_c[u]=0;
    for(Id u:ld) back[u]=accept_d[u]=0;
    lc.clear();
    ld.clear();
  }
  if(parents) parents->finish();
  return total;
}

void compact(Cycle& graph) {
  for(auto& a:graph) {
    Id p=0;
    for(Id u=0;u<a.words.size();++u) {
      auto e=a.start[u];
      a.start[u]=p;
      for(;e<a.start[u+1];++e)
        if(a.used[e]) a.to[p++]=a.to[e];
    }
    a.start.back()=p;
    a.to.resize(p);
    a.to.shrink_to_fit();
    a.used.assign(p,true);
  }
}

void sizes(Cycle& graph,const Table& table,Id block,Word expected) {
  compact(graph);
  Sizing s(graph,table);
  for(int j=0;j<5;++j)
    for(Id u=0;u<graph[j].words.size();++u)
      for(auto e=graph[j].start[u];e<graph[j].start[u+1];++e)
        s.visit(j,u,e);
  s.end(expected);
  s.report(block,-1);
  for(int j=0;j<5;++j) {
    require(middle(graph,j,&s)==expected,"inconsistent partition");
    s.report(block,slots[j]);
  }
}

Cycle initial(const Table& table,const Record& seed,const List& ref) {
  Cycle graph;
  const auto w=seed.window();
  for(int j=0;j<5;++j) {
    int s=slots[j];
    auto& layer=graph[j];
    auto add=[&](Row x,Row tag) {
      if(!ref.empty() && x==ref[s] && (s<5||tag==ref[s-5]))
        layer.reference=layer.words.size();
      layer.words.push_back({0,0,w[s+8],x,s>=5?w[s+3]:rows::invalid,tag,none,x});
    };
    if(s<5) {
      for(Row x:seed.domain[s]) add(x,0);
    } else {
      for(Row tag:seed.domain[s-5])
        table.enumerate(w[s],w[s+8],tag,[&](Row x){add(x,tag);});
    }
  }
  return graph;
}

Cycle lift(const Table& table,Cycle& graph,unsigned depth,const List& ref) {
  Cycle next;
  Word count=0;
  for(int j=0;j<5;++j) {
    const auto& layer=graph[j];
    next[j].follows=std::move(graph[j].follows);
    const auto& target=graph[(j+1)%5];
    for(Id u=0;u<layer.words.size();++u) {
      const auto& x=layer.words[u];
      for(auto e=layer.start[u];e<layer.start[u+1];++e) {
        if(!layer.used[e]) continue;
        Id v=layer.to[e];
        const auto b=target.words[v].b;
        auto add=[&](Row w,Row tag) {
          if(++count>max_nodes) throw Limit{};
          auto i=depth*8+slots[j];
          if(!ref.empty() && u==layer.reference && v==target.reference && w==ref.at(i) &&
             (slots[j]<5 || tag==ref.at(i-5)))
            next[j].reference=next[j].words.size();
          next[j].words.push_back({u,v,x.b,w,x.c==rows::invalid?rows::invalid:x.d,tag,e,x.first});
        };
        if(x.c==rows::invalid)
          table.enumerate(x.a,x.b,b,[&](Row w){add(w,0);});
        else
          table.enumerate(x.c,x.d,b,[&](Row tag){
            table.enumerate(x.a,x.b,tag,[&](Row w){add(w,tag);});
          });
      }
    }
  }
  return next;
}
} // namespace

int main(int argc,char** argv) {
  bool tandem=false,size=false,four=false;
  int defer=-1;
  std::string dump;
  while(argc>1) {
    auto flag=std::string_view(argv[1]);
    if(flag=="--pairs") tandem=true;
    else if(flag=="--size") size=true;
    else if(flag=="--four") four=true;
    else if(flag=="--save" && argc>2) { dump=argv[2]; ++argv; --argc; }
    else if(flag=="--defer" && argc>2) {
      defer=std::ranges::find(slots,std::stoi(argv[2]))-slots;
      require(defer<5,"invalid deferred phase");
      ++argv; --argc;
    } else break;
    ++argv; --argc;
  }
  if((argc!=2 && argc!=3) || (size && (four||defer>=0)) || (!four && !dump.empty()))
    throw std::invalid_argument("phase_graph [--pairs] [--size|--four] [--defer SLOT] [--save FILE] SEED [REFERENCE.rows]");
  const auto seed=read_seed(argv[1]);
  List ref;
  if(argc==3) {
    std::ifstream in(argv[2]);
    std::string s;
    std::getline(in,s);
    for(Row x;in>>x;) ref.push_back(x);
    require(ref.size()>=1898 && std::equal(seed.path.begin(),seed.path.end(),ref.begin()+1898-32),
            "reference window mismatch");
    ref.erase(ref.begin(),ref.begin()+1898-16);
  }
  const Table table(RuleTable::parse("B36/S245"),EdgeMode::Even,10);
  Cycle graph=initial(table,seed,ref);
  std::cout<<"block,index,periods,words,contacts,products,arcs,trimmed,used,cycles,joins,parents,"
              "g5,g3,g6,g4,g7,seconds,defer,delayed_products\n";
  std::array<std::vector<Id>,5> alphabet;
  auto start=std::chrono::steady_clock::now();
  const unsigned limit=four?4:3;
  for(unsigned depth=1;depth<=limit;++depth) {
    Deferred lazy{table,depth==limit?defer:-1};
    Word products=0,arcs=0,n=0,contacts=0;
    for(auto& l:graph) {
      n+=l.words.size();
      require(ref.empty()||l.reference!=none,"missing reference");
    }
    const char* stage="contacts";
    try {
      for(int j=0;j<5;++j) {
        if(lazy.slot==j) {
          graph[j].start.assign(graph[j].words.size()+1,0);
          graph[j].follows.clear();
          continue;
        }
        connect(table,graph[j],graph[(j+1)%5],products,arcs,contacts);
        if(depth>=4)
          std::cerr<<"source "<<slots[j]<<", cumulative "<<contacts<<" contacts "<<products
                   <<" products "<<arcs<<" arcs\n";
      }
      stage="closure";
      auto trimmed=trim(graph,lazy.slot);
      if(depth>=4) std::cerr<<"after trimming "<<trimmed<<" arcs\n";
      Parents parents;
      parents.save=depth==4 && !dump.empty();
      auto paths=middle(graph,-1,nullptr,depth>=2?&parents:nullptr,lazy.slot<0?nullptr:&lazy);
      if(depth<3) {
        auto other=graph;
        for(auto& l:other) std::fill(l.used.begin(),l.used.end(),false);
        require(paths==cycles(other),"different cycle counts");
        for(int j=0;j<5;++j)
          require(graph[j].used==other[j].used,"different cycle edges");
      }
      Word used=0;
      for(auto& l:graph) used+=std::count(l.used.begin(),l.used.end(),true);
      std::cout<<seed.block<<','<<seed.index<<','<<depth<<','<<n<<','<<contacts<<','<<products<<','<<arcs
               <<','<<trimmed<<','<<used<<','<<paths<<','<<parents.joins<<','<<parents.count;
      for(auto& l:graph) std::cout<<','<<l.words.size();
      std::cout<<','<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()
               <<','<<(lazy.slot<0?-1:slots[lazy.slot])<<','<<lazy.products<<'\n'<<std::flush;
      if(!dump.empty() && depth==3)
        for(int j=0;j<5;++j)
          for(auto& w:graph[j].words)
            alphabet[j].push_back(w.first|(Id(w.a)<<10)|(Id(w.b)<<20));
      if(parents.save) {
        auto& v=parents.keys;
        require(v.size()==parents.count,"different projected counts");
        for(auto& path:v)
          for(int j=0;j<5;++j)
            path[j]=alphabet[j].at(path[j]);
        std::sort(v.begin(),v.end());
        require(std::adjacent_find(v.begin(),v.end())==v.end(),"repeated upper path");
        std::ofstream out(dump,std::ios::binary);
        out.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(Parents::Key));
        out.close();
        require(bool(out),"failed to save projected paths");
      }
      if(!paths) {
        require(ref.empty(),"lost reference");
        break;
      }
      if(!ref.empty()) {
        for(int j=0;j<5;++j) {
          auto& a=graph[j];
          auto u=a.reference,v=graph[(j+1)%5].reference;
          if(j==lazy.slot) {
            const auto& y=graph[(j+1)%5].words[v];
            require(a.words[u].right==y.left && accepts(table,a.words[u],y.b),
                    "lost reference on deferred link");
            continue;
          }
          bool found=false;
          for(auto e=a.start[u];e<a.start[u+1];++e)
            if(a.used[e] && a.to[e]==v) found=true;
          require(found,"lost reference edge");
        }
      }
      if(depth==3 && size) {
        stage="sizing";
        sizes(graph,table,seed.block,paths);
        break;
      }
      if(depth==limit) break;
      if(tandem) {
        stage="adjacent pairs";
        compact(graph);
        for(int j=0;j<5;++j) {
          Parents check;
          require(middle(graph,j,nullptr,depth>=2?&check:nullptr)==paths,"inconsistent pivot counts");
          require(check.count==parents.count,"inconsistent parent counts");
        }
      }
      stage="lift";
      graph=lift(table,graph,depth,ref);
    } catch(Limit) {
      std::cerr<<"budget reached during "<<stage<<" at "<<depth<<" periods, "<<n<<" nodes, "
               <<products<<" products, "<<arcs<<" arcs\n";
      return 2;
    }
  }
}
