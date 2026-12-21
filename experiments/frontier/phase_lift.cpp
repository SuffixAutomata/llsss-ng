// Independent of the lexical DFS. Lift observed 24-row paths by one
// and two complete periods using only physical row equations.
#include "even20_records.hpp"
#include "rlife/row_projection.hpp"

#include <chrono>
#include <iostream>
#include <unordered_map>

namespace {
using namespace even20;
using namespace rlife::llsss;
using Table=rows::Projection<16>;
using Path=std::array<unsigned,5>;
constexpr int source[]={5,3,6,4,7};
struct Pair { Row w, tag; };
struct Arc {
  Row v,other;
  std::vector<Pair> values;
  unsigned calls=0;
};
struct Input {
  std::vector<Arc> arcs;
  std::vector<Path> ids;

  Input(const Table& table,const Record& seed,const std::vector<Trial>& data) {
    std::unordered_map<Word,unsigned> labels;
    const Window w=seed.window();
    for(auto& trial:data) {
      const auto& x=trial.path;
      auto at=[&](int j){return j<0 ? w[j+16] : x[j];};
      for(int j=0;j<24;++j)
        require(table.evolve(at(j-16),at(j-8),at(j))==at(j-5),"invalid continuation");
      auto& path=ids.emplace_back();
      for(int j=0;j<5;++j) {
        const int s=source[j], t=source[(j+1)%5];
        const Row u=x[s+8],v=x[s+16],target=x[t+16];
        Word key=(Word(u)<<20)|(Word(v)<<10)|target;
        if(s>=5)
          key|=(Word{1}<<50)|(Word(x[s+3])<<40)|(Word(x[s+11])<<30);
        auto [it,inserted]=labels.try_emplace(key,arcs.size());
        path[j]=it->second;
        if(inserted) {
          auto& a=arcs.emplace_back();
          a.v=v;
          if(s<5) {
            a.other=rows::invalid;
            table.enumerate(u,v,target,[&](Row b){a.values.push_back({b,0});});
          } else {
            a.other=x[s+11];
            table.enumerate(x[s+3],x[s+11],target,[&](Row tag){
              table.enumerate(u,v,tag,[&](Row b){a.values.push_back({b,tag});});
            });
          }
          require(a.values.size()<=1024,"duplicate fourth rows");
        }
        ++arcs[path[j]].calls;
      }
    }
  }
};

bool accepts(const Table& table,const Arc& a,unsigned x,Row y) {
  auto [w,tag]=a.values[x];
  return a.other==rows::invalid ? table.direct(a.v,w,y)
                                : table.through(a.v,w,a.other,tag,y);
}

void census(const Input& f,const std::vector<Trial>& data) {
  Word values=0,naive=0,largest=0;
  for(auto& a:f.arcs) {
    values+=a.values.size();
    naive+=a.values.size()*a.calls;
    largest=std::max<Word>(largest,a.values.size());
  }
  Word empty=0,work=0,skipped=0,cost=0,pairs=0;
  std::array<Word,12> histogram{};
  std::unordered_map<Word,unsigned> touched;
  for(unsigned i=0;i<data.size();++i) {
    auto& path=f.ids[i];
    Word cap=0;
    bool bad=false;
    for(int j=0;j<5;++j) {
      const auto a=path[j],b=path[(j+1)%5];
      auto size=f.arcs[a].values.size(),other=f.arcs[b].values.size();
      bad|=!size;
      cap=std::max<Word>(cap,size);
      cost+=size*other;
      if(!touched[(Word(a)<<32)|b]++) pairs+=size*other;
    }
    ++histogram[std::bit_width(cap)];
    work+=data[i].probe;
    if(bad) {
      ++empty;
      skipped+=data[i].probe;
    }
  }
  std::cerr<<"inputs "<<data.size()<<" arcs "<<f.arcs.size()<<" values "<<values<<" of "<<naive
           <<" largest "<<largest<<" empty "<<empty<<" skipped "<<skipped<<" of "<<work
           <<" links "<<touched.size()<<" products "<<pairs<<" of "<<cost<<'\n';
  for(int i=0;i<12;++i) std::cerr<<i<<'='<<histogram[i]<<' ';
  std::cerr<<std::endl;
}

struct Links {
  // Each entry relates the indices of fourth rows in two adjacent
  // domains. The fifth rows of this source are existentially quantified.
  struct Link { unsigned begin,end,offset; };
  std::vector<Pair> pairs;
  std::vector<Link> links;
  std::vector<Path> ids;
  Word products=0;
  explicit Links(const Input& f) {
    std::unordered_map<Word,unsigned> labels;
    for(auto& p:f.ids) {
      auto& path=ids.emplace_back();
      for(int j=0;j<5;++j) {
        const auto i=p[j],k=p[(j+1)%5];
        auto [it,inserted]=labels.try_emplace((Word(i)<<32)|k,links.size());
        path[j]=it->second;
        if(!inserted) continue;
        links.push_back({i,k,static_cast<unsigned>(products)});
        products+=f.arcs[i].values.size()*f.arcs[k].values.size();
        require(products<=~0U,"too many pairs");
      }
    }
  }

  // Once the eager arcs are constructed these endpoint ids are no
  // longer needed. Keep the offset for comparisons with lazy tests.
  void materialize(const Table& table,const Input& f) {
    for(auto& link:links) {
      const auto& a=f.arcs[link.begin];
      const auto& b=f.arcs[link.end];
      link.begin=pairs.size();
      for(Row x=0;x<a.values.size();++x)
        for(Row y=0;y<b.values.size();++y)
          if(accepts(table,a,x,b.values[y].w))
            pairs.push_back({x,y});
      require(pairs.size()<=~0U,"too many edges");
      link.end=pairs.size();
    }
  }
};

// Solve the five-variable cycle at a single parent. Once the value of
// the smallest domain is fixed the rest is a chain. Cache impossible
// suffixes separately for every starting value. Optional cross-parent
// information consists only of exact answers for individual pairs.
template<bool share>
struct Witness {
  const Table& table;
  const Input& f;
  const Links& g;
  std::vector<Word> answer;
  std::array<const Arc*,5> arcs{};
  Path base{};
  Word stamp=0,failed[5][1024]{};
  Word calls=0,fresh=0,hits=0;
  Witness(const Table& t,const Input& input,const Links& links)
      :table(t),f(input),g(links),answer(share?(links.products+31)/32:0) {}

  bool pair(unsigned j,unsigned x,unsigned y) {
    ++calls;
    const auto& b=arcs[(j+1)%5]->values;
    if constexpr(share) {
      const auto z=base[j]+x*b.size()+y;
      Word& bits=answer[z/32];
      unsigned shift=2*(z%32);
      if(unsigned val=(bits>>shift)&3) return val==2;
      ++fresh;
      const bool ok=accepts(table,*arcs[j],x,b[y].w);
      bits|=Word(1+ok)<<shift;
      hits+=ok;
      return ok;
    } else {
      const bool ok=accepts(table,*arcs[j],x,b[y].w);
      ++fresh;
      hits+=ok;
      return ok;
    }
  }

  bool extend(unsigned j,unsigned left,unsigned x,unsigned first) {
    if(failed[j][x]==stamp) return false;
    if(left==1) {
      if(pair(j,x,first)) return true;
    } else {
      const unsigned k=(j+1)%5;
      for(unsigned y=0;y<arcs[k]->values.size();++y) {
        if(failed[k][y]==stamp) continue;
        if(pair(j,x,y) && extend(k,left-1,y,first)) return true;
      }
    }
    failed[j][x]=stamp;
    return false;
  }

  bool solve(unsigned id) {
    unsigned start=0;
    for(unsigned j=0;j<5;++j) {
      arcs[j]=&f.arcs[f.ids[id][j]];
      if constexpr(share) base[j]=g.links[g.ids[id][j]].offset;
      if(arcs[j]->values.size()<arcs[start]->values.size()) start=j;
    }
    for(unsigned x=0;x<arcs[start]->values.size();++x) {
      ++stamp;
      if(extend(start,5,x,x)) return true;
    }
    return false;
  }
};

struct Totals {
  Word count=0,trials=0,confirmed=0,capped=0;
  void record(const Trial& t) {
    ++count;
    trials+=t.probe;
    confirmed+=t.alive&&!t.capped;
    capped+=t.capped;
  }
};

// A contiguous open chain can already fail before the cycle closes.
// Sentinel 6 means even the open length-five chains pass, 7 is a cycle.
int test(const Input& f,const Links& g,unsigned id) {
  std::array<Links::Link,5> links;
  std::array<unsigned,5> sizes;
  for(int j=0;j<5;++j) {
    links[j]=g.links[g.ids[id][j]];
    sizes[j]=f.arcs[f.ids[id][j]].values.size();
    if(!sizes[j]) return 0;
  }
  for(auto& e:links)
    if(e.begin==e.end) return 1;
  Word a[1024],b[1024];
  auto advance=[&](unsigned j,Word* here,Word* next) {
    std::fill_n(next,sizes[(j+1)%5],Word{0});
    Word active=0;
    for(auto i=links[j].begin;i<links[j].end;++i) {
      const auto [x,y]=g.pairs[i];
      next[y]|=here[x];
      active|=here[x];
    }
    return active!=0;
  };

  // Follow all starting values around once in batches of 64. A
  // diagonal bit means the first and final choices of W coincide.
  const unsigned start=std::min_element(sizes.begin(),sizes.end())-sizes.begin();
  for(unsigned offset=0;offset<sizes[start];offset+=64) {
    const auto end=std::min(offset+64,sizes[start]);
    Word *here=a,*next=b;
    std::fill_n(here,sizes[start],Word{0});
    for(unsigned i=offset;i<end;++i) here[i]=Word{1}<<(i-offset);
    unsigned k=0;
    for(;k<5;++k) {
      if(!advance((start+k)%5,here,next)) break;
      std::swap(here,next);
    }
    if(k==5)
      for(unsigned i=offset;i<end;++i)
        if((here[i]>>(i-offset))&1) return 7;
  }

  // Diagnose the shortest failed open chain over all five rotations.
  int fail=6;
  for(unsigned j=0;j<5 && fail>2;++j) {
    Word *here=a,*next=b;
    std::fill_n(here,sizes[j],Word{1});
    for(int k=0;k+1<fail;++k) {
      if(!advance((j+k)%5,here,next)) {
        fail=k+1;
        break;
      }
      std::swap(here,next);
    }
  }
  return fail;
}

using Key=std::array<std::uint32_t,5>;
std::vector<Key> read_parents(const std::string& file) {
  std::ifstream in(file,std::ios::binary|std::ios::ate);
  require(in && in.tellg()>=0 && in.tellg()%sizeof(Key)==0,"invalid parent file");
  std::vector<Key> v(in.tellg()/sizeof(Key));
  in.seekg(0);
  in.read(reinterpret_cast<char*>(v.data()),sizeof(Key)*v.size());
  require(bool(in) && std::is_sorted(v.begin(),v.end()) &&
          std::adjacent_find(v.begin(),v.end())==v.end(),"corrupt parent file");
  return v;
}
Key key(const Trial& t) {
  Key k;
  for(unsigned j=0;j<5;++j) {
    const int s=source[j];
    k[j]=t.path[s] | (unsigned(t.path[s+8])<<10) | (unsigned(t.path[s+16])<<20);
  }
  return k;
}
} // namespace

int main(int argc,char** argv) {
  if(argc!=3 && argc!=4)
    throw std::invalid_argument("phase_lift SEED TRIALS [PARENTS]");
  const Table table(RuleTable::parse("B36/S245"),EdgeMode::Even,10);
  const auto seed=read_seed(argv[1]);
  const auto data=read_trials(argv[2]);
  const auto parents=argc==4 ? read_parents(argv[3]) : std::vector<Key>{};
  using Clock=std::chrono::steady_clock;
  using Seconds=std::chrono::duration<double>;
  const auto begun=Clock::now();
  const Input f(table,seed,data);
  const auto prepared=Clock::now();
  census(f,data);
  const auto start=Clock::now();
  Links g(f);
  const auto indexed=Clock::now();
  g.materialize(table,f);
  std::array<Totals,8> result{};
  std::vector<char> valid(data.size());
  for(unsigned i=0;i<data.size();++i) {
    auto length=test(f,g,i);
    result[length].record(data[i]);
    valid[i]=length==7;
  }
  const auto tested=Clock::now();
  std::cerr<<"setup,"<<seed.block<<','<<seed.index<<','<<f.arcs.size()<<','<<g.links.size()<<','
           <<Seconds(prepared-begun).count()<<','<<Seconds(indexed-start).count()<<'\n';
  auto report=[&](const char* name,Word requests,Word products,Word hits,double sec) {
    std::cerr<<"work,"<<seed.block<<','<<seed.index<<','<<name<<','<<requests<<','
             <<products<<','<<hits<<','<<sec<<'\n';
  };
  report("all",g.products,g.products,g.pairs.size(),Seconds(tested-indexed).count());
  auto compare=[&]<bool share>() {
    const auto begin=Clock::now();
    Witness<share> w(table,f,g);
    for(unsigned i=0;i<data.size();++i)
      require(w.solve(i)==valid[i],"first witness disagrees with full cycle test");
    report(share?"shared":"first",w.calls,w.fresh,w.hits,Seconds(Clock::now()-begin).count());
  };
  compare.template operator()<false>();
  compare.template operator()<true>();
  if(argc==4) {
    for(unsigned i=0;i<data.size();++i)
      require(valid[i]==std::binary_search(parents.begin(),parents.end(),key(data[i])),
              "phase graph disagrees with fixed-parent lift");
    std::cerr<<"verified "<<data.size()<<" fixed-parent tests against "<<parents.size()<<" parents\n";
  }
  std::cout<<"block,index,fail,count,trials,confirmed,capped\n";
  for(int i=0;i<8;++i) {
    const auto& t=result[i];
    std::cout<<seed.block<<','<<seed.index<<','<<i<<','<<t.count<<','<<t.trials<<','
             <<t.confirmed<<','<<t.capped<<'\n';
    require(i==7 || !t.confirmed,"lost an uncapped continuation");
  }
}
