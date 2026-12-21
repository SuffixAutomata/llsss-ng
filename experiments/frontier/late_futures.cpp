// Can two different histories admit exactly the same physical futures
// for the next 16 rows? Look for a private continuation of each input.
#include "even20_records.hpp"
#include "rlife/row_support.hpp"

#include <iostream>
#include <numeric>

namespace {
using namespace even20;
using namespace rlife::llsss;
using Cycle=rows::ProjectedCycle<16>;
using Table=Cycle::Relation;

// Test literal B36/S245 on ten cells from the mirror to the outer
// edge. Include the first exterior dead column in every equation.
unsigned literal(Row a,Row b,Row c) {
  auto extend=[](unsigned x){return (x<<1)|(x&1);};
  unsigned y=0;
  for(unsigned j=0;j<11;++j) {
    auto total=[&](unsigned x){return std::popcount((extend(x)>>j)&7U);};
    unsigned alive=(b>>j)&1;
    unsigned count=total(a)+total(b)+total(c)-alive;
    if(alive ? count==2 || count==4 || count==5 : count==3 || count==6)
      y|=1U<<j;
  }
  return y;
}

template<class Rule>
bool matches(const Window& past,const Window& move,Rule evolve) {
  for(unsigned j=0;j<8;++j)
    if(evolve(past[j],past[8+j],move[j])!=(j<5?past[j+11]:move[j-5]))
      return false;
  for(unsigned j=0;j<8;++j)
    if(evolve(past[8+j],move[j],move[j+8])!=move[j+3])
      return false;
  return true;
}

struct Future {
  Window past,move;
  unsigned length=0;
};

unsigned verified(const Window& past,const Row* x,unsigned n) {
  auto at=[&](int j){return j<0?past[16+j]:x[j];};
  int j=0;
  while(j<int(n) && literal(at(j-16),at(j-8),at(j))==at(j-5)) ++j;
  return j;
}

// A projected DFS may hit its cap or require support beyond 16 rows.
// The last resort for the short test uses just the physical equations.
// Each successive pair of X choices fixes a separate inverse for the
// appropriate U rows. A fixed first choice makes this an open chain.
bool physical16(const Table& t,Future& f) {
  struct Value {Row row,tag;};
  constexpr int pos[]={3,6,4,7,5};
  const auto& w=f.past;
  auto& x=f.move;
  std::array<std::vector<Value>,5> choices;
  std::array<std::vector<unsigned>,5> failed;
  for(int j=0;j<5;++j) {
    const int s=pos[j];
    if(s<5) {
      t.enumerate(w[s],w[s+8],w[s+11],[&](Row y){choices[j].push_back({y,0});});
    } else {
      t.enumerate(w[s-5],w[s+3],w[s+6],[&](Row tag){
        t.enumerate(w[s],w[s+8],tag,[&](Row y){choices[j].push_back({y,tag});});
      });
    }
    failed[j].resize(choices[j].size());
  }
  auto walk=[&](auto& self,int j,unsigned u,unsigned first)->bool {
    if(failed[j][u]==first+1) return false;
    const int s=pos[j],next=(j+1)%5;
    const auto [row,tag]=choices[j][u];
    x[s]=row;
    if(s>=5) x[s-5]=tag;
    const unsigned end=next?choices[next].size():first+1;
    for(unsigned i=next?0:first;i<end;++i) {
      auto target=choices[next][i].row;
      bool found=false;
      auto inverse=[&](Row v) {
        t.enumerate(w[s+8],row,v,[&](Row c){
          x[s+8]=c;
          if(s>=5) x[s+3]=v;
          found=true;
        });
      };
      if(s<5) inverse(target);
      else t.enumerate(w[s+3],tag,target,inverse);
      if(found && (!next || self(self,next,i,first))) return true;
    }
    failed[j][u]=first+1;
    return false;
  };
  for(unsigned i=0;i<choices[0].size();++i)
    if(walk(walk,0,i,i)) return true;
  return false;
}

// A bound remembers a path only up to the last skipped sibling.
// The last row may even be untried. Check all equations before using
// it. Try to extend shorter examples to the 40-row probe horizon.
struct Finder {
  const rows::Order order{Geometry::parse("3c8-f2b")};
  const RuleTable rule=RuleTable::parse("B36/S245");
  const Cycle cycle{order,rule,EdgeMode::Even,10,false};
  Cycle::Payload input;
  std::array<Cycle::State,41> stack;
  std::array<Row,56> tape;
  Word saved=0,generated=0,trials=0;
  unsigned budget=0;
  unsigned goal=40;

  bool visit(unsigned j,const List& bound,bool same) {
    const unsigned slot=j%8;
    same=same && j<bound.size();
    const auto lo=same?bound[j]:0;
    for(Row x:*stack[j].lists[slot]) {
      if(x<lo) continue;
      if(!budget) return false;
      --budget;
      ++trials;
      if(cycle.extend(tape.data()+16+j,slot,SIZE_MAX,stack[j],stack[j+1],x) &&
          (j+1==goal || visit(j+1,bound,same && x==lo)))
        return true;
    }
    return false;
  }

  Future get(const Record& r) {
    Future f{r.window(),{}};
    require(r.bound.size()<=40,"unexpected probe length");
    f.length=verified(f.past,r.bound.data(),r.bound.size());
    if(f.length>=16) {
      std::copy_n(r.bound.begin(),16,f.move.begin());
      if(f.length>=goal) {
        ++saved;
        return f;
      }
    }
    std::copy(r.domain.begin(),r.domain.end(),input.begin());
    std::copy(f.past.begin(),f.past.end(),tape.begin());
    cycle.load(stack[0],input);
    budget=goal==16?8192:256;
    if(visit(0,r.bound,goal>16)) {
      std::copy_n(tape.begin()+16,16,f.move.begin());
      f.length=verified(f.past,tape.data()+16,goal);
      require(f.length==goal,"invalid continuation");
      ++generated;
    } else if(f.length>=16) ++saved;
    else if(goal==16 && physical16(cycle.table,f)) {
      require(matches(f.past,f.move,literal),"incorrect physical witness");
      f.length=16;
      ++generated;
    }
    return f;
  }
};

// For a proposed continuation X,U every compatible past A,B has
// F(U_i,X_i,B_i) = X_(i+3) for all i. This uses top-bottom symmetry
// of this particular rule. Use just two of the eight conditions as
// an index, then test all 16 equations. Never use the saved domains
// or the lexicographic proof to exclude another compatible past.
struct Index {
  unsigned i=0,j=0;
  std::vector<unsigned> start,ids;
  void build(const std::vector<Future>& data,unsigned a,unsigned b) {
    i=a;
    j=b;
    auto key=[&](const Window& w){return (unsigned(w[8+i])<<10)|w[8+j];};
    start.assign((1U<<20)+1,0);
    ids.resize(data.size());
    for(auto& f:data) ++start[key(f.past)];
    std::partial_sum(start.begin(),start.end(),start.begin());
    for(unsigned k=0;k<data.size();++k) ids[--start[key(data[k].past)]]=k;
  }
};

struct Audit {
  std::array<Index,8> indexes;
  Word probes=0,candidates=0,unique=0,shared=0,others=0,largest=0;
  Word long_private=0,long_total=0;
  std::array<List,8> inverse;
  const std::vector<Future>& data;
  const Table& table;
  using Bits=std::array<Word,16>;
  std::array<std::array<Bits,16>,11> allowed{};
  static unsigned subtotal(unsigned x,unsigned j) {
    return std::popcount((((x<<1)|(x&1))>>j)&7U);
  }

  Audit(const std::vector<Future>& d,const Table& t):data(d),table(t) {
    for(unsigned i=0;i<8;++i)
      indexes[i].build(d,i,(i+3)%8);
    // The unknown B row contributes 0..3 neighbors at each column.
    for(unsigned j=0;j<11;++j)
      for(unsigned mask=0;mask<16;++mask)
        for(unsigned x=0;x<1024;++x)
          if(mask&(1U<<subtotal(x,j))) allowed[j][mask][x/64]|=Word{1}<<(x%64);
  }

  // Validate the two posting lists against an independent literal
  // count over all 1,024 B values. The last column must remain dead.
  void check_filter(const Window& x,unsigned i) const {
    Bits candidate;
    candidate.fill(~Word{0});
    for(unsigned j=0;j<11;++j) {
      const unsigned center=(x[i]>>j)&1;
      const unsigned fixed=subtotal(x[i],j)-center+subtotal(x[i+8],j);
      const unsigned birth=(1U<<3)|(1U<<6);
      const unsigned survival=(1U<<2)|(1U<<4)|(1U<<5);
      unsigned subset=(center?survival:birth)>>fixed;
      if(!((x[i+3]>>j)&1)) subset=~subset;
      for(unsigned k=0;k<16;++k) candidate[k]&=allowed[j][subset&15][k];
    }
    Bits used{};
    for(auto b:inverse[i]) used[b/64]|=Word{1}<<(b%64);
    require(used==candidate,"incomplete or spurious index filter");
  }

  void test(unsigned k,bool crosscheck) {
    const auto& f=data[k];
    if(f.length<16) return;
    auto& x=f.move;
    for(unsigned i=0;i<8;++i) {
      auto& v=inverse[i];
      v.clear();
      table.enumerate(x[i+8],x[i],x[i+3],[&](Row b){v.push_back(b);});
      require(std::ranges::find(v,f.past[8+i])!=v.end(),"source omitted");
    }
    auto weight=[&](const Index& a){return inverse[a.i].size()*inverse[a.j].size();};
    const auto& best=*std::min_element(indexes.begin(),indexes.end(),[&](auto& a,auto& b){
      return weight(a)<weight(b);
    });
    check_filter(x,best.i);
    check_filter(x,best.j);
    Word edges=0;
    bool own=false;
    auto evolve=[&](Row a,Row b,Row c){return table.evolve(a,b,c);};
    for(Row a:inverse[best.i]) {
      for(Row b:inverse[best.j]) {
        ++probes;
        const auto key=(unsigned(a)<<10)|b;
        candidates+=best.start[key+1]-best.start[key];
        for(auto n=best.start[key];n<best.start[key+1];++n) {
          const auto id=best.ids[n];
          if(!matches(data[id].past,x,literal)) continue;
          own|=k==id;
          ++edges;
        }
      }
    }
    require(own,"no source edge");
    if(crosscheck) {
      Word count=0;
      for(auto& g:data)
        if(matches(g.past,x,evolve)) ++count;
      require(count==edges,"wrong index result");
    }
    if(edges==1) ++unique;
    else ++shared;
    if(f.length==40) {
      ++long_total;
      long_private+=edges==1;
    }
    others+=edges-1;
    largest=std::max(largest,edges);
  }
};
} // namespace

int main(int argc,char** argv) {
  if(argc!=3 && argc!=4)
    throw std::invalid_argument("late_futures CHECKPOINT DEPTH [16|40]");
  const auto h=std::stoul(argv[2]);
  require(h==1874 || h==1898,"unexpected depth");
  Finder finder;
  if(argc==4) finder.goal=std::stoul(argv[3]);
  require(finder.goal==16 || finder.goal==40,"unexpected goal");
  std::vector<Future> data;
  read_queue(argv[1],[&](const Record& r) {
    if(r.path.size()==h) data.push_back(finder.get(r));
  });
  require(data.size()==(h==1874?797426:1185275),"unexpected queue");
  std::cerr<<"saved "<<finder.saved<<" generated "<<finder.generated<<" trials "<<finder.trials<<'\n';
  Audit audit(data,finder.cycle.table);
  for(unsigned k=0;k<data.size();++k)
    audit.test(k,k%65537==0);
  require(audit.unique+audit.shared==finder.saved+finder.generated,"wrong total");
  std::cout<<"goal,depth,records,saved,generated,choices,private,shared,other_edges,max_degree,probes,candidates,"
              "through40,private40\n"
           <<finder.goal<<','<<h<<','<<data.size()<<','<<finder.saved<<','<<finder.generated<<','<<finder.trials
           <<','<<audit.unique<<','<<audit.shared<<','<<audit.others<<','<<audit.largest
           <<','<<audit.probes<<','<<audit.candidates<<','<<audit.long_total<<','<<audit.long_private<<'\n';
}
