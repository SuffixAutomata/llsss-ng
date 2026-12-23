// Full-window census. Prefix of the key below means SUFFIX of the path.
// Count all visits and also the certified dead states separately. For
// potential savings count a maximal subtree once, even if it contains
// many other repeats. Short suffix matches are diagnostics only.
#include "tape.hpp"
#include <bit>
#include <omp.h>

namespace {
using namespace repr;
struct Key {
  Word a,b;
  U c, i;
  explicit Key(const Row* t, U node) : a(0),b(0),c(0),i(node) {
    for(int j=0;j<6;++j) a=(a<<10)|t[-1-j];
    for(int j=0;j<6;++j) b=(b<<10)|t[-7-j];
    // Six rows leave four spare bits in each word.
    const Word k=(Word(t[-13])<<30)|(Word(t[-14])<<20)|(Word(t[-15])<<10)|t[-16];
    c=k>>8;
    a|=(k&15)<<60;
    b|=((k>>4)&15)<<60;
  }
  static constexpr Word mask=(Word(1)<<60)-1;
  Word tail() const {return (Word(c)<<8) | ((b>>60)<<4) | (a>>60);}
  U prefix(const Key& other) const {
    if(auto x=(a^other.a)&mask) return (std::countl_zero(x)-4)/10;
    if(auto x=(b^other.b)&mask) return 6+(std::countl_zero(x)-4)/10;
    return 12+(std::countl_zero(tail()^other.tail())-24)/10;
  }
};
bool less_key(const Key& a,const Key& b) {
  if((a.a^b.a)&Key::mask) return (a.a&Key::mask)<(b.a&Key::mask);
  if((a.b^b.b)&Key::mask) return (a.b&Key::mask)<(b.b&Key::mask);
  return a.tail()<b.tail();
}

struct Repeats {
  std::vector<Byte> length;
  explicit Repeats(U n) : length(n) {}
  void pair(U& earlier, U other,U len) {
    if(other==none) return;
    if(earlier==none) {earlier=other; return;}
    if(other<earlier) std::swap(earlier,other);
    length[other]=std::max<Byte>(length[other],len);
  }
  // Consecutive sorted entries with shared prefix l update the minimum
  // index at levels 1..l. At each level all entries except the minimum
  // have an earlier equal prefix in the original chronological stream.
  void visit(std::array<U,17>& prev, U len, U i) {
    for(U j=1;j<=len;++j) pair(prev[j],i,j);
    std::fill(prev.begin()+len+1,prev.end(),i);
  }
};
struct Level {
  Word n=0,cost=0,tried=0,children=0,skipped=0,successes=0,caps=0,matched=0;
  Word dead=0,dead_work=0,leaf=0,leaf_cost=0,unary=0,forks=0;
  Word maxcost=0,lists=0;
  void see(const Tape& t,U i) {
    const auto& v=t.nodes[i];
    ++n; cost+=v.cost; tried+=v.tried; skipped+=v.skip;
    successes+=v.status==Live; caps+=v.status==Capped; matched+=v.bound>0;
    U k=0,m=0;
    t.children(i,[&](U j) {
      const auto& w=t.nodes[j];
      require(w.parent==i && w.depth==v.depth+1,"bad child");
      ++k; m+=w.cost;
    });
    for(auto a:v.dom) lists+=t.pool.data[a];
    require(m+v.tried==v.cost && v.skip+v.tried<=t.pool.data[v.dom[0]],"cost mismatch");
    children+=k; leaf+=k==0;
    if(!k) leaf_cost+=v.cost;
    unary+=k==1; forks+=k>1;
    if(v.failed()) {++dead;dead_work+=v.cost;maxcost=std::max<Word>(maxcost,v.cost);}
  }
};
struct Costs {
  U until=0;
  Word repeated=0,skips=0,work=0;
  void hit(const Node& v,U i) {
    ++repeated;
    if(i>=until) {++skips; work+=v.cost; until=v.next;}
  }
};
void run(std::string family,const std::string& out) {
  Tape t(family);
  const U size=t.nodes.size();
  std::vector<Key> keys;
  keys.reserve(size);
  std::array<Level,40> level{};
  Word all=0,fail=0;
  t.scan([&](U i,const Row* past,const Trial& trial) {
    auto& v=t.nodes[i];
    keys.emplace_back(past,i);
    level[v.depth].see(t,i);
    if(!v.depth) {
      all+=v.cost;
      require(v.cost==trial.probe && (v.status!=Dead)==bool(trial.alive) &&
              (v.status==Capped)==bool(trial.capped),"bad recorded root");
    }
    fail+=v.failed();
  });
  require(t.roots()==t.input.size(),"missing records");
  std::ofstream detail(out+".levels.csv");
  detail<<"depth,visits,subtree_cost,attempts,children,skipped,survive,capped,bound,failed,failed_cost,leaves,leaf_cost,unary,forks,max_failed_cost,list_entries\n";
  for(U j=0;j<40;++j) {
    auto& x=level[j];
    detail<<j<<','<<x.n<<','<<x.cost<<','<<x.tried<<','<<x.children<<','<<x.skipped<<','<<x.successes
          <<','<<x.caps<<','<<x.matched<<','<<x.dead<<','<<x.dead_work<<','<<x.leaf<<','<<x.leaf_cost
          <<','<<x.unary<<','<<x.forks<<','<<x.maxcost<<','<<x.lists<<'\n';
  }
  auto start=Clock::now();
  // Parallel independent sorted runs followed by in-place merges.
  constexpr U pieces=16;
  for(U step=1;step<=pieces;step*=2) {
    #pragma omp parallel for schedule(dynamic)
    for(U i=0;i<pieces;i+=step) {
      auto begin=keys.begin()+Word(size)*i/pieces;
      auto end=keys.begin()+Word(size)*(i+step)/pieces;
      if(step==1) std::sort(begin,end,less_key);
      else std::inplace_merge(begin,keys.begin()+Word(size)*(i+step/2)/pieces,end,less_key);
    }
  }
  std::cerr<<family<<" sorted in "<<seconds(start)<<" s\n";
  Repeats allrep(size),deadrep(size);
  std::array<U,17> prev{},prev_dead{};
  std::vector<Byte> extra(size);
  const Key* last=nullptr;
  U run_begin=0;
  auto exact=[&](U end) {
    if(end-run_begin<2) return;
    auto from=keys.begin()+run_begin, to=keys.begin()+end;
    std::sort(from,to,[&](auto& x,auto& y) {
      if(auto cmp=t.nodes[x.i].dom<=>t.nodes[y.i].dom;cmp!=0) return cmp<0;
      return x.i<y.i;
    });
    U best=none;
    Word depths=0;
    for(auto it=from;it!=to;++it) {
      const auto& v=t.nodes[it->i];
      if(!v.failed()) continue;
      if(best==none || t.nodes[best].dom!=v.dom) {best=it->i; depths=0;}
      else extra[it->i]=1;
      if((depths>>v.depth)&1) extra[it->i]=2;
      depths|=Word(1)<<v.depth;
    }
  };
  U same_dead=16;
  for(U j=0;j<size;++j) {
    const auto& x=keys[j];
    U common=last ? x.prefix(*last) : 0;
    if(common<11) {exact(j);run_begin=j;}
    same_dead=std::min(same_dead,common);
    allrep.visit(prev,common,x.i);
    if(t.nodes[x.i].failed()) {
      deadrep.visit(prev_dead,same_dead,x.i);
      same_dead=16;
    }
    last=&x;
  }
  exact(size);
  std::array<Costs,17> ar{},dr{};
  Costs sd,sh;
  for(U i=0;i<size;++i) {
    auto& v=t.nodes[i];
    for(U j=1;j<=allrep.length[i];++j) ar[j].hit(v,i);
    for(U j=1;j<=deadrep.length[i];++j) dr[j].hit(v,i);
    if(extra[i]) sd.hit(v,i);
    if(extra[i]==2) sh.hit(v,i);
  }
  std::ofstream file(out+".windows.csv");
  file<<"family,key,length,visits,repeated,outermost,covered,all_choices\n";
  auto show=[&](std::string key,U length,Word n,const Costs& c) {
    file<<family<<','<<key<<','<<length<<','<<n<<','<<c.repeated<<','<<c.skips<<','<<c.work<<','<<all<<'\n';
  };
  for(U j=1;j<=16;++j) {show("history",j,size,ar[j]);show("failed",j,fail,dr[j]);}
  show("failed_domains",11,fail,sd);
  show("failed_domains_depth",11,fail,sh);
  std::cerr<<family<<" census in "<<seconds(start)<<" s\n";
}
} // namespace
int main(int argc,char** argv) {
  require(argc==3,"census A|B output_stem");
  run(argv[1],argv[2]);
}
