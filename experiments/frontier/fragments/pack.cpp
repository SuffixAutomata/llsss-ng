// Count the shared prefixes of adaptive binary encodings of recorded
// strings. The only sets ever processed are nonempty parts of the input.
// In particular, we never test an answer absent from such a part.
#include "support.hpp"

using namespace fragments;
using namespace fragments::band;
namespace {
enum Mode: U { row, lexical, back, gate, gate8, ports, frame, lever, local, first8, spine, sweep };
constexpr array name{"rows","lex","reverse","broken","near","end_first","loop_first",
                     "loop_score","score","score8","core","phase"};
constexpr U bottom=19,unassigned=UINT32_MAX;
constexpr U bit(U j){return 1u<<j;}
constexpr U endmask=bit(24)-bit(bottom);
constexpr U phase3=bit(3)+bit(11);
constexpr U phase_mask=phase3+endmask;
constexpr U everything=bit(24)-1;
constexpr U first_period=bit(8)-1;

struct Order {
  const Circuit& q;
  Mode mode;
  U occupied(const State& s)const{
    U rows=0;
    for(U i=0;i<24;++i)if(s.unknown[i])rows|=bit(i);
    return rows;
  }
  U max_pressure(const State& s,U rows)const{
    int best=-1;
    U pick=unassigned;
    for(U m=rows;m;m&=m-1){
      U j=countr_zero(m);
      for(U z=s.unknown[j];z;z&=z-1){
        U id=j*10+countr_zero(z);
        int v=s.score(id,q);
        if(v>best){best=v;pick=id;}
      }
    }
    require(pick<cells,"no free cell in chosen rows");
    return pick;
  }
  U defect(const State& s,U first)const{
    U stop=mode==gate8?min(equations,(first+8)*11):equations;
    U width=11,clause=0,where=0;
    for(U f=first*11;f<stop;++f){
      U b=q.broken[f][s.code[f]];
      if(b && U(popcount(b))<width){
        width=popcount(b);clause=b;where=f;
        if(width==2)break;
      }
    }
    if(!clause)return first*10+countr_zero(s.unknown[first]);
    require(width>1,"unit literal was not propagated");
    int best=-1;
    U pick=unassigned;
    for(U b=clause;b;b&=b-1){
      U id=q.id[where][countr_zero(b)];
      int v=s.score(id,q);
      if(v>best){best=v;pick=id;}
    }
    return pick;
  }
  U pick(const State& s)const{
    if(mode==back){
      for(int j=23;j>=0;--j)if(s.unknown[j])return j*10+countr_zero(s.unknown[j]);
    }
    U j=0;
    while(j<24 && !s.unknown[j])++j;
    require(j<24,"no free cells");
    if(mode==row)return j*10+countr_zero(s.unknown[j]);
    if(mode==lexical)return j*10+bit_width(s.unknown[j])-1;
    if(mode==gate||mode==gate8)return defect(s,j);
    if(mode==first8)return max_pressure(s,everything&(first_period<<j));
    if(mode==local)return max_pressure(s,everything);
    if(mode==lever)return max_pressure(s,phase_mask);
    U mask=occupied(s);
    require(mask&phase_mask,"feedback set exhausted prematurely");
    if(mode==ports)return max_pressure(s,mask&endmask?endmask:phase3);
    if(mode==frame)return max_pressure(s,mask&phase3?phase3:endmask);
    // The next phase needs at most one more terminal row. Disclose
    // that row before moving three phases forward around the cycle.
    if(mode==sweep){
      for(U phase:{3,6,1,4,7,2,5,0}){
        U v=mask&((bit(0)+bit(8)+bit(16))<<phase);
        if(v)return max_pressure(s,v);
      }
    }
    // Slice the time interval instead. Each local block begins at
    // the earliest unresolved row. This bounds how far decisions jump.
    require(mode==spine,"unknown order");
    U start=8*(j/8),m=mask&(first_period<<start);
    for(U phase:{3,6,1,4,7,2,5,0})
      if(m&bit(start+phase))return max_pressure(s,bit(start+phase));
    throw runtime_error("empty block");
  }
};

struct Cost {
  W groups=0,paths=0,unary=0,one=0,fixed=0,touched=0,unshared=0;
  W confirmed=0,negative=0,negative_work=0,prior=0;
  void merge(const Cost& b){
    groups+=b.groups;paths+=b.paths;unary+=b.unary;one+=b.one;
    fixed+=b.fixed;touched+=b.touched;unshared+=b.unshared;
    confirmed+=b.confirmed;negative+=b.negative;negative_work+=b.negative_work;
    prior+=b.prior;
  }
};
struct Counter {
  array<Cost,24> scale{};
  U leaves=0,depth=0;
  W total=0;
  void merge(const Counter& b){
    leaves+=b.leaves;depth=max(depth,b.depth);total+=b.total;
    for(U i=0;i<scale.size();++i)scale[i].merge(b.scale[i]);
  }
  void emit(ostream& out,string cohort,string policy,U n,U initial)const{
    Cost sum;
    for(auto& b:scale)sum.merge(b);
    require(n==leaves && sum.groups==n-1+sum.unary && sum.paths==total,
            "nonempty trie counts inconsistent");
    for(U i=0;i<=scale.size();++i){
      bool all=i==scale.size();
      auto& b=all?sum:scale[i];
      if(b.groups==0)continue;
      csv(out,cohort,policy,n,initial,all?0u:bit(i),b.groups,b.paths,b.unary,b.one,
          b.fixed,b.touched,b.unshared,b.confirmed,b.negative,b.negative_work,b.prior,depth);
    }
    out.flush();
    cerr<<cohort<<' '<<policy<<' '<<n<<' '<<sum.groups<<' '<<total<<' '<<sum.touched<<'\n';
  }
};

// Only the first element of a group is needed to check implications.
// On completion all cells are compared to each leaf's unique record.
struct Batch{
  State s;
  array<R,24> seen{};
  U depth=0;
  Batch(const Circuit& q,const Trial& t):s(q,t,0){
    for(U j=0;j<24;++j)seen[j]=t.path[j]&~s.unknown[j];
  }
  void update(const Circuit& q,const Trial& t,U id,Cost& b,U size){
    U first=s.length;
    s.add(id);s.close(q,t);++depth;
    b.fixed+=s.length-first;
    b.unshared+=W(size)*(s.length-first);
    for(U i=first;i<s.length;++i){
      U u=s.queue[i];
      seen[u/10]|=t.path[u/10]&bit(u%10);
      b.touched+=q.degree[u];
    }
  }
};

struct Job {
  span<Trial> records;
  Batch prefix;
  bool covered;  // contains at least one kept probe
};
void group(const Order& o,Counter& count,Batch b,span<Trial> a,bool covered,
           vector<Job>* work){
  for(;;){
    if(!b.s.left()){
      require(a.size()==1 && a[0].path==b.seen,"incomplete description of a recorded path");
      ++count.leaves;
      count.total+=b.depth;count.depth=max(count.depth,b.depth);
      return;
    }
    if(work && a.size()<=8192){
      work->push_back({a,b,covered});return;
    }
    U id=o.pick(b.s);
    require(id<cells && b.s.free(id),"question not free");
    U n=a.size(),j=id/10,mask=bit(id%10);
    auto& p=count.scale[bit_width(n)-1];
    ++p.groups;p.paths+=n;p.confirmed+=covered;p.prior+=id<50;
    auto zero=[&](const Trial& t){return !(t.path[j]&mask);};
    U cut=n==1?zero(a.front()):partition(a.begin(),a.end(),zero)-a.begin();
    if(!cut||cut==n){
      ++p.unary;p.one+=!cut;
      b.update(o.q,a.front(),id,p,n);
      continue;
    }
    auto x=a.first(cut),y=a.subspan(cut);
    auto has_kept=[&](span<Trial> part){
      if(!covered)return false;
      if(any_of(part.begin(),part.end(),[](auto& t){return t.alive;}))return true;
      // Hindsight only. Parent mixed, no kept answers in this part.
      ++p.negative;
      for(auto& t:part)p.negative_work+=t.probe;
      return false;
    };
    Batch both=b;
    both.update(o.q,x.front(),id,p,cut);
    group(o,count,both,x,has_kept(x),work);
    b.update(o.q,y.front(),id,p,n-cut);
    covered=has_kept(y);a=y;
  }
}

void measure(ostream& out,vector<Trial>& a,string cohort,const Circuit& q,Mode m){
  Batch start(q,a.front());
  Order o{q,m};
  Counter count;
  vector<Job> work;
  group(o,count,start,a,cohort=="all",&work);
  vector<Counter> local_counts(omp_get_max_threads());
  #pragma omp parallel for schedule(dynamic,1)
  for(U i=0;i<work.size();++i){
    auto& w=work[i];
    group(o,local_counts[omp_get_thread_num()],w.prefix,w.records,w.covered,nullptr);
  }
  for(auto& b:local_counts)count.merge(b);
  Cost all;
  for(auto& b:count.scale)all.merge(b);
  require(all.unshared==a.size()*start.s.left(),"lost member in group");
  if(cohort=="all"){
    W w=0;
    for(auto& t:a)if(!t.alive)w+=t.probe;
    require(w==all.negative_work,"negative groups do not partition rejected probes");
  }
  count.emit(out,cohort,name[m],a.size(),start.s.length);
}
} // namespace

int main(int argc,char** argv){
  require(argc==4 || argc==5,"usage: pack scratch_dir output_dir A|B [cohort]");
  string root=argv[3];
  auto seed=trialseed(root);Layout layout(even_geo(),24);
  Circuit q(layout,seed,true);
  ofstream out(string(argv[2])+"/"+root+".pack.csv");
  csv(out,"population","policy","records","initial","min_size","questions","independent",
      "unary","unary_live","assignments","contacts","unshared_assignments",
      "with_kept","negative_groups","negative_work","in_lists","max_depth");
  for(string cohort:{"kept","all","lag"}){
    if(argc==5 && cohort!=argv[4])continue;
    auto a=observed(root,cohort);
    for(U i=0;i<name.size();++i)measure(out,a,cohort,q,Mode(i));
  }
  require(bool(out),"writing results failed");
}
