// Query a saved physical trajectory and never advance an alternative.
// The next-row weight leaves out a common factor. Put that factor
// back to obtain an absolute volume for comparing unrelated jobs.
#include "mass_segments.hpp"
#include "disclosed.hpp"
#include "transducer.hpp"

namespace {
using namespace repr;
using namespace repr::disclosed;
using Wide=__uint128_t;
using Bits=std::int32_t;
constexpr U scale=4096;
Bits bits(double x) {return std::lround(scale*x);}
Bits log2q(double x) {
  require(x>0,"requested log of zero volume");
  return bits(std::log2(x));
}
struct Cut {Bits volume=0,rate=0,entropy=0,loss=0,domain=0,lists=0,first=0;};
struct Sum {
  Bits volume=0,rate=0,entropy=0,loss=0,domain=0,lists=0,first=0,last=0;
  void add(Cut v) {
    volume+=v.volume;rate+=v.rate;entropy+=v.entropy;loss+=v.loss;domain+=v.domain;
    lists+=v.lists;first+=v.first;
  }
};
struct Result {
  U id=0,visited=0,stop=0;
  Bits volume=0,rate=0,entropy=0,first=0;
  Sum at8{},at24{};
};
static_assert(sizeof(Result)==92);

// In both geometries p-k=5. Exactly eleven physical rows fit the
// horizon. W(x) concerns the three explicit values at j,0,k only.
// The inactive components account for everything else.
template<class Table> struct Volume {
  const Table& table;
  const int p,k,d,j,w;
  explicit Volume(const Table& c,const fragments::Geo& g)
      :table(c),p(g.p),k(g.k),d(p-k),j(d-k),w(g.w) {
    require(d==5 && (j==1 || j==2) && w<=13,"unexpected volume geometry");
  }
  Cut operator()(const Row* t,const std::array<Rows,5>& a,Row target) const {
    Weights count(table,t,p,k,a[j],a[k]);
    Word nz=std::accumulate(count.prior.begin(),count.prior.end(),Word{});
    Word norm=0,seen=0,earlier=0;
    std::array<Word,5> inverse{};
    inverse[j]=nz;
    double weighted=0;
    for(Row x:a[0]) {
      const auto c=count(x);
      const Word val=c.short_path();
      inverse[0]+=c.inverse;
      // Sum over x of O(x) N0(x), independent of z at H-1.
      earlier+=c.outgoing*c.inverse;
      require(val<=~Word(0)-norm,"volume overflow");
      norm+=val;
      if(val) weighted+=val*std::log2(double(val));
      if(x==target) seen=val;
    }
    require(norm && nz && earlier,"zero mass in active component");
    if(target!=UINT16_MAX) require(seen!=0,"disclosed choice lost");
    auto f=[&](int i,Row z) {return table.inverse(t[d+i-2*p],t[d+i-p],z).count();};
    Wide other=1;
    if(j==2) {
      // The remaining 3c/8 edge 1 -> 4 has its own unary N1.
      other=0;
      for(Row z:a[1]) {
        Word out=0;
        for(Row x:a[4]) out+=table.inverse(t[1-p],z,x).count();
        auto n=f(1,z);
        other+=n*out;inverse[1]+=n;
      }
    } else {
      // At 4c/9 the remaining components are singletons 2 and 3.
      for(int i:{2,3}) {
        Word options=0;
        for(Row z:a[i]) options+=f(i,z);
        other*=options;inverse[i]=options;
      }
    }
    require(other,"empty disconnected component");
    double log=std::log2(double(norm));
    Cut r;
    r.volume=bits(log+std::log2(double(other)));
    r.rate=bits(log-std::log2(double(earlier))-std::log2(double(nz)));
    r.entropy=bits(log-weighted/norm);
    r.loss=seen?bits(log-std::log2(double(seen))):0;
    r.domain=log2q(a[0].size());
    // Two controls. Domain product at the cut, then actual physical
    // volume through p rows before coupling any of the unknowns.
    Wide product=1,first=1;
    for(int i=0;i<d;++i) {
      product*=a[i].size();
      first*=i<k?inverse[i]:a[i].size();
    }
    r.lists=log2q(double(product));
    r.first=log2q(double(first));
    require(r.entropy>=0 && r.entropy<=r.domain && r.rate<=Bits(scale*w),"bad marginal");
    return r;
  }
};
template<U W,class Table> struct Replay {
  using Cycle=rlife::llsss::rows::ProjectedCycle<W>;
  const Cycle& cycle;
  const Volume<Table> price;
  typename Cycle::Payload initial;
  std::array<typename Cycle::State,25> at;
  Replay(const Cycle& op,const Table& table,fragments::Geo g):cycle(op),price(table,g) {}
  void follow(const Tree& tree,U index,const Bound& disclosure,Result& obs) {
    auto& r=tree.tips[index];
    obs.id=r.id;
    std::array<Row,18+24> path{};
    const int p=price.p;
    Row* start=path.data()+2*p;
    tree.past(r.id,path.data(),2*p);
    for(U i=0;i<5;++i) {
      auto xs=tree.dom[r.d[i]];
      initial[i].assign(xs.begin(),xs.end());
    }
    cycle.load(at[0],initial);
    // Omit the last symbol. Compare the disclosed trajectory to all
    // physical choices, before applying its own lexical restriction.
    int steps=std::min(24,std::max(0,int(r.bound)-1));
    Sum sum{};
    Bits previous=0;
    for(int h=0;h<=steps;++h) {
      std::array<Rows,5> a;
      for(int i=0;i<5;++i) a[i]=*at[h].lists[(h+i)%p];
      Row x=h==steps?UINT16_MAX:disclosure[h];
      Row* t=start+h;
      auto row=price(t,a,x);
      if(!h) {
        obs.volume=row.volume;obs.rate=row.rate;obs.entropy=row.entropy;obs.first=row.first;
      } else {
        // Each continuing physical tuple trims to one already counted
        // at its parent. At most 2^w last symbols can be appended.
        require(row.volume-previous<=Bits(price.w*scale+2),"impossible physical growth");
      }
      sum.last=row.volume;
      if(h==8) obs.at8=sum;
      if(h==steps) {obs.at24=sum;break;}
      require(cycle.table.evolve(t[-2*p],t[-p],x)==t[-5],"invalid archive path");
      if(!cycle.extend(t,h%p,SIZE_MAX,at[h],at[h+1],x)) {
        obs.stop=1;obs.at24=sum;break;
      }
      previous=row.volume-row.loss;
      sum.add(row);
      ++obs.visited;
    }
  }
};

template<U W,class Table> void run(const std::string& f,const std::string& dir,U stride) {
  using namespace rlife::llsss;
  Tree tree(dir+"/"+f+".bin");
  const auto g=tree.g;
  const rows::Order order(Geometry::parse(std::to_string(g.k)+"c"+std::to_string(g.p)+"-f2b"));
  using Cycle=typename Replay<W,Table>::Cycle;
  auto cycle=std::make_unique<Cycle>(order,RuleTable::parse("B36/S245"),EdgeMode(g.mirror),
                                    g.w,false,rows::LowerJoin::Scaled);
  const auto& base=cycle->table;
  Table table=[&]{
    if constexpr(W==16) return Table(base);
    else return Table(base,g);
  }();
  // Compare counts with both physical row DP and the projected inverse,
  // including positive and impossible targets.
  InverseCount check(g);
  U tested=0,nonzero=0;
  for(Word j=1;j<=32768;++j) {
    U a=mix(3*j)%(1<<g.w),b=mix(3*j+1)%(1<<g.w),c=mix(3*j+2)%(1<<g.w);
    U y=base.evolve(a,b,c);
    if(j%2 || y>=(1u<<g.w)) y=c;
    auto n=table.inverse(a,b,y).count();
    require(n==check.count(a,b,y) && n==base.inverse(a,b,y).count(),"row count mismatch");
    nonzero+=n!=0;++tested;
  }
  auto bound=attach(tree,f);
  std::vector<U> first;
  for(U i=0;i<tree.tips.size();++i)
    if(!i || tree.tips[i].id!=tree.tips[i-1].id) first.push_back(i);
  std::vector<Result> result((first.size()+stride-1)/stride);
  auto start=Clock::now();
  #pragma omp parallel
  {
    Replay<W,Table> replay(*cycle,table,g);
    #pragma omp for schedule(dynamic,512)
    for(U i=0;i<result.size();++i) {
      auto j=first[i*stride];
      replay.follow(tree,j,bound[j],result[i]);
    }
  }
  Word visits=0,shorter=0,errors=0,vol=0;
  for(auto& x:result) {
    visits+=x.visited;shorter+=x.visited<24;errors+=x.stop;vol+=x.volume;
  }
  std::cerr<<f<<" in "<<seconds(start)<<" s for "<<result.size()<<" records\n";
  if(stride==1) save(scratch(f)+".volume",result);
  fragments::csv(std::cout,f,stride,result.size(),visits,shorter,errors,scale,vol,tested,nonzero);
  std::cout<<std::flush;
}
}
int main(int argc,char** argv) {
  require(argc>3,"expected index directory stride series...");
  U stride=std::stoul(argv[2]);
  require(stride && stride<=65536,"bad stride");
  std::cout<<"series,stride,records,steps,shorter,stopped,scale,volumes,tested,nonzero\n";
  for(int i=3;i<argc;++i) {
    std::string f=argv[i];
    if(f=="E20") run<16,Counts10>(f,argv[1],stride);
    else if(f=="O21") run<32,OddCounts<32>>(f,argv[1],stride);
    else if(f=="O25") run<128,OddCounts<128>>(f,argv[1],stride);
    else throw std::invalid_argument("unknown archive");
  }
}
