// Price storing literal history plus only the bits needed to intersect
// regenerated lists with the original restrictions. Check all known steps
// of every bound independently. This writes no resumable job.
#include "rebuild.hpp"
#include "phase_code.hpp"
#include <omp.h>
namespace {
using namespace repr;
struct Group {
  Word records=0,rows=0,values=0,extra=0,mask=0,empty=0,disjoint=0,cut=0,lost=0,cost=0;
  void add(const Group& x) {
    records+=x.records;rows+=x.rows;values+=x.values;extra+=x.extra;mask+=x.mask;empty+=x.empty;
    disjoint+=x.disjoint;cut+=x.cut;lost+=x.lost;cost+=x.cost;
  }
};
struct Measures {
  Group group[3];
  Word bytes=0,history=0,fallback=0;
  void add(const Measures& x) {
    for(U j=0;j<3;++j) group[j].add(x.group[j]);
    bytes+=x.bytes;history+=x.history;fallback+=x.fallback;
  }
};
template<U W> struct Local {
  Geo g;
  const rlife::llsss::rows::Order& order;
  Rebuild<W> op;
  Chunk b;
  List history;
  Local(const typename Rebuild<W>::Cycle& cycle,const rlife::llsss::rows::Order& o,Geo geo)
      :g(geo),order(o),op(cycle,g) {}
  void apply(DataReader input,Measures& result) {
    b.parse(input,g);
    history.assign(2*g.p+b.height+127,0);
    auto t=history.data()+2*g.p+b.height;
    Word bits=0;
    for(const auto& f:b.frames) {
      auto data=b.values(f);
      auto y=t-f.suffix;
      U n=f.suffix+f.bound;
      std::copy_n(data.begin(),n,y);
      U a=f.bound-bool(f.bound); // The last symbol may be untried.
      for(int i=0;i<int(a);++i) {
        int p=g.p,k=g.k;
        auto value=op.cycle.table.evolve(t[i-2*p],t[i-p],t[i]);
        require(value==t[i+k-p],"inconsistent physical hint");
      }
      PhasePlan plan(order,b.height-f.suffix,f.suffix+a);
      bool valid=plan.equations([&](int j,int i,int m,int r){
        return op.cycle.table.evolve(y[i],y[m],y[r])==y[j];
      });
      U fields=bool(f.bound);
      if(valid) plan.fields([&](int){++fields;});
      else {fields=n;++result.fallback;}
      U header=std::bit_width(b.height-1)+8+1+g.w*fields;
      result.history+=header;

      auto& q=result.group[a>=3*g.p-2*g.k ? 2 : a?1:0];
      ++q.records;q.rows+=a;
      auto start=Clock::now();
      auto at=op.build(t);
      auto end=Clock::now();
      q.cost+=std::chrono::duration_cast<std::chrono::nanoseconds>(end-start).count();
      bool cut=false,lost=false,disjoint=false;
      U size=0;
      for(U j=0;j<g.slots();++j) {
        U len=data[n++];
        auto old=data.subspan(n,len);
        n+=len;
        Rows list=at?Rows(*at->lists[j]):Rows{};
        if(j<a) {
          require(std::ranges::binary_search(old,t[j]),"hint missing from old domain");
          lost|=!std::ranges::binary_search(list,t[j]);
        }
        size+=list.size();
        U common=0,i=0;
        for(auto x:list) {
          while(i<old.size() && old[i]<x) ++i;
          common+=i<old.size() && old[i]==x;
        }
        disjoint|=!common;
        q.extra+=list.size()-common;
        cut|=list.size()!=common;
      }
      require(!lost || a<3*g.p-2*g.k,"excluded verified physical support");
      q.lost+=lost;q.empty+=!at;q.disjoint+=disjoint;q.cut+=cut;q.values+=size;
      // One flag per record. Where needed transmit a single bitmap
      // across the regenerated lists to restore original restrictions.
      q.mask+=cut?size:0;
      bits+=header+1+(cut?size:0);
    }
    result.bytes+=(bits+63)/64*8;
  }
};
template<U W> void run(const std::string& name) {
  auto files=sources(name);
  const auto& g=files[0].g;
  using Cycle=typename Rebuild<W>::Cycle;
  rlife::llsss::rows::Order order(rlife::llsss::Geometry::parse(
      std::to_string(g.k)+"c"+std::to_string(g.p)+"-f2b"));
  auto rule=rlife::llsss::RuleTable::parse(files[0].rule);
  auto edge=rlife::llsss::EdgeMode(g.mirror);
  Cycle standard(order,rule,edge,g.w,false,Join::Standard);
  Cycle scaled(order,rule,edge,g.w,false,Join::Scaled);
  Cycle delayed(order,rule,edge,g.w,false,Join::Delayed);
  for(auto& src:files) {
    auto time=Clock::now();
    Stored data(src);
    for(auto ptr:{&standard,&scaled,&delayed}) {
      std::vector<Measures> sums(omp_get_max_threads());
      #pragma omp parallel
      {
        Local<W> local(*ptr,order,g);
        auto& row=sums[omp_get_thread_num()];
        #pragma omp for schedule(dynamic,16)
        for(U i=0;i<data.blocks.size();++i) local.apply(data.blocks[i],row);
      }
      Measures result;
      for(auto& s:sums) result.add(s);
      for(U j=0;j<3;++j) {
        auto& x=result.group[j];
        fragments::csv(std::cout,name,src.tag,ptr==&standard?"standard":ptr==&scaled?"scaled":"delayed",
           std::array{"none","short","long"}[j],x.records,x.rows,x.values,x.extra,x.cut,x.mask,
           x.empty,x.disjoint,x.lost,x.cost,result.history,result.fallback,data.file.size()-data.payload+result.bytes);
      }
      std::cout<<std::flush;
    }
    std::cerr<<name<<' '<<src.tag<<" in "<<seconds(time)<<"s\n";
  }
}
}
int main(int argc,char** argv) {
  require(argc>1,"semantic series...");
  std::cout<<"series,tag,mode,hint,records,checked_steps,predicted,extra,cut,mask_bits,empty,disjoint,"
             "lost,build_ns,file_history_bits,fallback,file_estimate\n";
  for(int j=1;j<argc;++j) {
    std::string f=argv[j];
    if(f=="E20") run<16>(f);
    else if(f=="O21") run<32>(f);
    else if(f=="A12") run<64>(f);
    else if(f=="O25") run<128>(f);
    else if(f=="L27") run<256>(f);
    else throw std::runtime_error("unknown series");
  }
}
