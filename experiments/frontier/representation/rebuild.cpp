// Test conditional reconstruction against saved domain data. A replay
// covers only rows already written in a checkpoint or trial record.
#include "rebuild.hpp"
#include "features.hpp"
#include <omp.h>

namespace {
using namespace repr;
using Domains5=std::array<Rows,5>;
struct Measures {
  Word n=0,empty=0,equal=0,subset=0,superset=0,larger0=0,smaller0=0;
  Word all=0,removed=0,extra=0,first=0,removed0=0,extra0=0,identical=0;
  Word empty_cost=0,empty_caps=0,live=0;
  void add(const Measures& x) {
    n+=x.n;empty+=x.empty;equal+=x.equal;subset+=x.subset;superset+=x.superset;
    larger0+=x.larger0;smaller0+=x.smaller0;all+=x.all;removed+=x.removed;extra+=x.extra;
    first+=x.first;removed0+=x.removed0;extra0+=x.extra0;identical+=x.identical;
    empty_cost+=x.empty_cost;empty_caps+=x.empty_caps;live+=x.live;
  }
  template<U W> void compare(Rebuild<W>& op,const Row* y,const Domains5& exact,const Trial* trial=nullptr) {
    auto s=op.build(y);
    ++n;empty+=!s;
    U plus=0,minus=0;
    for(int j=0;j<op.d;++j) {
      auto old=exact[j];
      Rows now=s?Rows(*s->lists[j]):Rows{};
      U common=0,i=0;
      for(auto x:now) {
        while(i<old.size() && old[i]<x) ++i;
        common+=i<old.size() && old[i]==x;
      }
      all+=old.size();
      plus+=now.size()-common;minus+=old.size()-common;
      identical+=common==old.size() && common==now.size();
      if(!j) {
        first+=old.size();
        removed0+=minus;extra0+=plus;
        larger0+=plus>0;smaller0+=minus>0;
      }
    }
    equal+=!minus&&!plus;subset+=!plus;superset+=!minus;
    extra+=plus;removed+=minus;
    if(trial) {
      if(!s) {empty_cost+=trial->probe;empty_caps+=trial->capped;}
      if(trial->alive && !trial->capped) live+=!s;
    }
  }
  void print(const Source& src,std::string mode,U stride) const {
    fragments::csv(std::cout,src.series,src.tag,mode,stride,n,empty,equal,subset,superset,larger0,
                   smaller0,all,removed,extra,first,removed0,extra0,identical,empty_cost,empty_caps,live);
  }
};
template<U W,class Fn> void test(const Source& src,Fn run) {
  auto g=src.g;
  const rlife::llsss::rows::Order order(rlife::llsss::Geometry::parse(
      std::to_string(g.k)+"c"+std::to_string(g.p)+"-f2b"));
  for(auto method:{Join::Standard,Join::Scaled,Join::Delayed}) {
    using Cycle=typename Rebuild<W>::Cycle;
    Cycle cycle(order,rlife::llsss::RuleTable::parse(src.rule),rlife::llsss::EdgeMode(g.mirror),g.w,false,method);
    run(cycle,method==Join::Standard?"standard":method==Join::Scaled?"scaled":"delayed");
  }
}
template<U W> void snapshot(const std::string& folder,const std::string& name,bool full) {
  auto files=sources(name);
  fragments::Tree tree(folder+"/"+name+".bin");
  require(tree.g==files[0].g,"wrong geometry");
  std::vector<U> count(files.size()),stride(files.size());
  for(auto& t:tree.tips) ++count.at(std::countr_zero(t.source));
  for(U i=0;i<count.size();++i)
    stride[i]=full?1:std::bit_ceil(count[i]/(name=="O25"?2000:15000)+1);
  test<W>(files[0],[&](auto& cycle,std::string mode){
    std::vector<std::vector<Measures>> sums(omp_get_max_threads(),std::vector<Measures>(files.size()));
    #pragma omp parallel
    {
      Rebuild<W> op(cycle,tree.g);
      auto& result=sums[omp_get_thread_num()];
      #pragma omp for schedule(dynamic,128)
      for(U i=0;i<tree.tips.size();++i) {
        auto& t=tree.tips[i];
        U j=std::countr_zero(t.source);
        if(mix((Word(j)<<56)|(Word(t.block)<<32)|t.index)&(stride[j]-1)) continue;
        auto w=tree.window(t.id);
        Domains5 data;
        for(U a=0;a<tree.g.slots();++a) data[a]=tree.dom[t.d[a]];
        result[j].compare(op,w.data()+2*tree.g.p,data);
      }
    }
    for(U j=0;j<files.size();++j) {
      Measures r;
      for(auto& s:sums) r.add(s[j]);
      r.print(files[j],mode,stride[j]);
    }
    std::cout<<std::flush;
  });
}
void probes(std::string name,U stride) {
  auto src=sources("E20").front();
  src.series=name;src.tag="T";
  auto input=trials(name);
  auto feats=load<Feature>(scratch(name)+".features");
  Pool pool{load<Row>(scratch(name)+".lists")};
  require(input.size()==feats.size(),"incorrect features");
  test<16>(src,[&](auto& cycle,std::string mode){
    std::vector<Measures> sums(omp_get_max_threads());
    #pragma omp parallel
    {
      Rebuild<16> op(cycle,src.g);
      auto& r=sums[omp_get_thread_num()];
      #pragma omp for schedule(dynamic,2048)
      for(U i=0;i<input.size();++i) {
        if(mix(i)&(stride-1)) continue;
        Domains5 data;
        for(U j=0;j<5;++j) data[j]=pool[feats[i].ids[j]];
        r.compare(op,input[i].path.data()+24,data,&input[i]);
      }
    }
    Measures r;
    for(auto& x:sums) r.add(x);
    r.print(src,mode,stride);
    std::cout<<std::flush;
  });
}
}
int main(int argc,char** argv) {
  require(argc>3,"rebuild index_dir sample|full series...");
  bool full=std::string_view(argv[2])=="full";
  require(full || std::string_view(argv[2])=="sample","expected sample or full");
  std::cout<<"series,tag,mode,stride,records,empty,equal,subset,superset,more_first_records,fewer_first_records,"
    "old,missing,extra,first,missing_first,extra_first,equal_lists,empty_choices,empty_caps,empty_witness\n";
  for(int j=3;j<argc;++j) {
    auto start=Clock::now();
    std::string f=argv[j];
    if(f=="A" || f=="B") probes(f,full?1:128);
    else if(f=="E20") snapshot<16>(argv[1],f,full);
    else if(f=="O21") snapshot<32>(argv[1],f,full);
    else if(f=="A12") snapshot<64>(argv[1],f,full);
    else if(f=="O25") snapshot<128>(argv[1],f,full);
    else if(f=="L27") snapshot<256>(argv[1],f,full);
    else throw std::runtime_error("unknown series");
    std::cerr<<f<<" in "<<seconds(start)<<"s\n";
  }
}
