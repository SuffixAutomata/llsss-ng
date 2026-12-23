// Can the saved exclusions be inferred from the current window alone?
#include "domain_graph.hpp"
#include "features.hpp"
#include <omp.h>

namespace {
using namespace repr;
struct Bill {
  Word values=0,first=0,missing=0,extra=0,x0=0,missing0=0,same=0,all=0,inside=0,superset=0,empty=0;
  Word restored=0,spurious=0,work=0,live=0;
  void add(const Bill& x) {
    values+=x.values;first+=x.first;missing+=x.missing;extra+=x.extra;x0+=x.x0;missing0+=x.missing0;
    same+=x.same;all+=x.all;inside+=x.inside;superset+=x.superset;empty+=x.empty;
    restored+=x.restored;spurious+=x.spurious;work+=x.work;live+=x.live;
  }
};
constexpr std::array bases{"fresh","arc","joint","archive","archive_arc","archive_joint"};
struct Totals {
  Word count=0,n=0,edges=0,must=0,upper=0,cyclic=0,residue=0;
  std::array<Bill,bases.size()> bill{};
  void add(const Totals& x) {
    count+=x.count;n+=x.n;edges+=x.edges;must+=x.must;upper+=x.upper;cyclic+=x.cyclic;residue+=x.residue;
    for(U i=0;i<bill.size();++i) bill[i].add(x.bill[i]);
  }
  void print(std::string series,std::string tag,U stride) const {
    for(U j=0;j<bases.size();++j) {
      auto& b=bill[j];
      fragments::csv(std::cout,series,tag,stride,bases[j],count,n,edges,must,cyclic,upper,residue,
        b.values,b.first,b.missing,b.extra,b.missing0,b.x0,b.same,b.all,b.inside,b.superset,b.empty,
        b.restored,b.spurious,b.work,b.live);
    }
  }
};
struct Study:DomainGraph {
  Flags possible,ac,oldac,closed,oldclosed,wanted,retained;
  explicit Study(const Inverter& t):DomainGraph(t) {}
  void run(const Row* t,const predict::Domains5& domains,Totals& sum,
           const Trial* trial=nullptr,const Feature* f=nullptr) {
    build(t,domains);
    ++sum.count;sum.n+=n;sum.edges+=edges.size();

    // Every excluded vertex directly supported by a kept vertex must
    // itself be forbidden. Remaining extra cycles need a feedback set.
    wanted=fresh;
    for(U a=0;a<n;++a) if(!saved[a] && mark[a]) {
      ++sum.must;
      wanted[a]=0;
    }
    possible=wanted;
    for(U i=0;i<n;++i) possible[i]&=!saved[i];
    forward(possible);
    backward(possible);
    if(size(possible,0)) {
      ++sum.cyclic;
      U pivot=0;
      for(U j=1;j<d;++j) if(size(possible,j)<size(possible,pivot)) pivot=j;
      layer(pivot,[&](U a){if(possible[a]) {wanted[a]=0;++sum.upper;}});
    }
    sum.residue+=std::count(possible.begin(),possible.end(),Byte(1));
    forward(wanted);
    require(saved==wanted,"feedback bound failed");

    ac=fresh;oldac=saved;
    backward(ac);backward(oldac);
    joint(ac,closed);joint(oldac,oldclosed);
    if(f) require((size(oldclosed,0)>0)==bool(f->cycles),"disagrees with full closed walk count");
    if(trial && trial->alive && !trial->capped)
      require(size(oldclosed,0),"old joint misses a success");

    const Flags* choices[]={&fresh,&ac,&closed,&saved,&oldac,&oldclosed};
    for(U h=0;h<bases.size();++h) {
      const auto& v=*choices[h];
      auto& b=sum.bill[h];
      U x=0,y=0,m=0;
      for(U j=0;j<d;++j) {
        U prev=x+y;
        layer(j,[&](U i) {
          require(!oldclosed[i] || v[i],"lost earlier witness");
          m+=v[i];x+=v[i] && !saved[i];y+=!v[i] && saved[i];
        });
        b.same+=x+y==prev;
        if(!j) {b.first+=m;b.x0+=x;b.missing0+=y;}
      }
      b.values+=m;b.missing+=y;b.extra+=x;
      b.inside+=!x;b.superset+=!y;b.all+=!x&&!y;
      b.empty+=!m;
      if(!m && trial) {
        b.work+=trial->probe;
        b.live+=trial->alive;
      }
      U r=h%3;
      if(!r) b.restored+=x>0;
      else {
        // At the same consistency level compare with archived restrictions.
        const auto& base=*choices[r+3];
        bool diff=false;
        for(U i=0;i<n;++i) {
          require(!base[i] || v[i],"inconsistent contractions");
          diff|=v[i]!=base[i];
        }
        b.restored+=diff;
        b.spurious+=diff && !size(base,0);
      }
    }
  }
};
void archives(const std::string& folder,const std::string& name) {
  auto files=sources(name);
  auto table=table_for(files.front());
  fragments::Tree tree(folder+"/"+name+".bin");
  require(tree.g==table->g,"wrong series");
  std::vector<U> count(files.size()),stride(files.size());
  for(auto& t:tree.tips) ++count.at(std::countr_zero(t.source));
  for(U i=0;i<count.size();++i)
    stride[i]=std::max(1U,std::bit_ceil(count[i]/(name=="O25"?2000:15000)+1));
  std::vector<std::vector<Totals>> sums(omp_get_max_threads(),std::vector<Totals>(files.size()));
  #pragma omp parallel
  {
    Study test(*table);
    auto& result=sums[omp_get_thread_num()];
    #pragma omp for schedule(dynamic,64)
    for(U i=0;i<tree.tips.size();++i) {
      auto& t=tree.tips[i];
      U j=std::countr_zero(t.source);
      if(mix((Word(j)<<56)|(Word(t.block)<<32)|t.index)&(stride[j]-1)) continue;
      auto w=tree.window(t.id);
      predict::Domains5 data;
      for(U a=0;a<tree.g.slots();++a) data[a]=tree.dom[t.d[a]];
      test.run(w.data()+2*tree.g.p,data,result[j]);
    }
  }
  for(U j=0;j<files.size();++j) {
    Totals total;
    for(auto& s:sums) total.add(s[j]);
    total.print(name,files[j].tag,stride[j]);
  }
}
void probes(const std::string& name) {
  auto table=table_for(sources("E20").front());
  auto input=trials(name);
  auto feats=load<Feature>(scratch(name)+".features");
  Pool pool{load<Row>(scratch(name)+".lists")};
  require(input.size()==feats.size(),"incorrect features");
  std::vector<Totals> sums(omp_get_max_threads());
  #pragma omp parallel
  {
    Study test(*table);
    auto& total=sums[omp_get_thread_num()];
    #pragma omp for schedule(dynamic,1024)
    for(U i=0;i<input.size();++i) {
      predict::Domains5 data;
      for(U j=0;j<5;++j) data[j]=pool[feats[i].ids[j]];
      test.run(input[i].path.data()+24,data,total,&input[i],&feats[i]);
    }
  }
  Totals sum;
  for(auto& x:sums) sum.add(x);
  sum.print(name,"T",1);
}
}
int main(int argc,char** argv) {
  require(argc>2,"residue indexes series...");
  std::cout<<"series,tag,stride,basis,records,fresh_values,edges,mandatory,cyclic_records,additional_upper,cyclic_values,"
    "values,first,missing,extra,missing_first,extra_first,equal_lists,equal_records,inside,superset,empty,"
    "relaxed_records,revived_empty,empty_choices,empty_kept\n";
  for(int j=2;j<argc;++j) {
    auto start=Clock::now();
    std::string f=argv[j];
    if(f=="A" || f=="B") probes(f);
    else archives(argv[1],f);
    std::cerr<<f<<" in "<<seconds(start)<<"s\n";
    std::cout<<std::flush;
  }
}
