// If we forget a whole list, how much support can we rederive from
// the current cut? Compare a physical inverse, the image of the exact
// previous list, and forward saturation from all the physical inverses.
#include "queue.hpp"
#include <omp.h>

namespace {
using namespace repr;
struct Measures {
  Word records=0,lists=0,values=0,first=0,regained=0,regained_first=0;
  Word same=0,exact=0,missing=0,extra=0,empty=0,calls=0,anchor=0;
  Word bits=0,full=0;
  void add(const Measures& s) {
    records+=s.records;lists+=s.lists;values+=s.values;first+=s.first;
    regained+=s.regained;regained_first+=s.regained_first;
    same+=s.same;exact+=s.exact;missing+=s.missing;extra+=s.extra;empty+=s.empty;
    calls+=s.calls;anchor+=s.anchor;bits+=s.bits;full+=s.full;
  }
};
struct Correction {
  U added=0,removed=0,price=0;
  // Zero payload if predictable. Otherwise choose a mask on the
  // superset, or an ordinary length followed by literal values.
  Correction(Rows retained,Rows predicted,U w) {
    U i=0;
    for(auto x:predicted) {
      while(i<retained.size() && retained[i]<x) {++added;++i;}
      if(i<retained.size() && retained[i]==x) ++i;
      else ++removed;
    }
    added+=U(retained.size()-i);
    U raw=w*(1+U(retained.size()));
    if(added) price=raw;
    else if(removed) price=std::min(raw,U(predicted.size()));
  }
  void bill(Measures& x) const {
    x.extra+=removed;x.missing+=added;x.same+=!added&&!removed;
  }
};
constexpr std::array names{"inverse","conditional","fixed","incoming","restart","cheap_fixed"};
using Summary=std::array<Measures,names.size()>;
struct Local {
  const Inverter& rule;
  U w,d,k;
  std::array<List,5> raw,filtered,flow,incoming,restart,cheap;
  explicit Local(const Inverter& r):rule(r),w(r.g.w),d(r.g.slots()),k(r.g.k) {
    require(k<d,"expected isolated wraps");
  }
  bool restrict(const Row* t,U i,Rows from,List& target,Word& calls) const {
    auto count=target.size();
    std::erase_if(target,[&](Row a){
      for(Row b:from) {
        ++calls;
        if(rule.edge(t,i,b,a)) return false;
      }
      return true;
    });
    return count!=target.size();
  }
  void run(const Row* t,const std::array<Rows,5>& exact,Summary& out) {
    for(U i=0;i<d;++i) {
      rule.inverse(t,i,raw[i]);
      require(std::ranges::is_sorted(raw[i]),"bad inverse order");
      filtered[i]=flow[i]=raw[i];
      rule.incoming(t,i,i<k?Rows{}:exact[i-k],incoming[i]);
      rule.incoming(t,i,i<k?Rows{}:Rows(restart[i-k]),restart[i]);
      cheap[i]=restart[i];
      require(std::ranges::is_sorted(incoming[i]) && std::ranges::is_sorted(restart[i]),
              "unexpected chronological order");
    }
    for(U i=0;i<d;++i)
      restrict(t,i,exact[i],filtered[(i+k)%d],out[1].calls);
    bool changed;
    do {
      changed=false;
      for(U j=0,i=0;j<d;++j,i=(i+k)%d)
        changed|=restrict(t,i,flow[i],flow[(i+k)%d],out[2].calls);
    } while(changed);
    do {
      changed=false;
      for(U j=0,i=0;j<d;++j,i=(i+k)%d)
        changed|=restrict(t,i,cheap[i],cheap[(i+k)%d],out[5].calls);
    } while(changed);
    require(cheap==flow,"inconsistent fixed point");
    for(U kind=0;kind<out.size();++kind) {
      auto& m=out[kind];
      bool same=true,empty=false,all=true;
      U extra=none;
      ++m.records;m.lists+=d;
      for(U j=0;j<d;++j) {
        Rows original=exact[j];
        Rows base=raw[j];
        Rows predicted=std::array<Rows,6>{base,filtered[j],flow[j],incoming[j],restart[j],cheap[j]}[kind];
        Correction a(original,base,w),b(original,predicted,w);
        require(!a.added,"invalid inverse subset");
        b.bill(m);
        same&=b.removed+b.added==0;
        empty|=predicted.empty();
        m.values+=original.size();
        m.regained+=predicted.size();
        if(!j) {m.first+=original.size();m.regained_first+=predicted.size();}
        U bits=std::min(a.price,b.price);
        m.bits+=bits;
        m.full+=bool(bits);
        if(kind==1) {
          all&=a.price>b.price;
          extra=std::min(extra,a.price-bits);
        }
      }
      if(kind==1 && all) {
        // At least one unconditional list is needed to break the cycle
        // if all incoming links are used for independent prediction.
        m.bits+=extra;m.anchor+=extra;
      }
      m.exact+=same;
      m.empty+=empty;
    }
  }
};
void analyze(const std::string& name,const std::string& folder) {
  auto files=sources(name);
  auto table=table_for(files.front());
  auto start=Clock::now();
  fragments::Tree tree(folder+"/"+name+".bin");
  require(tree.g==table->g,"bad geometry");
  std::vector<U> count(files.size()),stride(files.size());
  for(auto& tip:tree.tips) ++count.at(std::countr_zero(tip.source));
  for(U j=0;j<count.size();++j)
    stride[j]=std::max(1U,std::bit_ceil(count[j]/(name=="O25"?2000:15000)+1));
  std::vector<std::vector<Summary>> sums(omp_get_max_threads(),std::vector<Summary>(count.size()));
  #pragma omp parallel
  {
    Local test(*table);
    auto& result=sums[omp_get_thread_num()];
    #pragma omp for schedule(dynamic,512)
    for(U i=0;i<tree.tips.size();++i) {
      auto& tip=tree.tips[i];
      U j=std::countr_zero(tip.source);
      if(mix((Word(j)<<56)|(Word(tip.block)<<32)|tip.index)&(stride[j]-1)) continue;
      std::array<Rows,5> actual;
      for(U a=0;a<tree.g.slots();++a) actual[a]=tree.dom[tip.d[a]];
      auto window=tree.window(tip.id);
      test.run(window.data()+2*tree.g.p,actual,result[j]);
    }
  }
  for(U j=0;j<files.size();++j) for(U k=0;k<names.size();++k) {
    Measures m;
    for(auto& s:sums) m.add(s[j][k]);
    std::cout<<name<<','<<files[j].tag<<','<<names[k]
             <<','<<stride[j]<<','<<m.records<<','<<m.lists<<','<<m.values<<','<<m.first<<','
             <<m.regained<<','<<m.regained_first<<','<<m.same<<','<<m.exact<<','<<m.missing
             <<','<<m.extra<<','<<m.empty<<','<<m.calls<<','<<m.bits<<','<<m.anchor<<','<<m.full<<'\n';
  }
  std::cout<<std::flush;
  std::cerr<<name<<" in "<<seconds(start)<<"s\n";
}
}
int main(int argc,char** argv) {
  require(argc>2,"conditional indexes series...");
  std::cout<<"series,tag,basis,stride,records,lists,values,first,predicted,predicted_first,equal_lists,equal_records,"
             "missing,extra,empty,pair_calls,correction_bits,anchor_bits,residual_lists\n";
  for(int j=2;j<argc;++j) analyze(argv[j],argv[1]);
}
