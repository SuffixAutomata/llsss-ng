// Equality and rectangle tests on B36/S245 3c/8 even-20 histories.
#include "cut_graph.hpp"
#include "even20_records.hpp"

#include <iostream>
#include <map>
#include <unordered_map>

namespace {
using namespace even20;
using cuts::Index;
using cuts::Labels;

struct Hash {
  template<class T> std::size_t operator()(const T& key) const {
    Word h=1;
    for(auto v : key)
      h=h*0x9e3779b97f4a7c15ULL+v+123;
    return h^(h>>29);
  }
};

struct Tuple {
  Window w;
  std::array<Index,5> factors,domains;
};

void emit(const std::string& part, const std::string& name, unsigned cut, const cuts::Result& r) {
  std::cout<<part<<','<<name<<','<<cut<<','<<r.edges<<','<<r.left<<','<<r.right<<','
           <<r.internal<<','<<r.core<<','<<r.incompatible<<','<<r.work<<','<<r.internal_work
           <<','<<r.core_work;
  for(auto g : {r.lr,r.rl})
    std::cout<<','<<g.classes<<','<<g.entries<<','<<g.factored<<','<<g.work;
  std::cout<<'\n'<<std::flush;
}

template<class Symbol,class Cost>
void sweep(const std::string& part, const std::string& name, Index count,
           int length, int overlap, Symbol symbol, Cost cost) {
  // At cut i use [0,i+overlap) and [i,length).
  std::vector<Labels> l(length);
  {
    cuts::Prefixes left(count);
    for(int j=0; j<length; ++j) {
      left.append([&](Index i){ return symbol(i,j); });
      if(j>=overlap && j+1<length)
        l[j+1-overlap]=left.label;
    }
    if(left.count!=count) {
      std::cerr<<part<<" "<<name<<" distinct tuples "<<left.count<<" of "<<count
               <<", skipping non-injective split\n";
      return;
    }
  }
  cuts::Prefixes right(count);
  for(int j=length-1; j>0; --j) {
    right.append([&](Index i){return symbol(i,j);});
    if(j+overlap<length)
      emit(part,name,j,cuts::analyze(l[j],right.label,cost));
  }
}

// Symbols are either a vertical column or one physical phase of the
// unrolled band. The former cuts share two columns, the latter none.
template<class At,class Cost>
void physical(const std::string& part, Index n, int length, At at, Cost cost) {
  const std::string rows=std::to_string(length);
  sweep(part,"column"+rows,n,10,2,[&](Index i,int x){
    unsigned col=0;
    for(int j=0; j<length; ++j)
      col=(col<<1)|((at(i,j)>>x)&1);
    return col;
  },cost);
  sweep(part,"phase"+rows,n,8,0,[&](Index i,int t){
    unsigned v=0;
    for(int j=3*t%8; j<length; j+=8)
      v=(v<<10)+at(i,j);
    return v;
  },cost);
}

void queue(const std::string& file) {
  std::map<int,std::vector<Tuple>> cuts;
  std::unordered_map<List,Index,Hash> domains;
  std::unordered_map<std::array<Index,4>,Index,Hash> factors;
  Word donations=0;
  read_queue(file,[&](const Record& r) {
    const auto h=r.path.size();
    require(h>=1874 && h<=1898,"expected 1874-1898");
    if(h!=1874 && h!=1898) {
      ++donations;
      return;
    }
    auto& t=cuts[h].emplace_back();
    t.w=r.window();
    for(int j=0;j<5;++j) {
      t.domains[j]=domains.try_emplace(r.domain[j],domains.size()).first->second;
      // At j the saved list replaces the equation with a known output.
      // For j<3 keep the inputs for the row j+5 that maps back to j.
      const std::array<Index,4> key{t.domains[j],t.w[j+8],
          j<3 ? t.w[j+5] : 1024U,j<3 ? t.w[j+13] : 1024U};
      t.factors[j]=factors.try_emplace(key,factors.size()).first->second;
    }
  });
  require(cuts[1874].size()==797426 && cuts[1898].size()==1185275 && donations==1816,
          "unexpected populations");
  domains.clear();
  factors.clear();
  auto unit=[](Index){return 1;};
  for(auto& [h,data] : cuts) {
    const std::string part=std::to_string(h);
    const Index n=data.size();
    sweep(part,"rows",n,16,0,[&](Index i,int j){return data[i].w[j];},unit);
    sweep(part,"lists",n,5,0,[&](Index i,int j){return data[i].domains[j];},unit);
    // All nontrivial bipartitions of the five group signatures.
    std::vector<Labels> ids(31);
    for(unsigned mask=1;mask<=31;++mask) {
      cuts::Prefixes group(n);
      for(unsigned j=0;j<5;++j)
        if((mask>>j)&1)
          group.append([&](Index i){return data[i].factors[j];});
      if(mask==31) {
        require(group.count==n,"repeated full factor tuple");
      } else {
        ids[mask]=std::move(group.label);
      }
    }
    for(unsigned mask=1;mask<=30;++mask)
      if(std::popcount(mask)<=2)
        emit(part,"groups",mask,cuts::analyze(ids[mask],ids[31-mask],unit));
    ids.clear();
    physical(part,n,16,[&](Index i,int j){return data[i].w[j];},unit);
  }
}

void family(const std::string& file, const std::string& tag) {
  auto data=read_trials(file);
  for(bool kept : {false,true}) {
    if(kept)
      std::erase_if(data,[](const Trial& t){return !t.alive;});
    if(data.empty())
      break;
    const std::string part=tag+(kept?"-kept":"-all");
    auto probe=[&](Index i){return data[i].probe;};
    for(int n : {24,16})
      physical(part,data.size(),n,[&](Index i,int j){return data[i].path[24-n+j];},probe);
  }
}
} // namespace

int main(int argc,char** argv) {
  if(argc!=2 && argc!=3)
    throw std::invalid_argument("late_queue CHECKPOINT or late_queue TRIALS LABEL");
  std::cout<<"sample,kind,cut,edges,left,right,internal,core,packing,work,internal_work,core_work,"
              "lr_classes,lr_entries,lr_factored,lr_work,rl_classes,rl_entries,rl_factored,rl_work\n";
  if(argc==2)
    queue(argv[1]);
  else
    family(argv[1],argv[2]);
}
