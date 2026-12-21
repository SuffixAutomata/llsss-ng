// Size of a reduced, layered multi-valued decision diagram for a
// *finite* family of projected continuations. Evaluate all 120 orders.
#include "cut_graph.hpp"
#include "even20_records.hpp"
#include <iostream>
#include <numeric>

namespace {
using namespace even20;
using cuts::Index;
using cuts::Labels;
constexpr Index p=5,full=(1<<p)-1;
constexpr int positions[p]={5,3,6,4,7};
struct Column {
  Labels labels;
  Index size=0;
};
using Views=std::array<Column,full+1>;
struct Cost {
  Word states=0;
  std::array<Word,p> edges{};
};

// A prefix determines a node by its *set* of remaining suffix tuples.
// Once the set of already visited coordinates is fixed, its order is
// irrelevant. Compute the node count and all possible outgoing costs at
// each of the 31 proper subsets, then just sum along a permutation.
Cost cost(const Views& views,Index mask) {
  const auto& [l,left]=views[mask];
  const auto& [r,right]=views[full^mask];
  const Index n=l.size();
  Cost total;
  if(left==n || right==n) {
    // Unique prefixes give singleton suffix sets. Unique suffixes
    // imply disjoint sets belonging to different prefixes.
    total.states=left==n ? right : left;
    for(Index i=0;i<p;++i)
      if(!(mask&(1<<i)))
        total.edges[i]=left==n ? right : views[mask|(1<<i)].size;
    return total;
  }
  Labels start(left+1),suffix(n),example(right);
  for(Index x:l) ++start[x];
  std::partial_sum(start.begin(),start.end(),start.begin());
  for(Index i=0;i<n;++i) {
    suffix[--start[l[i]]]=r[i];
    example[r[i]]=i;
  }
  std::array<Labels,p> seen;
  for(Index i=0;i<p;++i)
    if(!(mask&(1<<i))) seen[i].resize(views[1<<i].size);
  Labels table(std::bit_ceil(2ULL*left),~0U);
  for(Index v=0;v<left;++v) {
    auto a=suffix.begin()+start[v],b=suffix.begin()+start[v+1];
    std::sort(a,b);
    Word h=b-a;
    for(auto j=a;j!=b;++j)
      h=(h+*j+31)*0x9e3779b97f4a7c15ULL;
    auto slot=(h^(h>>32))&(table.size()-1);
    while(table[slot]!=~0U) {
      const auto u=table[slot];
      if(std::equal(a,b,suffix.begin()+start[u],suffix.begin()+start[u+1]))
        break;
      slot=(slot+1)&(table.size()-1);
    }
    if(table[slot]!=~0U)
      continue;
    table[slot]=v;
    ++total.states;
    for(Index i=0;i<p;++i) {
      if(mask&(1<<i)) continue;
      for(auto j=a;j!=b;++j) {
        auto& stamp=seen[i][views[1<<i].labels[example[*j]]];
        if(stamp!=v+1) {
          stamp=v+1;
          ++total.edges[i];
        }
      }
    }
  }
  return total;
}

void analyze(const std::vector<Trial>& data,const std::string& sample,bool pairs) {
  const Index n=data.size();
  Views views;
  views[0]={Labels(n),1};
  for(Index mask=1;mask<=full;++mask) {
    const auto prev=mask&(mask-1);
    const Index bit=std::countr_zero(mask);
    cuts::Prefixes a(n);
    if(prev) {
      a.label=views[prev].labels;
      a.count=views[prev].size;
      a.append([&](Index i){return views[1<<bit].labels[i];});
    } else {
      for(unsigned j=0;j<1U+pairs;++j) {
        auto at=positions[(bit+j)%p];
        a.append([&](Index i) {
          auto& x=data[i].path;
          return x[at] | (Index(x[at+8])<<10) | (Index(x[at+16])<<20);
        });
      }
    }
    views[mask]={std::move(a.label),a.count};
  }
  require(views[full].size==n,"symbols lost a path");
  std::array<Cost,full> costs;
  for(Index mask=0;mask<full;++mask)
    costs[mask]=cost(views,mask);
  std::array<int,p> order{0,1,2,3,4};
  do {
    Index mask=0;
    Word nodes=1,edges=0;
    std::array<Word,p> per{};
    int i=0;
    std::cout<<sample<<','<<(pairs?"pair":"single")<<','<<n<<',';
    for(int k:order) {
      std::cout<<positions[k];
      nodes+=costs[mask].states;
      per[i++]=costs[mask].edges[k];
      edges+=costs[mask].edges[k];
      mask|=1<<k;
    }
    std::cout<<','<<nodes<<','<<edges;
    for(auto e:per) std::cout<<','<<e;
    std::cout<<'\n';
  } while(std::next_permutation(order.begin(),order.end()));
  std::cout.flush();
}
} // namespace

int main(int argc,char** argv) {
  if(argc!=3)
    throw std::invalid_argument("phase_diagram TRIALS LABEL");
  auto data=read_trials(argv[1]);
  std::cout<<"sample,kind,paths,order,nodes,arcs,level0,level1,level2,level3,level4\n";
  for(bool kept:{false,true}) {
    if(kept)
      std::erase_if(data,[](const Trial& t){return !t.alive;});
    if(data.empty()) break;
    for(bool pairs:{false,true})
      analyze(data,argv[2]+std::string(kept?"-kept":"-all"),pairs);
  }
}
