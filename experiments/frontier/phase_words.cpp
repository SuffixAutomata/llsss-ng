// How much of a 24-row family can be represented by short runs of
// physical time phases? Count closed walks with exact integer arithmetic.
#include "cut_graph.hpp"
#include "even20_records.hpp"

#include <iostream>
#include <numeric>

namespace {
using namespace even20;
using cuts::Index;
using cuts::Labels;
constexpr unsigned n=5;

// Each wrapped source determines its entire successor. The remaining
// five sources determine two of three rows of the next source.
constexpr int source[n]={5,3,6,4,7};
Index triple(const Trial& t,unsigned g) {
  const auto j=source[g];
  return t.path[j] | (Index(t.path[j+8])<<10) | (Index(t.path[j+16])<<20);
}
using Symbols=std::array<Labels,n>;

// Vertices represent runs of length k-1. Edges advance one position.
// Special case k=1: glue triples by their determined two-row overlap.
// Parallel arcs then represent different third rows.
struct Layer {
  Labels start,targets;
  void build(const Labels& from,const Labels& to,const Labels& arcs) {
    const Index words=*std::max_element(arcs.begin(),arcs.end())+1;
    start.resize(*std::max_element(from.begin(),from.end())+2);
    Labels a(words,~0U),b(words);
    for(Index i=0; i<from.size(); ++i) {
      auto e=arcs[i];
      if(a[e]==~0U) {
        a[e]=from[i];
        b[e]=to[i];
        ++start[a[e]];
      } else {
        require(a[e]==from[i] && b[e]==to[i],"inconsistent transfer");
      }
    }
    std::partial_sum(start.begin(),start.end(),start.begin());
    require(start.back()==words,"unused word");
    targets.resize(words);
    for(Index i=0;i<words;++i)
      targets[--start[a[i]]]=b[i];
  }
};

void add(Word& a, Word b) {
  require(a<=~Word{0}-b,"count overflow");
  a+=b;
}

Word paths(const std::array<Layer,n>& layers) {
  unsigned root=0;
  std::size_t maximum=0;
  for(unsigned j=0;j<n;++j) {
    if(layers[j].start.size()<layers[root].start.size())
      root=j;
    maximum=std::max(maximum,layers[j].start.size());
  }
  Word total=0;
  std::vector<Word> count(maximum),next(maximum);
  Labels a,b;
  for(Index i=0;i+1<layers[root].start.size();++i) {
    count[i]=1;
    a.push_back(i);
    for(unsigned j=0;j<n;++j) {
      const auto& g=layers[(root+j)%n];
      for(auto u:a) {
        for(Index e=g.start[u];e<g.start[u+1];++e) {
          const Index v=g.targets[e];
          if(!next[v]) b.push_back(v);
          add(next[v],count[u]);
        }
        count[u]=0;
      }
      a.clear();
      a.swap(b);
      count.swap(next);
    }
    add(total,count[i]);
    for(auto u:a)
      count[u]=0;
    a.clear();
  }
  return total;
}

void census(const std::string& tag,const std::vector<Trial>& rows,bool kept) {
  Labels active;
  for(Index i=0;i<rows.size();++i)
    if(!kept || rows[i].alive)
      active.push_back(i);
  if(active.empty()) return;
  const Index size=active.size();
  Symbols last;
  for(unsigned j=0;j<n;++j) {
    cuts::Prefixes pairs(size);
    pairs.append([&](Index i){return triple(rows[active[i]],j)&((1U<<20)-1);});
    last[j]=std::move(pairs.label);
  }
  for(unsigned k=1;k<=n;++k) {
    Symbols next;
    std::array<Layer,n> layers;
    Word vertices=0,arcs=0;
    // Mark all inputs whose k-symbol pieces are each represented by
    // a survivor. This uses hindsight and cannot be used for pruning.
    std::vector<bool> represented(rows.size(),true);
    for(unsigned j=0;j<n;++j) {
      const unsigned b=(j+k-1)%n;
      cuts::Prefixes words(size);
      if(k>1)
        words.append([&](Index i){return last[j][i];});
      words.append([&](Index i){return triple(rows[active[i]],b);});
      layers[j].build(last[j],last[(j+1)%n],words.label);
      vertices+=layers[j].start.size()-1;
      arcs+=words.count;
      next[j]=std::move(words.label);
      if(!kept) {
        std::vector<bool> present(words.count);
        for(Index i=0;i<size;++i)
          if(rows[i].alive) present[next[j][i]]=true;
        for(Index i=0;i<size;++i)
          if(!present[next[j][i]]) represented[i]=false;
      }
    }
    auto count=paths(layers);
    require(count>=size && (k<n || count==size),"lost path or bad cycle");
    Word inside=0,work=0,covered=0;
    for(Index i:active) {
      work+=rows[i].probe;
      if(represented[i]) {
        ++inside;
        covered+=rows[i].probe;
      }
    }
    std::cout<<tag<<','<<(kept?"kept":"all")<<','<<k<<','<<size<<','<<vertices<<','<<arcs
             <<','<<count<<','<<inside<<','<<work<<','<<covered;
    for(auto& g:layers)
      std::cout<<','<<g.targets.size();
    std::cout<<'\n'<<std::flush;
    last=std::move(next);
  }
}
} // namespace

int main(int argc,char** argv) {
  if(argc!=3)
    throw std::invalid_argument("phase_words TRIALS LABEL");
  auto data=read_trials(argv[1]);
  std::cout<<"sample,kind,k,size,vertices,arcs,walks,represented,work,represented_work,"
             "g5,g3,g6,g4,g7\n";
  census(argv[2],data,true);
  census(argv[2],data,false);
}
