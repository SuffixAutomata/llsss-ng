#pragma once
// All conditional relations of a five-word language. A node is a
// distinct residual for a fixed subset of already assigned variables.
// The catalogue exposes every possible next variable, including those
// a particular decision diagram will never use.
#include "../fragments/diagram.hpp"
#include <numeric>
#include <cmath>

namespace language {
using fragments::U;
using W=std::uint64_t;
using Key=fragments::Key;
using even20::require;
constexpr U full=31, empty=~U(0);
constexpr U bit(U i) {return U(1)<<i;}
using Order=std::array<U,5>;

inline std::vector<Key> read(std::string f,std::string population) {
  if(population=="lag") return fragments::recorded_keys(f);
  auto data=fragments::observed(f,population);
  std::vector<Key> words(data.size());
  for(U i=0;i<data.size();++i) words[i]=fragments::key(data[i]);
  return words;
}

struct Edge {
  U value,child;
  auto operator<=>(const Edge&) const=default;
};
struct State {
  U begin[6];
  U size,contexts;
  U degree(U j) const {return begin[j+1]-begin[j];}
};
struct Layer {
  std::vector<State> states;
  std::vector<Edge> edges;
  std::vector<U> residual;
  std::span<const Edge> links(const State& a,U j) const {
    return {edges.data()+a.begin[j],a.degree(j)};
  }
  U size(U i) const {return states[i].size;}
};

struct Graph {
  const std::vector<Key>& data;
  std::array<Layer,32> layers;
  fragments::Diagram labels;
  explicit Graph(const std::vector<Key>& source) : data(source),labels(5,data.size()) {
    const U n=data.size();
    require(n && n<empty/5,"language size");
    for(U j=0;j<5;++j) labels.column(j,[&](U i){return data[i][j];});
    for(int k=2;k<=5;++k) {
      #pragma omp parallel for schedule(dynamic,1)
      for(U m=1;m<=full;++m) if(std::popcount(m)==k) labels.project(m);
    }
    require(labels.v[full].n==n,"coordinates repeat");
    layers[full].states.push_back({{},1,n});
    layers[full].residual.assign(n,0);
    for(int k=4;k>=0;--k) {
      #pragma omp parallel for schedule(dynamic,1)
      for(U m=0;m<full;++m) if(std::popcount(m)==k) make(m);
    }
    require(layers[0].states.size()==1 && layers[0].states[0].size==n,"root missing");
  }

  void make(U m) {
    auto& out=layers[m];
    const auto& prefix=labels.v[m];
    const auto& rest=labels.v[full^m];
    auto n=data.size();
    std::vector<U> start(prefix.n+1),order(n),suffix(n),head(std::bit_ceil(2*prefix.n),empty);
    auto p=[&](U i){return !m ? 0U : prefix.n==n ? i : prefix.id[i];};
    auto r=[&](U i){return rest.n==n ? i : rest.id[i];};
    for(U i=0;i<n;++i) ++start[p(i)];
    std::partial_sum(start.begin(),start.end(),start.begin());
    for(U i=0;i<n;++i) {
      U x=--start[p(i)];
      order[x]=i;
      suffix[x]=r(i);
    }
    auto& which=out.residual;
    which.resize(n);
    for(U j=0;j<prefix.n;++j) {
      U a=start[j],b=start[j+1];
      require(a<b,"empty prefix in catalogue");
      std::sort(suffix.begin()+a,suffix.begin()+b);
      W hash=b-a;
      for(U q=a;q<b;++q) hash=(hash+suffix[q]+31)*0x9e3779b97f4a7c15ULL;
      U slot=fragments::mix(hash)&(head.size()-1);
      while(head[slot]!=empty) {
        U prev=head[slot];
        if(std::equal(suffix.begin()+a,suffix.begin()+b,
                      suffix.begin()+start[prev],suffix.begin()+start[prev+1])) break;
        slot=(slot+1)&(head.size()-1);
      }
      U id;
      if(head[slot]!=empty) {
        id=which[order[start[head[slot]]]];
        ++out.states[id].contexts;
      } else {
        head[slot]=j;
        id=out.states.size();
        auto& state=out.states.emplace_back();
        state.size=b-a;
        state.contexts=1;
        for(U v=0;v<5;++v) {
          U count=state.begin[v]=out.edges.size();
          if(m&bit(v)) continue;
          const auto& next=layers[m|bit(v)];
          for(U l=a;l<b;++l) {
            U i=order[l];
            out.edges.push_back({data[i][v],next.residual[i]});
          }
          auto begin=out.edges.begin()+count;
          std::sort(begin,out.edges.end());
          out.edges.erase(std::unique(begin,out.edges.end()),out.edges.end());
          U total=0,last=empty;
          for(U i=count;i<out.edges.size();++i) {
            auto& e=out.edges[i];
            require(last!=e.value,"two destinations for one value");
            last=e.value;
            total+=next.size(e.child);
          }
          require(total==state.size,"lost a suffix");
        }
        state.begin[5]=out.edges.size();
      }
      for(U l=a;l<b;++l) which[order[l]]=id;
    }
  }
  void release() {
    labels.v.clear();
    for(auto& layer:layers) std::vector<U>().swap(layer.residual);
  }
};
} // namespace language
