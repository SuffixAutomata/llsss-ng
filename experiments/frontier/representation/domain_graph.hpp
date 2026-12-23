#pragma once
// The finite graph of supports at ONE cut. Nodes are (slot,row).
// The dense arrays have the same indexing at every stage. Induced
// subgraphs keep the old indices, including when a layer empties.
#include "predictive.hpp"
namespace repr {
using Flags=std::vector<Byte>;
struct DomainGraph {
  const Inverter& table;
  predict::Block op;
  U d,k,n;
  U start[6];
  std::vector<U> index,edges;
  Flags fresh,saved,mark;
  std::vector<Word> reach,back;
  explicit DomainGraph(const Inverter& t):table(t),op(t),d(t.g.slots()),k(t.g.k) {}
  U next(U j) const {return (j+k)%d;}
  U prior(U j) const {return (j+d-k)%d;}
  U size(const Flags& x,U j) const {
    return std::count(x.begin()+start[j],x.begin()+start[j+1],Byte(1));
  }
  template<class Fn> void layer(U j,Fn f) const {
    for(U i=start[j];i<start[j+1];++i) f(i);
  }
  template<class Fn> void arc(U x,Fn f) const {
    for(U i=index[x];i<index[x+1];++i) f(edges[i]);
  }
  void build(const Row* t,const predict::Domains5& domains) {
    op.closure(t);
    n=0;start[0]=0;
    saved.clear();
    for(U j=0;j<d;++j) {
      auto list=domains[j];
      U i=0;
      for(Row y:op.guess[j]) {
        bool match=i<list.size() && y==list[i];
        saved.push_back(match);
        i+=match;
      }
      require(i==list.size(),"old domain is not in the forward closure");
      start[j+1]=n+=op.guess[j].size();
    }
    edges.clear();index.clear();
    for(U j=0;j<d;++j) {
      auto& dest=op.guess[next(j)];
      for(Row x:op.guess[j]) {
        index.push_back(edges.size());
        for(U a=0;a<dest.size();++a)
          if(table.edge(t,j,x,dest[a])) edges.push_back(start[next(j)]+a);
      }
    }
    index.push_back(edges.size());
    fresh.assign(n,1);
    mark.assign(n,0);
    for(U i=0;i<n;++i)
      if(saved[i]) arc(i,[&](U y){mark[y]=1;});
    for(U i=0;i<n;++i)
      require(!saved[i] || mark[i],"archived list is missing incoming support");
  }
  // Greatest induced subgraph with a predecessor for every vertex.
  void forward(Flags& s) {
    mark.resize(n);
    U same=0;
    for(U j=0;same<d;j=next(j)) {
      U to=next(j);
      layer(to,[&](U a){mark[a]=0;});
      layer(j,[&](U a){if(s[a]) arc(a,[&](U b){mark[b]=1;});});
      ++same;
      layer(to,[&](U a){if(s[a] && !mark[a]) {s[a]=0;same=0;}});
    }
  }
  // Given forward support, removing vertices without a remaining
  // successor preserves the incoming support of every survivor.
  void backward(Flags& s) const {
    U same=0;
    for(U j=0;same<d;j=prior(j)) {
      ++same;
      layer(j,[&](U a){
        if(!s[a]) return;
        for(U r=index[a];r<index[a+1];++r) if(s[edges[r]]) return;
        s[a]=0;same=0;
      });
    }
  }
  // Which vertices occur on at least one closed assignment of length d?
  // Propagate a different bit for each selected pivot value and require
  // arrival from and return to the same pivot. Repeat in groups of 64.
  void joint(const Flags& s,Flags& yes) {
    U pivot=0,width=size(s,0);
    for(U j=1;j<d;++j)
      if(auto m=size(s,j);m<width) {width=m;pivot=j;}
    yes.assign(n,0);
    if(!width) return;
    for(U first=start[pivot];first<start[pivot+1];) {
      reach.assign(n,0);back.assign(n,0);
      U active=0;
      for(;first<start[pivot+1] && active<64;++first)
        if(s[first]) reach[first]=back[first]=Word(1)<<active++;
      if(!active) break;
      U f=pivot,r=pivot;
      for(U h=1;h<d;++h) {
        layer(f,[&](U a){
          if(reach[a]) arc(a,[&](U b){if(s[b]) reach[b]|=reach[a];});
        });
        f=next(f);r=prior(r);
        layer(r,[&](U a){
          if(s[a]) arc(a,[&](U b){back[a]|=back[b];});
        });
      }
      for(U i=0;i<n;++i) {
        if(i>=start[pivot] && i<start[pivot+1]) {
          if(reach[i]) arc(i,[&](U b){yes[i]|=bool(back[b]&reach[i]);});
        } else yes[i]|=bool(reach[i]&back[i]);
      }
    }
  }
};
} // namespace repr
