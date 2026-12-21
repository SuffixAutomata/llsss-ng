#pragma once

// Flatten a finite relation into a bipartite graph. The two projections
// must determine the tuple. Repeated edges must be removed by the caller.
#include <algorithm>
#include <bit>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace cuts {
using Word = std::uint64_t;
using Index = unsigned;
using Labels = std::vector<Index>;

// Intern each (prefix id, new symbol) pair exactly. All ids start at 0.
// A hash collision only costs extra probes.
struct Prefixes {
  struct Entry {
    Word value;
    Index id;
  };
  std::vector<Entry> table;
  Labels label;
  Index count = 1;

  explicit Prefixes(Index n) : table(std::bit_ceil(2ULL*n)), label(n) {}
  template<class Symbol> void append(Symbol symbol) {
    if(count==label.size())
      return;
    for(auto& e : table)
      e.id = 0;
    count=0;
    const auto mask=table.size()-1;
    for(Index i=0; i<label.size(); ++i) {
      const Word x=(Word{label[i]}<<32) | Index(symbol(i));
      Word h=(x^(x>>29))*0x9e3779b97f4a7c15ULL;
      auto j=(h^(h>>32))&mask;
      while(table[j].id && table[j].value!=x)
        j=(j+1)&mask;
      if(!table[j].id)
        table[j]={x,++count};
      label[i]=table[j].id-1;
    }
  }
};

struct Result {
  Word edges=0, left=0, right=0, internal=0, core=0, incompatible=0;
  Word work=0, internal_work=0, core_work=0, fresh_left=0, fresh_right=0;
  struct Grouping {
    Word classes=0, entries=0, factored=0, work=0;
  } lr,rl;
};

// A constructive cover. Combine left endpoints with identical right
// neighborhoods, or apply the same procedure to the transposed graph.
// Within a class with sides a,b store min(a+b,ab) endpoint entries.
template<class Cost>
Result::Grouping group(const Labels& l, const Labels& r, Index count, Cost cost) {
  const Index n=l.size();
  if(n==count)
    return {count,n,0,0};
  std::vector<Index> starts(count+1), neighbors(n);
  std::vector<Word> weight(count);
  for(Index i=0;i<n;++i) {
    ++starts[l[i]];
    weight[l[i]]+=cost(i);
  }
  for(Index i=1;i<=count;++i)
    starts[i]+=starts[i-1];
  for(Index i=0;i<n;++i)
    neighbors[--starts[l[i]]]=r[i];
  struct Bucket { Index vertex=0, size=0; Word work=0; };
  std::vector<Bucket> table(std::bit_ceil(2ULL*count));
  const auto mask=table.size()-1;
  Result::Grouping total;
  for(Index i=0; i<count; ++i) {
    auto a=neighbors.begin()+starts[i], b=neighbors.begin()+starts[i+1];
    std::sort(a,b);
    Word h=b-a;
    for(auto p=a; p!=b; ++p)
      h=(h+*p+53)*0x9e3779b97f4a7c15ULL;
    auto j=(h^(h>>32))&mask;
    while(table[j].size) {
      auto v=table[j].vertex;
      if(std::equal(a,b,neighbors.begin()+starts[v],neighbors.begin()+starts[v+1]))
        break;
      j=(j+1)&mask;
    }
    auto& t=table[j];
    if(!t.size++) {
      t.vertex=i;
      ++total.classes;
    }
    t.work+=weight[i];
  }
  for(auto t:table) {
    if(!t.size) continue;
    const Word a=t.size,b=starts[t.vertex+1]-starts[t.vertex];
    total.entries+=std::min(a*b,a+b);
    if(a+b<a*b) {
      total.factored+=a*b;
      total.work+=t.work;
    }
  }
  return total;
}

// Edges in a rectangle with at least two choices on both sides belong
// to the 2-core. A separate greedy leaf matching gives a lower bound on
// the number of rectangles in *any* exact Boolean rectangle cover.
template<class Cost>
Result analyze(const Labels& l, const Labels& r, Cost cost) {
  const Index n=l.size();
  if(!n || n!=r.size())
    throw std::invalid_argument("empty graph or mismatched columns");
  const Index left=*std::max_element(l.begin(),l.end())+1;
  const Index right=*std::max_element(r.begin(),r.end())+1;
  Result out;
  out.edges=n;
  out.left=left;
  out.right=right;
  out.lr=group(l,r,left,cost);
  out.rl=group(r,l,right,cost);
  struct Node { Index degree=0, head=0; };
  std::vector<Node> nodes(left+right);
  std::vector<Index> a(n), b(n);
  for(Index i=0; i<n; ++i) {
    auto& u=nodes[l[i]];
    auto& v=nodes[left+r[i]];
    const Word w=cost(i);
    out.work+=w;
    if(!u.degree++) out.fresh_left+=w;
    if(!v.degree++) out.fresh_right+=w;
    a[i]=u.head; u.head=i+1;
    b[i]=v.head; v.head=i+1;
  }
  for(Index i=0; i<n; ++i) {
    if(nodes[l[i]].degree>=2 && nodes[left+r[i]].degree>=2) {
      ++out.internal;
      out.internal_work+=cost(i);
    }
  }
  std::vector<Index> queue;
  std::vector<bool> alive(n);
  std::vector<Index> degree(nodes.size());
  for(bool match : {false,true}) {
    std::fill(alive.begin(),alive.end(),true);
    queue.clear();
    for(Index i=0; i<nodes.size(); ++i) {
      degree[i]=nodes[i].degree;
      if(degree[i]==1)
        queue.push_back(i);
    }
    auto erase=[&](Index i) {
      alive[i]=false;
      for(auto v : {l[i],left+r[i]})
        if(--degree[v]==1) queue.push_back(v);
    };
    for(Index j=0; j<queue.size(); ++j) {
      Index u=queue[j];
      if(!degree[u]) continue;
      // Discard any incident edges already removed.
      auto e=nodes[u].head;
      while(e && !alive[e-1])
        e=(u<left ? a : b)[e-1];
      if(!e || degree[u]!=1)
        throw std::logic_error("broken leaf");
      if(!match) {
        erase(e-1);
      } else {
        // Record this edge, then remove its endpoints. No later
        // selected edge can share a rectangle with it, since the
        // current leaf would have needed another neighbor.
        ++out.incompatible;
        Index v=u<left ? left+r[e-1] : l[e-1];
        for(Index k=nodes[v].head; k; k=(v<left?a:b)[k-1])
          if(alive[k-1]) erase(k-1);
      }
    }
    if(!match) {
      for(Index i=0; i<n; ++i)
        if(alive[i]) {
          ++out.core;
          out.core_work+=cost(i);
        }
    }
  }
  return out;
}
} // namespace cuts
