#pragma once
#include "language.hpp"

namespace language {
struct Point {
  U references=0,v=0;
  double value=0;
};

struct Policy {
  const Graph& g;
  std::array<std::vector<Point>,31> a;
  W arcs=0,nodes=0;
  explicit Policy(const Graph& graph):g(graph) {
    for(U m=0;m<full;++m) a[m].resize(g.layers[m].states.size());
  }
  void reset() {
    for(auto& z:a) for(auto& p:z) p.references=0;
    arcs=nodes=0;
  }
  template<bool add> void visit(U m,U i) {
    if(m==full) return;
    auto& y=a[m][i];
    if constexpr(add) {
      if(y.references++) return;
      ++nodes;
    } else {
      require(y.references,"unbalanced reference");
      if(--y.references) return;
      --nodes;
    }
    const auto& l=g.layers[m];
    auto row=l.links(l.states[i],y.v);
    if constexpr(add) arcs+=row.size();
    else arcs-=row.size();
    U next=m|bit(y.v);
    for(auto e:row) visit<add>(next,e.child);
  }
  void build() {reset();visit<true>(0,0);}
  // A state contributes its outgoing labels once for each reached
  // context in the decision tree. Give it weight 1/contexts for the
  // lower bound, or 1 for plain tree minimization.
  double dynamic(double power) {
    for(U m=full;m--;) {
      auto& layer=g.layers[m];
      #pragma omp parallel for schedule(static)
      for(U i=0;i<a[m].size();++i) {
        auto& state=layer.states[i];
        auto& p=a[m][i];
        p.value=std::numeric_limits<double>::infinity();
        double weight=std::pow(double(state.contexts),-power);
        for(U v=0;v<5;++v) if(!(m&bit(v))) {
          double cost=weight*state.degree(v);
          if((m|bit(v))!=full)
            for(auto e:layer.links(state,v)) cost+=a[m|bit(v)][e.child].value;
          if(cost<p.value) {p.value=cost;p.v=v;}
        }
      }
    }
    build();
    return a[0][0].value;
  }
  void fixed(Order order) {
    for(U m=0;m<full;++m) {
      U v=*std::ranges::find_if(order,[&](U x){return !(m&bit(x));});
      for(auto& z:a[m]) z.v=v;
    }
    build();
  }
  // Change a state's order for all its current incoming contexts.
  // The recursively changing reference counts give the exact arc
  // difference even when many descendants are shared.
  template<bool add> void use(U m,U i,U v) {
    auto& l=g.layers[m];
    auto row=l.links(l.states[i],v);
    if constexpr(add) arcs+=row.size();
    else arcs-=row.size();
    U next=m|bit(v);
    for(auto e:row) visit<add>(next,e.child);
  }
  U improve(bool backwards) {
    U swaps=0;
    for(U step=0;step<full;++step) {
      U m=backwards ? full-step-1 : step;
      if(std::popcount(m)==4) continue;
      for(U i=0;i<a[m].size();++i) {
        auto& p=a[m][i];
        if(!p.references) continue;
        U v=p.v;
        W best=arcs;
        use<false>(m,i,p.v);
        for(U j=0;j<5;++j) if(j!=p.v && !(m&bit(j))) {
          use<true>(m,i,j);
          if(arcs<best) {best=arcs;v=j;}
          use<false>(m,i,j);
        }
        use<true>(m,i,v);
        swaps+=v!=p.v;
        p.v=v;
        require(arcs==best,"reference accounting changed");
      }
    }
    W before=arcs, n=nodes;
    build();
    require(arcs==before && nodes==n,"unbalanced live DAG");
    return swaps;
  }
  bool contains(const Key& x) const {
    U m=0,i=0;
    while(m!=full) {
      U v=a[m][i].v;
      auto& l=g.layers[m];
      auto edges=l.links(l.states[i],v);
      auto pos=std::ranges::lower_bound(edges,x[v],{},&Edge::value);
      if(pos==edges.end() || pos->value!=x[v]) return false;
      i=pos->child;
      m|=bit(v);
    }
    return true;
  }
  // If one value set is shared, store the vector of labels and one
  // reference per occurrence, unless retaining the raw arcs is cheaper.
  struct Space {
    W raw=0,grouped=0,reusable=0,sets=0,total=0,terminal=0;
  };
  Space storage() const {
    Space c;
    for(U v=0;v<5;++v) {
      std::unordered_map<W,U> buckets;
      struct Id {U pos,len,count,next;};
      std::vector<Id> ids;
      std::vector<U> labels;
      std::vector<Edge> r;
      for(U m=0;m<full;++m) {
        auto& layer=g.layers[m];
        for(U i=0;i<a[m].size();++i) {
          const auto& p=a[m][i];
          if(!p.references || p.v!=v) continue;
          auto row=layer.links(layer.states[i],p.v);
          ++c.raw;  // offset and slot in one word for these objects
          if((m|bit(v))==full) {c.raw+=row.size();c.terminal+=row.size();continue;}
          c.raw+=2*row.size();
          r.assign(row.begin(),row.end());
          std::sort(r.begin(),r.end(),[](auto& x,auto& y){
            return std::tie(x.child,x.value)<std::tie(y.child,y.value);
          });
          for(U j=0,end;j<r.size();j=end) {
            end=j+1;
            while(end<r.size() && r[end].child==r[j].child) ++end;
            U n=end-j;
            if(n==1) continue;
            ++c.total;
            W h=0;
            for(U k=j;k<end;++k) h=(h+31+r[k].value)*0x9e3779b97f4a7c15ULL;
            U& pos=buckets[h];
            U q=pos;
            for(;q;q=ids[q-1].next) {
              const auto& id=ids[q-1];
              if(id.len==n && std::equal(r.begin()+j,r.begin()+end,labels.begin()+id.pos,
                 [](auto e,auto x){return e.value==x;})) break;
            }
            if(q) ++ids[q-1].count;
            else {
              ids.push_back({U(labels.size()),n,1,pos});pos=ids.size();
              for(U k=j;k<end;++k) labels.push_back(r[k].value);
            }
          }
        }
      }
      for(auto& x:ids) {
        W expanded=2*W(x.len)*x.count, encoded=2*W(x.count)+x.len+1;
        if(encoded<expanded) {
          c.reusable+=x.count;
          ++c.sets;
          c.grouped+=expanded-encoded;
        }
      }
    }
    c.grouped=c.raw-c.grouped;
    return c;
  }
};
} // namespace language
