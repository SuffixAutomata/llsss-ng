// Optimal adaptive queries on a promised finite population. A lookup
// reads one of the five phase words. Different remaining inputs outside
// the population can receive arbitrary answers.
#include "population.hpp"

namespace {
using namespace language;
struct Node {
  U example=empty,targets=0,n=0,weight=0;
  U height=empty,volume=empty,weighted=empty;
  unsigned char read=0,test=0,default_value=0;
  bool mixed() const {return targets && targets<n;}
};
struct Count {
  U height=0,volume=0,weighted=0;
  U ones=0,zeros=0;
};
struct Table {
  const Population& p;
  const Coordinates& c;
  const std::vector<char> y;
  std::array<std::vector<Node>,32> nodes;
  W layers[32]{},paid[32]{},price[32][5]{},mixed[32]{};
  explicit Table(const Population& data,const Coordinates& labels,std::string label):
                 p(data),c(labels),y(p.classes(label)) {
    for(int k=5;k>=0;--k) {
      #pragma omp parallel for schedule(dynamic,1)
      for(U m=0;m<32;++m) if(std::popcount(m)==k) calculate(m);
    }
  }
  void calculate(U m) {
    auto& a=nodes[m];
    a.resize(c.count(m));
    for(U i=0;i<y.size();++i) {
      auto& z=a[c.id(m,i)];
      z.example=i;
      z.targets+=y[i];
      z.weight+=p.work[i];
      ++z.n;
    }
    for(auto& z:a) if(z.mixed()) {
      require(m<full,"full key ambiguous");
      ++mixed[m];
      layers[m]+=z.n;
      paid[m]+=z.weight;
    } else z.height=z.volume=z.weighted=0;
    if(m==full) return;
    std::vector<Count> b;
    for(U j=0;j<5;++j) if(!(m&bit(j))) {
      b.assign(a.size(),{});
      for(auto& child:nodes[m|bit(j)]) if(child.n) {
        auto& dest=b[c.id(m,child.example)];
        if(child.mixed()) {
          dest.height+=child.height;
          dest.volume+=1+child.volume;
          dest.weighted+=child.weighted;
        } else if(child.targets) ++dest.ones;
        else ++dest.zeros;
      }
      for(U i=0;i<a.size();++i) if(a[i].mixed()) {
        auto& z=a[i];
        auto& d=b[i];
        if(z.height>d.height+z.n) {
          z.height=d.height+z.n;
          z.read=j;
        }
        z.weighted=std::min(z.weighted,d.weighted+z.weight);
        U explicit_values=std::min(d.ones,d.zeros);
        price[m][j]+=explicit_values;
        U val=d.volume+explicit_values;
        if(z.volume>val) {
          z.volume=val;z.test=j;z.default_value=d.ones>d.zeros;
        }
      }
    }
  }

  struct Tree {
    unsigned char slot,fallback;
    std::vector<Edge> next;
  };
  // Build one of the minimizing decision trees, then intern identical
  // tests. Only reached contexts are emitted. Codes 0,1 are constants.
  std::vector<Tree> rules;
  std::unordered_map<W,std::vector<U>> names;
  U explicit_count=0,unique_edges=0;
  U compile(U m,std::span<U> rows) {
    auto& node=nodes[m][c.id(m,rows.front())];
    require(rows.size()==node.n,"partial context");
    if(!node.mixed()) return !!node.targets;
    U j=node.test;
    std::sort(rows.begin(),rows.end(),[&](U x,U z){return p.words[x][j]<p.words[z][j];});
    Tree r{node.test,node.default_value,{}};
    W h=j*2+node.default_value;
    for(U l=0,end;l<rows.size();l=end) {
      U x=p.words[rows[l]][j];
      end=l+1;
      while(end<rows.size() && p.words[rows[end]][j]==x) ++end;
      U child=compile(m|bit(j),rows.subspan(l,end-l));
      if(child==r.fallback) continue;
      r.next.push_back({x,child});
      h=fragments::mix(h^((W(x)<<32)|child));
    }
    explicit_count+=r.next.size();
    auto& list=names[h];
    for(U i:list) {
      auto& match=rules[i-2];
      if(match.slot==r.slot && match.fallback==r.fallback && match.next==r.next) return i;
    }
    U i=rules.size()+2;
    list.push_back(i);
    unique_edges+=r.next.size();
    rules.push_back(std::move(r));
    return i;
  }
  U eval(U i,const Key& x) const {
    while(i>=2) {
      auto& r=rules[i-2];
      auto z=std::ranges::lower_bound(r.next,x[r.slot],{},&Edge::value);
      i=(z==r.next.end() || z->value!=x[r.slot])?r.fallback:z->child;
    }
    return i;
  }
  void report(std::string label,std::ostream& out) {
    auto& root=nodes[0][0];
    W static_queries=~W(0),static_cost=~W(0),static_size=~W(0);
    Order order{0,1,2,3,4};
    do {
      W count=0,work=0,arcs=0;
      U m=0;
      for(auto j:order) {
        count+=layers[m];
        work+=paid[m];
        // Ask one question per mixed parent and store all mixed
        // children as arcs plus exceptions from the default label.
        arcs+=price[m][j];
        arcs+=mixed[m|bit(j)];
        m|=bit(j);
      }
      static_queries=std::min(static_queries,count);
      static_cost=std::min(static_cost,work);
      static_size=std::min(static_size,arcs);
    } while(std::next_permutation(order.begin(),order.end()));
    std::vector<U> rows(y.size());
    std::iota(rows.begin(),rows.end(),0);
    U id=compile(0,rows);
    require(explicit_count==root.volume && root.volume<=static_size &&
            root.height<=static_queries && root.weighted<=static_cost,"decision costs");
    U changed=0;
    W checks=0;
    #pragma omp parallel for reduction(+:changed,checks)
    for(U i=0;i<y.size();++i) {
      changed+=eval(id,p.words[i])!=U(y[i]);
      U m=0;
      while(true) {
        auto& s=nodes[m][c.id(m,i)];
        if(!s.mixed()) break;
        m|=bit(s.read);
        ++checks;
      }
    }
    require(changed==0 && checks==root.height,"classifier disagrees");
    out<<label<<','<<root.n<<','<<root.targets<<','<<root.weight<<','<<static_queries<<','
       <<root.height<<','<<static_cost<<','<<root.weighted<<','<<static_size<<','
       <<root.volume<<','<<rules.size()<<','<<unique_edges<<'\n';
    out.flush();
  }
};
}
int main(int argc,char** argv) {
  require(argc==3,"legal A|B file_stem");
  std::ofstream out(std::string(argv[2])+".legal.csv");
  out<<"test,n,target,work,static_reads,adaptive_reads,static_weighted,adaptive_weighted,"
        "static_edges,adaptive_edges,shared_nodes,shared_edges\n";
  Population p(argv[1]);
  Coordinates c(p.words);
  for(auto s:{"physical","in16","random16","keep","random40"}) {
    Table t(p,c,s);
    t.report(s,out);
  }
}
