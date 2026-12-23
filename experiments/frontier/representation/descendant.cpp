// Trace paths which actually reached 64 more rows in a later record.
// A path can differ from the saved lookahead at its very first symbol.
// Only already recorded children are followed, even in a failed check.
#include "disclosed.hpp"
#include "grid.hpp"
#include "mass_segments.hpp"

namespace {
using namespace repr;
using namespace repr::disclosed;
struct Evidence {
  const Tree& tree;
  std::vector<Row> end;
  explicit Evidence(const Tree& t):tree(t),end(t.edge.size()) {
    for(U h=t.height();h;--h)
      for(U i=t.level[h];i<t.level[h+1];++i) {
        end[i]=std::max<U>(end[i],h);
        auto j=t.edge[i].parent;
        end[j]=std::max(end[j],end[i]);
      }
  }
  template<class Fn> void children(U h,U id,U need,Fn fn) const {
    auto first=tree.edge.begin()+tree.level[h+1];
    auto last=tree.edge.begin()+tree.level[h+2];
    auto it=std::lower_bound(first,last,id,[](auto& a,U i){return a.parent<i;});
    for(;it!=last && it->parent==id;++it) {
      U child=it-tree.edge.begin();
      if(end[child]>=need) fn(child,it->value);
    }
  }
  // Among the recorded paths to h+64, mark every length of equality
  // with the inclusive lower bound that still has an eligible witness.
  int tied(U h,const fragments::Tip& tip,const Bound& bound,bool& earlier) const {
    U id=tip.id;
    int equal=-1;
    for(int j=0;j<tip.bound;++j) {
      U next=none;
      children(h+j,id,h+64,[&](U child,Row x){
        if(x>bound[j]) equal=j;
        else if(x==bound[j]) next=child;
        else earlier=true;
      });
      if(next==none) return equal;
      id=next;
    }
    return tip.bound;
  }
};

// The last two policies replenish at each multiple of eight. Record
// the smallest amount ever held on the way, even after a refill.
enum Mode:U {Unrestricted,Plain,Uniform,Linear,Square,Blocks,Steep,Modes};
constexpr std::array names={"equal_all","count_all","equal","count","square","blocks","steep"};
using namespace repr::grid;
constexpr U top=bins;
using Triple=std::array<Interval,3>;
struct Exposure {
  U id=0,pad=0;
  std::array<Triple,3> at;
};
static_assert(sizeof(Exposure)==152);
struct Money {
  std::array<Word,Modes> m;
  Triple share;
  Word chunk=unit,power=unit;
  Money(){m.fill(unit);}
  Money take(int h,Word n,Word all,Word x,Triple share,Word sum,Wide square) const {
    Money c;
    c.m[Unrestricted]=m[Unrestricted]/n;
    c.m[Plain]=divide(m[Plain],x,all);
    c.share=share;
    for(U k=0;k<3;++k) c.m[Uniform+k]=share[k].m;
    Wide value=Wide(x)*x;
    c.chunk=divide(h%8?chunk:unit,x,sum);
    c.power=divide(h%8?power:unit,value,square);
    c.m[Blocks]=std::min(m[Blocks],c.chunk);
    c.m[Steep]=std::min(m[Steep],c.power);
    return c;
  }
};
using Histogram=std::array<Word,top+1>;
struct Route {
  U owner=none,end=none;
  std::array<std::array<Byte,Modes>,3> limit{};
  std::array<Byte,3> hint{};
};
struct Summary {
  std::vector<Route> routes;
  std::vector<Exposure> detail;
  std::array<std::array<std::vector<Interval>,3>,3> parts;
  U depth=0,ancestor=0,hint=0,match=0;
  std::array<std::array<Histogram,Modes>,3> count{};
};
template<U W,class Table> struct Observe {
  using Cycle=rlife::llsss::rows::ProjectedCycle<W>;
  const Cycle& cycle;
  const Table& table;
  const Evidence& ev;
  const Tree& tree;
  int p,k,j;
  typename Cycle::Payload initial;
  std::array<typename Cycle::State,25> at;
  std::array<Row,18+24> path;
  std::array<std::vector<Word>,24> price;
  Row* root=path.data()+18;
  Route route;
  Exposure detail;
  Observe(const Cycle& op,const Table& a,const Evidence& e)
      :cycle(op),table(a),ev(e),tree(ev.tree),p(tree.g.p),k(tree.g.k),j(p-2*k) {}
  void walk(U h,U id,const Bound& bound,Summary& obs,Money amount,bool matching) {
    if(h && h%8==0) {
      for(U i=0;i<Modes;++i) {
        U b=std::min<U>(top,45-std::bit_width(amount.m[i]));
        route.limit[h/8-1][i]=b;
        ++obs.count[h/8-1][i][b];
      }
      detail.at[h/8-1]=amount.share;
      for(U k=0;k<3;++k) obs.parts[h/8-1][k].push_back(amount.share[k]);
      route.hint[h/8-1]=matching && obs.hint>=h;
      if(h==24) {
        detail.id=route.end=id;
        obs.detail.push_back(detail);
        obs.routes.push_back(route);
        return;
      }
    }
    auto& a=at[h].lists;
    auto& xs=*a[h%p];
    auto& value=price[h];
    value.clear();
    matching=matching && h<=obs.hint;
    // hint=0 can mean a one-symbol bound or an empty bound. The
    // latter enters the root with matching already false.
    const Row lo=matching?bound[h]:0;
    Word n=0,sum=0,total=0;
    Wide squared=0;
    Weights score(table,root+h,p,k,*a[(h+j)%p],*a[(h+k)%p]);
    for(auto x:xs) {
      auto w=score(x).short_path();
      value.push_back(w);
      require(w<=~Word(0)-total,"weight overflow");
      total+=w;
      if(x>=lo) {++n;sum+=w;squared+=Wide(w)*w;}
    }
    Divider equal(amount.share[0]),count(amount.share[1]),power(amount.share[2]);
    U pos=xs.size()-n,seen=0;
    ev.children(obs.depth+h,id,obs.depth+64,[&](U child,Row x) {
      ++seen;
      auto it=std::ranges::lower_bound(xs,x);
      require(x>=lo && it!=xs.end() && *it==x,"archived continuation missing");
      U index=it-xs.begin();
      require(index>=pos,"children out of order");
      Triple share;
      while(pos<=index) {
        Wide weight=value[pos++];
        share={equal.take(1,n),count.take(weight,sum),power.take(weight*weight,squared)};
      }
      Word w=value[index];
      require(w && cycle.extend(root+h,h%p,SIZE_MAX,at[h],at[h+1],x),"lost observed child");
      walk(h+1,child,bound,obs,amount.take(h,xs.size(),total,w,share,sum,squared),matching && x==lo);
    });
    require(seen,"expected a longer path");
  }
  void test(U i,const Bound& bound,Summary& obs) {
    auto& r=tree.tips[i];
    route.owner=r.id;
    obs.depth=tree.depth(r.id);
    obs.ancestor=tree.up(r.id,64);
    obs.hint=r.bound-bool(r.bound);
    bool earlier=false;
    int common=ev.tied(obs.depth,r,bound,earlier);
    require(!earlier && common>=0,"positive precedes stored bound");
    obs.match=std::min(obs.hint,U(common));
    tree.past(r.id,root-2*p,2*p);
    for(U z=0;z<5;++z) {
      auto x=tree.dom[r.d[z]];
      initial[z].assign(x.begin(),x.end());
    }
    cycle.load(at[0],initial);
    walk(0,r.id,bound,obs,Money{},r.bound!=0);
  }
};

struct Output {
  Word roots=0,prefixes=0,available=0,matched=0,selected=0,kept=0,overlap=0;
  long double weight=0,matched_weight=0;
};
void write(std::string series,const std::vector<Summary>& sample) {
  for(auto group:std::array<std::string,3>{"all","path24","short"}) {
    std::map<std::pair<U,U>,U> sizes;
    auto use=[&](auto& x){return group=="all" || (group=="path24"?x.hint>=24:x.hint<8);};
    for(auto& s:sample) if(use(s)) ++sizes[{s.depth,s.ancestor}];
    std::array<std::array<std::array<Output,top>,Modes>,3> result{};
    for(auto& s:sample) if(use(s)) {
      long double w=1.0L/sizes.at({s.depth,s.ancestor});
      for(U a=0;a<3;++a) for(U i=0;i<Modes;++i) {
        auto& hist=s.count[a][i];
        Word total=std::accumulate(hist.begin(),hist.end(),Word{}),n=0;
        require(total,"no future");
        for(U b=0;b<top;++b) {
          n+=hist[b];
          auto& r=result[a][i][b];
          const U h=8*a+8;
          bool matched=s.match>=h;
          ++r.roots;
          r.prefixes+=total;
          r.available+=s.hint>=h;
          r.matched+=matched;
          r.kept+=n;
          r.selected+=n>0;
          r.overlap+=matched && n;
          if(n) r.weight+=w;
          if(matched) r.matched_weight+=w;
        }
      }
    }
    for(U a=0;a<3;++a) for(U i=0;i<Modes;++i) for(U b=0;b<top;++b) {
      auto& r=result[a][i][b];
      if(r.roots)
        fragments::csv(std::cout,series,group,a*8+8,names[i],b,
             r.roots,sizes.size(),r.prefixes,r.available,r.matched,r.matched_weight,
             r.selected,r.weight,r.kept,r.overlap);
    }
  }
}
struct Coverage {
  Word roots=0,prefixes=0,always=0,extra=0,hit=0,kept=0,mean=0,length=0;
};
void write_grid(std::ostream& out,const std::string& f,const std::vector<Summary>& sample) {
  Cover cover;
  for(auto group:std::array<std::string,3>{"all","path24","short"}) {
    for(U j=0;j<3;++j) for(U k=0;k<3;++k) {
      std::array<Coverage,top> rows{};
      for(auto& s:sample) {
        if((group=="path24" && s.hint<24) || (group=="short" && s.hint>=8)) continue;
        auto& parts=s.parts[j][k];
        for(U b=0;b<top;++b) {
          auto step=unit>>b;
          auto& t=rows[b];
          ++t.roots;
          t.prefixes+=parts.size();
          Word union_size=cover.count(parts,step);
          t.length+=union_size;
          U hit=0,sure=0;
          for(auto x:parts) {
            t.mean+=std::min(step,x.m);
            hit+=x.count(step)>0;
            sure+=x.m>=step;
          }
          require((!sure || union_size==step) && (union_size<step || hit),"inconsistent cover");
          t.always+=union_size==step;
          t.extra+=union_size==step && !sure;
          t.kept+=hit;t.hit+=hit>0;
        }
      }
      for(U b=0;b<top;++b) {
        auto& r=rows[b];
        if(r.roots)
          fragments::csv(out,f,group,8*j+8,names[Uniform+k],b,unit>>b,r.roots,r.prefixes,r.always,
                         r.extra,r.hit,r.kept,r.length,r.mean);
      }
    }
  }
}
// Successive E20 and O21 bands are separated by more than 64 rows.
// Every saved tip after the first band passes through one marked
// 24-row route from exactly one tip in the preceding band. Keep the
// routes to individual next tips, even when they share the same root.
void attach_routes(const Tree& tree,std::string f,const std::vector<Summary>& obs) {
  if(f=="O25") return; // gaps can be smaller, and the bands are nested
  std::vector<Exposure> mass;
  for(auto& r:obs) mass.insert(mass.end(),r.detail.begin(),r.detail.end());
  std::ranges::sort(mass,{},&Exposure::id);
  save(scratch(f)+".samples",mass);
  std::vector<U> latest(tree.edge.size(),none);
  std::vector<Route> routes;
  for(auto& r:obs) for(auto& x:r.routes) {
    require(latest[x.end]==none && tree.up(x.end,24)==x.owner,"duplicate path");
    latest[x.end]=routes.size();
    routes.push_back(x);
  }
  for(U i=1;i<latest.size();++i)
    if(latest[i]==none) latest[i]=latest[tree.edge[i].parent];
  struct Link {U id; Route route;};
  static_assert(sizeof(Link)==36);
  std::vector<Link> attached;
  auto first=tree.tips.front().id;
  for(U j=0;j<tree.tips.size();++j) {
    auto i=tree.tips[j].id;
    if(j && tree.tips[j-1].id==i) continue;
    auto x=latest[i];
    require(x!=none || tree.depth(i)<tree.depth(first)+64,"missing route");
    attached.push_back({i,x==none?Route{}:routes[x]});
  }
  save(scratch(f)+".roads",attached);
}
template<U W,class Table> void run(const std::string& f,const std::string& dir,std::ostream& out) {
  using namespace rlife::llsss;
  Tree tree(dir+"/"+f+".bin");
  const auto g=tree.g;
  const rows::Order order(Geometry::parse(std::to_string(g.k)+"c"+std::to_string(g.p)+"-f2b"));
  using Cycle=typename Observe<W,Table>::Cycle;
  auto cycle=std::make_unique<Cycle>(order,RuleTable::parse("B36/S245"),EdgeMode(g.mirror),
                                    g.w,false,rows::LowerJoin::Scaled);
  const auto& base=cycle->table;
  Table table=[&]{
    if constexpr(W==16) return Table(base);
    else return Table(base,g);
  }();
  auto bound=attach(tree,f);
  Evidence evidence(tree);
  std::vector<U> first;
  for(U i=0;i<tree.tips.size();++i) {
    auto& t=tree.tips[i];
    if(i && tree.tips[i-1].id==t.id) continue;
    if(evidence.end[t.id]>=tree.depth(t.id)+64) first.push_back(i);
  }
  std::vector<Summary> result(first.size());
  #pragma omp parallel
  {
    Observe<W,Table> obs(*cycle,table,evidence);
    #pragma omp for schedule(dynamic,8)
    for(U i=0;i<result.size();++i) {
      U j=first[i];
      obs.test(j,bound[j],result[i]);
    }
  }
  attach_routes(tree,f,result);
  write(f,result);
  write_grid(out,f,result);
  std::cout<<std::flush;
  std::cerr<<f<<" positive examples "<<result.size()<<'\n';
}
}
int main(int argc,char** argv) {
  require(argc>3,"expected index directory, grid table and series");
  std::ofstream out;
  out.exceptions(std::ios::badbit|std::ios::failbit);
  out.open(argv[2]);
  out<<"series,group,h,policy,b,step,roots,prefixes,always,extra,selected,kept,mean_selected,mean_kept\n";
  std::cout<<"series,group,h,policy,b,roots,families,prefixes,available,matched,matched_weight,"
             "selected,weight,kept,overlap\n"<<std::setprecision(16);
  for(int i=3;i<argc;++i) {
    std::string f=argv[i];
    if(f=="E20") run<16,Counts10>(f,argv[1],out);
    else if(f=="O21") run<32,OddCounts<32>>(f,argv[1],out);
    else if(f=="O25") run<128,OddCounts<128>>(f,argv[1],out);
    else throw std::invalid_argument("unknown archive");
  }
}
