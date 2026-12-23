// Conditional row scores on seven given ships. Follow only their
// supplied rows. No alternative prefix is extended.
#include "rebuild.hpp"
#include "mass_segments.hpp"
#include <filesystem>
using namespace repr;

namespace {
struct Ship {
  std::string name, rule;
  Geo g{};
  List path;
  U end=0;
  explicit Ship(const std::string& file):name(std::filesystem::path(file).stem().string()) {
    std::ifstream in(file);
    std::string symmetry;
    require(bool(in>>rule>>g.k>>g.p>>symmetry>>g.w),"missing row header");
    g.mirror=U(rlife::llsss::parse_edge(symmetry));
    auto states=[&](char tag) {
      U mask=0;
      auto i=rule.find(tag);
      require(i!=std::string::npos,"bad ship rule");
      while(++i<rule.size() && rule[i]>='0' && rule[i]<='8')
        mask|=1u<<(rule[i]-'0');
      return mask;
    };
    g.birth=states('B');
    g.survive=states('S');
    require(g.p<=9 && g.k<g.p && g.p>2*g.k && g.k>0 && std::gcd(g.p,g.k)==1 &&
            g.slots()>=3 && g.slots()<=5,"unsupported ship period");
    require(g.w>=8 && g.w<=15 && g.mirror<=2,"unsupported ship width");
    path.resize(2*g.p);
    for(U a;in>>a;) {
      require(a<(1U<<g.w),"bad row");
      path.push_back(a);
    }
    require(in.eof() && path.size()>4*g.p && path[2*g.p] && path.back(),"bad ship");
    end=path.size();
    path.resize(end+3*g.p);
  }
};
using Domains=std::array<Rows,5>;
// Count complete assignments by the value at the next row. A physical
// extension uses p+d rows. Read each edge i -> j=(i+k) mod d with three
// weights, according to whether we retain the explicit d rows, the first p
// rows or all p+d. The latter two weights count distinct outputs at i+k
// and distinct free last inputs at i+p, respectively.
using Wide=__uint128_t;
std::string decimal(Wide v) {
  std::string s;
  do {s+=char('0'+v%10);v/=10;} while(v);
  std::ranges::reverse(s);
  return s;
}
struct Link {U a,b,hidden,full;};
struct Amount {
  Word visible=0;
  Wide hidden=0;
  Wide full=0;
  void add(const Amount& x,const Link& e) {
    visible+=x.visible;
    hidden+=x.hidden*e.hidden;
    full+=x.full*e.full;
  }
};
struct Ring {
  const int p,k,d;
  const U width;
  std::vector<U> entries,labels,witnesses,distinct;
  std::array<std::vector<Link>,5> links;
  std::vector<Amount> left,right,temp,marginal;
  std::vector<Word> adjacent;
  explicit Ring(Geo g):p(g.p),k(g.k),d(g.slots()),width(1u<<g.w),entries(width),labels(width),witnesses(width),distinct(width) {
    require(d*g.w<64 && 2*d*g.w<128 && g.p*g.w<128,"wide count required");
  }
  int next(int i) const {return (i+k)%d;}
  int prior(int i) const {return (i+d-k)%d;}

  template<class Table>
  void prepare(const Table& rule,const Row* t,const Domains& domains) {
    for(int i=0;i<d;++i) {
      auto& edges=links[i];
      edges.clear();
      int q=i+k;
      auto ys=domains[next(i)];
      bool direct=q<d;
      for(U v=0;v<width;++v)
        labels[v]=direct?v:rule.evolve(t[q-2*p],t[q-p],v);
      U a=0;
      for(auto x:domains[i]) {
        std::fill(entries.begin(),entries.end(),0);
        // Count the role of one particular first output b just once.
        std::fill(witnesses.begin(),witnesses.end(),0);
        for(U u=0;u<width;++u) {
          auto b=rule.evolve(t[i-p],x,u);
          if(b<width) ++witnesses[b];
        }
        std::fill(distinct.begin(),distinct.end(),0);
        for(U b=0;b<width;++b) if(witnesses[b] && labels[b]<width) {
          entries[labels[b]]+=witnesses[b];
          ++distinct[labels[b]];
        }
        U z=0;
        for(auto y:ys) {
          bool pass=direct ? rule.direct(t[i-p],x,y)
                           : rule.through(t[i-p],x,t[q-2*p],t[q-p],y);
          require(pass==bool(entries[y]),"bad support");
          if(pass) edges.push_back({a,z,distinct[y],entries[y]});
          ++z;
        }
        ++a;
      }
    }
  }

  // First p+r physical rows with the old explicit domains. For r<d,
  // only the path component containing slot zero matters to its marginal.
  // Inactive winding edges contribute unary inverse counts to their target.
  std::array<std::vector<Wide>,5> local;
  std::array<std::vector<U>,5> inverse;
  std::vector<Word> outgoing,incoming,preimages;
  template<class Table>
  void short_counts(const Table& rule,const Row* t,const Domains& sets) {
    for(int j=0;j<k;++j) {
      inverse[j].clear();
      for(auto x:sets[j]) inverse[j].push_back(rule.inverse(t[d+j-2*p],t[d+j-p],x).count());
    }
    preimages.assign(sets[0].size(),0);
    incoming.assign(sets[0].size(),0);
    outgoing.assign(sets[0].size(),0);
    for(U z=0;z<sets[0].size();++z) {
      rule.materialize(t[-2*k],sets[d-k],t[d-2*p],t[d-p],sets[0][z],[&](Row){++preimages[z];});
      require(preimages[z] && preimages[z]<=inverse[0][z],"missing projected input");
    }
    for(auto e:links[0]) outgoing[e.a]+=e.full;
    for(auto e:links[prior(0)]) incoming[e.b]+=e.full;
    for(int r=0;r<d;++r) {
      int a=0,b=0;
      while(prior(a)<r) a=prior(a);
      while(b<r) b=next(b);
      std::vector<Wide> fore(sets[a].size(),1),back(sets[b].size(),1),weights;
      if(a<k) std::copy(inverse[a].begin(),inverse[a].end(),fore.begin());
      for(int i=a;i;i=next(i)) {
        weights.assign(sets[next(i)].size(),0);
        for(const auto& e:links[i]) weights[e.b]+=fore[e.a]*e.full;
        fore.swap(weights);
      }
      for(int i=b;i;) {
        i=prior(i);
        weights.assign(sets[i].size(),0);
        for(const auto& e:links[i]) weights[e.a]+=back[e.b]*e.full;
        back.swap(weights);
      }
      auto& weights0=local[r];
      weights0.resize(sets[0].size());
      for(U j=0;j<weights0.size();++j) {
        weights0[j]=fore[j]*back[j];
        if(r<=1) require(weights0[j]==inverse[0][j]*(r?outgoing[j]:1),"short count identity");
      }
    }
  }
  void count(const Domains& sets) {
    int start=0;
    for(int i=1;i<d;++i)
      if(sets[i].size()<sets[start].size()) start=i;
    std::vector<Word> inputs(sets[0].size());
    for(auto e:links[prior(0)]) ++inputs[e.b];
    adjacent.assign(sets[0].size(),0);
    for(auto e:links[0]) adjacent[e.a]+=inputs[e.a];
    marginal.assign(sets[0].size(),{});
    // Condition both paths on the same value in the smallest layer.
    for(U a=0;a<sets[start].size();++a) {
      left.assign(sets[start].size(),{});
      left[a]={1,1,1};
      right=left;
      for(int i=start;i!=0;i=next(i)) {
        temp.assign(sets[next(i)].size(),{});
        for(const auto& e:links[i]) if(left[e.a].visible)
          temp[e.b].add(left[e.a],e);
        temp.swap(left);
      }
      for(int i=prior(start);;i=prior(i)) {
        temp.assign(sets[i].size(),{});
        for(const auto& e:links[i]) if(right[e.b].visible)
          temp[e.a].add(right[e.b],e);
        temp.swap(right);
        if(!i) break;
      }
      for(U x=0;x<sets[0].size();++x) {
        marginal[x].visible+=left[x].visible*right[x].visible;
        marginal[x].hidden+=left[x].hidden*right[x].hidden;
        marginal[x].full+=left[x].full*right[x].full;
      }
    }
  }
};
template<class Fn> void score(U n,U target,Fn weight) {
  U positive=0,above=0,tie=0;
  Wide all=0,square=0;
  Wide actual=weight(target);
  require(actual!=0,"excluded actual ship");
  for(U j=0;j<n;++j) {
    Wide x=weight(j);
    positive+=x!=0;
    above+=x>actual;
    tie+=x==actual;
    all+=x;
    require(all<(Wide(1)<<64),"squared total could overflow");
    square+=x*x;
  }
  std::cout<<','<<positive<<','<<above<<','<<tie<<','<<decimal(actual)<<','<<decimal(all)<<','<<decimal(square);
}
template<U W> void test(Ship& ship,std::ostream& example,bool from_seed=false) {
  const auto& g=ship.g;
  const int p=g.p,k=g.k,d=g.slots();
  using Cycle=typename Rebuild<W>::Cycle;
  const rlife::llsss::rows::Order order(rlife::llsss::Geometry::parse(
      std::to_string(k)+"c"+std::to_string(p)+"-f2b"));
  auto holder=std::make_unique<Cycle>(order,rlife::llsss::RuleTable::parse(ship.rule),
                                    rlife::llsss::EdgeMode(g.mirror),g.w,false,Join::Standard);
  auto& cycle=*holder;
  std::unique_ptr<OddCounts<512>> segments;
  if constexpr(W==512) segments=std::make_unique<OddCounts<512>>(cycle.table,g);
  Rebuild<W> recover(cycle,g);
  typename Cycle::Payload initial;
  Ring ring(g);
  auto& path=ship.path;
  U start=from_seed?1898:2*p;
  if(from_seed) {
    auto s=seed("A");
    require(ship.end==2136 && std::equal(s.path.begin(),s.path.end(),path.data()+start-16),"wrong A past");
    std::copy(s.domain.begin(),s.domain.end(),initial.begin());
  } else require(cycle.begin(path.data()+2*p,initial,SIZE_MAX),"start");
  std::vector<typename Cycle::State> frame(ship.end+2*p+1);
  cycle.load(frame[start],initial);
  for(U h=start;h<=ship.end+2*p;++h) {
    Row* t=path.data()+h;
    require(g.valid(t[-2*p],t[-p],t[0],t[-d]),"broken physical trajectory");
    auto restored=recover.build(t);
    require(restored,"lost ship on reset");
    Domains old, fresh;
    int root=(h-start)%p;
    Word minus=0,plus=0,adj=0,prod=1,all=0;
    for(int j=0;j<d;++j) {
      old[j]=*frame[h].lists[(root+j)%p];
      fresh[j]=*restored->lists[j];
      for(auto list:{old[j],fresh[j]})
        require(std::ranges::binary_search(list,t[j]),"missing real row");
      for(auto x:old[j]) minus+=!std::ranges::binary_search(fresh[j],x);
      for(auto x:fresh[j]) plus+=!std::ranges::binary_search(old[j],x);
      prod*=old[j].size();all+=old[j].size();
    }
    for(int j=0;j<d;++j) adj+=old[j].size()*old[(j+k)%d].size();
    ring.prepare(cycle.table,t,old);
    ring.count(old);
    ring.short_counts(cycle.table,t,old);
    if(p<3*k) {
      bool show=ship.name=="b36s245-3c8-w20even-span2120" && (h==1863 || h==1898 || h==1922);
      Weights fast(cycle.table,t,p,k,old[d-k],old[k]);
      if constexpr(W==512) {
        Weights segmented(*segments,t,p,k,old[d-k],old[k]);
        for(U i=0;i<old[0].size();++i)
          require(segmented(old[0][i]).short_path()==ring.local[d-k+1][i],"wide count disagreement");
      }
      for(U i=0;i<old[0].size();++i) {
        auto m=fast(old[0][i]);
        if(show) fragments::csv(example,start,h,old[0][i],t[0]==old[0][i],
             std::ranges::binary_search(fresh[0],old[0][i]),m.inverse,m.distinct,m.outgoing,
             m.incoming,m.weighted,m.short_path(),ring.marginal[i].visible,decimal(ring.marginal[i].full));
        require(m.inverse==ring.inverse[0][i] && m.outgoing==ring.outgoing[i] &&
                m.incoming==ring.incoming[i] && m.distinct==ring.preimages[i] &&
                m.short_path()==ring.local[d-k+1][i],"incorrect factored mass");
      }
    }
    U at=std::ranges::lower_bound(old[0],t[0])-old[0].begin();
    std::cout<<ship.name<<','<<start<<','<<h<<','<<ship.end<<','<<t[0]<<','<<at<<','<<old[0].size()
             <<','<<fresh[0].size()<<','<<minus<<','<<plus<<','<<adj<<','<<prod<<','<<all;
    auto report=[&](auto weight){score(old[0].size(),at,weight);};
    report([&](U j){return 1U<<(g.w-std::popcount(old[0][j]));});
    report([&](U j){return 1U<<(2*(g.w-std::popcount(old[0][j])));});
    report([&](U j){return 1U<<(g.w-std::popcount(U(t[-p]^old[0][j])));});
    report([&](U j){return ring.preimages[j];});
    report([&](U j){return ring.outgoing[j];});
    report([&](U j){return ring.incoming[j];});
    report([&](U j){return ring.outgoing[j]*ring.incoming[j];});
    report([&](U j){return ring.outgoing[j]*ring.preimages[j];});
    for(int r=0;r<5;++r)
      report([&](U j){return r<d?ring.local[r][j]:ring.marginal[j].full;});
    report([&](U j){return ring.adjacent[j];});
    report([&](U j){return ring.marginal[j].visible;});
    report([&](U j){return ring.marginal[j].hidden;});
    report([&](U j){return ring.marginal[j].full;});
    std::cout<<'\n';
    if(h<ship.end+2*p)
      require(cycle.extend(t,root,SIZE_MAX,frame[h],frame[h+1],*t),"lost path");
  }
}
}
int main(int argc,char** argv) {
  require(argc>2,"expected examples.csv and flattened .rows from ships.py");
  std::ofstream example;
  example.exceptions(std::ios::badbit|std::ios::failbit);
  example.open(argv[1]);
  example<<"start,h,x,reference,rebuilt,inverse,distinct,out,in,weighted,short,visible,full\n";
  std::cout<<"ship,start,h,end,row,index,n,reset,removed,extra,edges,product,total_values";
  for(auto model:{"half","quarter","persist","distinct","out","in","pair","distinct_out",
                  "r0","r1","r2","r3","r4","neighbors","visible","hidden","full"})
    for(auto field:{"positive","above","tie","true","total","square"}) std::cout<<','<<model<<'_'<<field;
  std::cout<<'\n';
  for(int i=2;i<argc;++i) {
    Ship ship(argv[i]);
    std::cerr<<ship.name<<'\n';
    switch(ship.g.w) {
      case 8:test<4>(ship,example);break;
      case 10:
        test<16>(ship,example);
        if(ship.name=="b36s245-3c8-w20even-span2120") test<16>(ship,example,true);
        break;
      case 11:test<32>(ship,example);break;
      case 12:test<64>(ship,example);break;
      case 15:test<512>(ship,example);break;
      default:throw std::runtime_error("unexpected ship width");
    }
  }
}
