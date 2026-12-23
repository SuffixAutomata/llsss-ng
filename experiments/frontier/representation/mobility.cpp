// A completed 40-row probe may suggest where to spend the next one.
// Freeze the trial roster, and reveal outcomes only at the time of use.
#include "mobility.hpp"
#include <omp.h>

namespace {
using namespace repr;
struct Benefit {
  Word confirmed=0,cost=0;
  void add(const Trial& t) {
    confirmed+=verified(t);cost+=t.probe;
  }
};
struct Calibration {
  std::vector<Benefit> bins=std::vector<Benefit>(32*64*11*11);
  Benefit base;
  U index(const Feature& a) const {
    U c=std::min(31U,U(std::bit_width(a.cycles)));
    U d=std::bit_width(a.product);
    return ((c*64+d)*11+(std::bit_width(a.sizes[0])-1))*11+
           (std::bit_width(*std::max_element(a.sizes.begin(),a.sizes.end()))-1);
  }
  explicit Calibration(const std::string& train) {
    auto sample=trials(train);
    auto feat=load<Feature>(scratch(train)+".features");
    require(sample.size()==feat.size(),"bad training sample");
    for(U i=0;i<sample.size();++i) {
      base.add(sample[i]);bins.at(index(feat[i])).add(sample[i]);
    }
  }
  double score(const Feature& a) const {
    auto& row=bins.at(index(a));
    double prior=4096.0;
    return (row.confirmed+prior*base.confirmed/base.cost)/(row.cost+prior);
  }
};
struct Order {
  std::string name;
  std::vector<U> sorted;
  explicit Order(std::string label,U n):name(std::move(label)),sorted(n) {
    std::iota(sorted.begin(),sorted.end(),0);
  }
  template<class F> void sort_by(F value,U replicate=0) {
    std::vector<Word> uniform(sorted.size());
    for(U j=0;j<sorted.size();++j) uniform[j]=mix(Word(replicate+1)<<32|j);
    std::sort(sorted.begin(),sorted.end(),[&](U a,U b) {
      auto x=value(a),y=value(b);
      return x==y?uniform[a]>uniform[b]:x>y;
    });
  }
};
struct Data {
  std::vector<Trial> t;
  std::vector<U> prefix;
  std::vector<Order> orders;
  U ref=none,folders=0,n=0;
  Word budget=0;
  explicit Data(const std::string& f,bool lag):t(fragments::observed(f,lag?"lag":"all")),prefix(t.size()),n(t.size()) {
    if(lag) {
      std::ranges::sort(t,{},&Trial::path);
      return;
    }
    ref=reference(f,t);
    auto features=load<Feature>(scratch(f)+".features");
    require(n==features.size(),"mismatched features");
    Calibration benefit(f=="A"?"B":"A");
    std::vector<double> yield(n);
    for(U i=0;i<n;++i) {
      budget+=t[i].probe;
      if(!i || !std::equal(t[i].path.begin(),t[i].path.begin()+16,t[i-1].path.begin())) ++folders;
      prefix[i]=folders-1;
      yield[i]=benefit.score(features[i]);
    }
    orders.emplace_back("lex",n);
    for(U i=0;i<4;++i) orders.emplace_back("random"+std::to_string(i),n);
    for(std::string name:{"product","cycles","calibrated"}) orders.emplace_back(name,n);
    #pragma omp parallel for schedule(dynamic)
    for(U h=1;h<orders.size();++h) {
      auto& o=orders[h];
      if(h<=4) o.sort_by([](U){return 0;},h-1);
      else if(h==5) o.sort_by([&](U i){return features[i].product;});
      else if(h==6) o.sort_by([&](U i){return features[i].cycles;});
      else o.sort_by([&](U i){return yield[i];});
    }
  }
  void evaluate(std::string name,const Incidence& g,const Order& order,std::ostream& out) const {
    std::vector<Byte> status(n),valid(folders),expanded(g.size());
    std::vector<U> todo;
    U cursor=0,pop=0,distinct=0,confirmed=0,caps=0,neighbors=0,positive=0;
    Word work=0,follow=0,ship=0;
    // Finish the pending trial that first crosses each budget.
    std::array<U,8> portions{1,10,50,100,250,500,900,1000};
    U fence=0;
    for(U step=1;step<=n;++step) {
      bool nearby=pop<todo.size();
      U x;
      if(nearby) x=todo[pop++];
      else {
        while(cursor<n && status[order.sorted[cursor]]) ++cursor;
        require(cursor<n,"missing evaluation");
        x=order.sorted[cursor++];
      }
      require(status[x]==nearby,"trial repeated");
      status[x]=2;
      // The label and probe cost are revealed here.
      const auto& a=t[x];
      work+=a.probe;
      if(nearby) {++neighbors;follow+=a.probe;}
      if(x==ref) ship=work;
      caps+=a.capped;
      if(verified(a)) {
        ++confirmed;positive+=nearby;
        auto& marked=valid[prefix[x]];
        if(!marked) {marked=1;++distinct;}
        for(U j:g.groups(x)) if(!expanded[j]) {
          expanded[j]=1;
          for(U y:g.list(j)) if(!status[y]) {
            status[y]=1;todo.push_back(y);
          }
        }
      }
      while(fence<portions.size() && work*1000>=budget*portions[fence] &&
            (portions[fence]!=1000 || step==n)) {
        out<<name<<','<<order.name<<','<<portions[fence++]<<','<<step<<','<<work<<','<<confirmed
           <<','<<caps<<','<<distinct<<','<<ship<<','<<neighbors<<','<<follow<<','<<positive<<'\n';
      }
    }
    require(work==budget && fence==portions.size(),"failed accounting");
  }
};
}
int main(int argc,char** argv) {
  require(argc==4,"mobility A|B all|lag stem");
  std::string f=argv[1],tag=argv[2],stem=argv[3];
  bool lag=tag=="lag";
  require(lag || tag=="all","bad population");
  auto start=Clock::now();
  Data data(f,lag);
  std::ofstream structure(stem+".mobility.csv"),policies;
  structure.exceptions(std::ios::failbit|std::ios::badbit);
  structure<<"move,positive,sites,active,components,largest,in32,ship_group,groups,incidences,pair_incidences,positive_pairs\n";
  if(!lag) {
    policies.exceptions(std::ios::failbit|std::ios::badbit);
    policies.open(stem+".follow.csv");
    policies<<"move,order,permille,trials,work,confirmed,caps,prefix16,ship_at,following,follow_cost,follow_confirmed\n";
  }
  auto selection=menu();
  std::vector<std::ostringstream> a(selection.size()),b(selection.size());
  #pragma omp parallel for schedule(dynamic,1)
  for(U j=0;j<selection.size();++j) {
    auto m=selection[j];
    auto g=Build(data.t).make(m);
    auto info=report(data.t,g,m.name,data.ref,false,a[j]);
    Connectivity live;
    if(!lag) {
      live=report(data.t,g,m.name,data.ref,true,a[j]);
      for(const auto& order:data.orders) data.evaluate(m.name,g,order,b[j]);
    }
    #pragma omp critical
    std::cerr<<f<<' '<<tag<<' '<<m.name<<" groups "<<info.components<<" positive "
             <<live.components<<" in "<<seconds(start)<<"s\n";
  }
  for(U i=0;i<a.size();++i) {
    structure<<a[i].str();
    if(!lag) policies<<b[i].str();
  }
}
