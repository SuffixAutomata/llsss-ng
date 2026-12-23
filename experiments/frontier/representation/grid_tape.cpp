// Measure a nested first pass without executing it. Prices outside the
// recorded trie are bounded using the number of points that left it.
#include "grid.hpp"
#include "receipts.hpp"
#include "prefix_costs.hpp"
#include "grid_groups.hpp"
#include "mass_count.hpp"
#include "features.hpp"

namespace {
using namespace repr;
using namespace repr::grid;
using Cycle=rlife::llsss::rows::ProjectedCycle<16>;
constexpr std::array labels={"equal","count","square"};
using Path=std::array<Interval,labels.size()>;
struct Detail {
  std::ofstream costs,turns,groups;
  void open(const std::string& dir) {
    for(auto s:{&costs,&turns,&groups}) s->exceptions(std::ios::badbit|std::ios::failbit);
    costs.open(dir+"/prefix_costs.csv");
    turns.open(dir+"/turns.csv");
    groups.open(dir+"/grid_groups.csv");
    PrefixCosts::header(costs);
    PrefixCosts::turns_header(turns);
    Groups::header(groups);
  }
  void close() {
    if(costs.is_open()) {costs.close();turns.close();groups.close();}
  }
};
struct Bill {
  Word known=0,exits=0,priced=0,trials=0,confirmed=0,caps=0,probes=0,ship=0;
  void add(const Bill& b,Word scale=1) {
    known+=scale*b.known;exits+=scale*b.exits;priced+=scale*b.priced;trials+=scale*b.trials;
    confirmed+=scale*b.confirmed;caps+=scale*b.caps;probes+=scale*b.probes;ship+=scale*b.ship;
  }
};
struct Survey {
  std::array<Bill,46> first{},large{},weighted{};
  std::array<Word,bins> possible{};
  Word unknown=0;
  std::vector<Interval> hits;
  void price(Interval a,Bill b,U rest=0) {
    const U need=a.sure(),level=a.first();
    require(level<=need,"unrepresented guaranteed branch");
    first[level].add(b);
    large[need].add(b);
    weighted[need].add(b,a.m);
    if(rest) {
      unknown+=rest*a.m;
      for(U j=level;j<bins;++j) possible[j]+=rest*a.count(unit>>j);
    }
    if(b.confirmed && a.m) hits.push_back(a);
  }
  void print(const std::string& tag,const std::string& name) const {
    Cover cover;
    Bill chosen,required;
    Word accumulated=0,bound=0;
    for(U b=0;b<bins;++b) {
      Word width=Word(1)<<b,step=unit>>b;
      chosen.add(first[b]);
      required.add(large[b]);
      Bill mean;
      mean.add(required,step);
      for(U j=b+1;j<46;++j) mean.add(weighted[j]);
      Word union_size=cover.count(hits,step);
      const auto generation=chosen.known+chosen.exits;
      accumulated+=generation;
      bound+=generation+possible[b];
      require(generation+possible[b]<=24*width &&
              mean.known+mean.exits+unknown<=24*unit,"work bound violated");
      require(required.confirmed<=chosen.confirmed && (!required.confirmed || union_size==step),
              "lost guaranteed trial");
      fragments::csv(std::cout,tag,name,b,step,required.trials,required.confirmed,required.ship,
        chosen.known,chosen.exits,possible[b],chosen.priced,chosen.trials,chosen.confirmed,
        chosen.caps,chosen.probes,chosen.ship,accumulated,bound,
        mean.known,mean.exits,unknown,mean.priced,mean.trials,mean.confirmed,mean.caps,
        mean.probes,mean.ship,union_size);
    }
  }
};
struct Replay {
  const rlife::llsss::rows::Order order{rlife::llsss::Geometry::parse("3c8-f2b")};
  const Cycle cycle{order,rlife::llsss::RuleTable::parse("B36/S245"),rlife::llsss::EdgeMode::Even,10,false};
  const Counts10 counts{cycle.table};
  const std::vector<Trial> input;
  const List bound;
  const U ref;
  std::array<Survey,labels.size()> tests;
  std::array<receipts::Check,labels.size()> handled;
  std::array<Groups,labels.size()> groups;
  PrefixCosts suffix;
  Cycle::Payload payload;
  std::array<Cycle::State,25> stack;
  std::array<std::array<Word,1024>,24> scores;
  std::vector<std::array<Mass,1024>> detail{24};
  std::array<Row,40> path{};
  Row* root=path.data()+16;
  explicit Replay(const std::string& f,const Record& s):input(trials(f)),bound(s.bound),ref(reference(f,input)) {
    std::copy(s.path.begin(),s.path.end(),path.begin());
    std::copy(s.domain.begin(),s.domain.end(),payload.begin());
    cycle.load(stack[0],payload);
  }
  void walk(U h,U lo,U hi,Path paid,bool matching) {
    Bill bill{};
    bill.known=h!=0;
    if(h==24) {
      require(lo+1==hi,"duplicate trial");
      auto& x=input[lo];
      bill.trials=1;bill.confirmed=x.alive && !x.capped;bill.caps=x.capped;
      bill.probes=x.probe;bill.ship=lo==ref;
      for(U i=0;i<tests.size();++i) {
        tests[i].price(paid[i],bill);
        handled[i].observe(lo,paid[i]);
        groups[i].observe(lo,paid[i]);
      }
      return;
    }
    auto& state=stack[h];
    auto& list=*state.lists[h%8];
    matching=matching && h<bound.size();
    Rows options(matching?std::ranges::lower_bound(list,bound[h]):list.begin(),list.end());
    require(!options.empty(),"empty archived list");
    bill.priced=options.size()>1?options.size():0;
    for(U i=0;i<tests.size();++i) tests[i].price(paid[i],bill);
    // An interval of length zero can lie under an earlier selected
    // prefix. Still count all unscored work below that earlier cut.
    suffix.prefix(h,lo,hi,paid,options.size(),input);
    Capacity capacity(counts,root+h,state,h);
    auto& price=scores[h];
    Word sum=0;
    Wide square=0;
    if(options.size()==1) {
      sum=price[options.front()]=1;square=1;
    } else {
      Weights weight(counts,root+h,8,3,*state.lists[(h+2)%8],*state.lists[(h+3)%8]);
      for(auto x:options) {
        detail[h][x]=weight(x);
        Word value=price[x]=detail[h][x].short_path();
        sum+=value;square+=Wide(value)*value;
      }
    }
    require(sum,"empty count at a known ancestor");
    Divider uniform(paid[0]),simple(paid[1]),strong(paid[2]);
    U a=lo;
    for(Row x:options) {
      U b=a;
      while(b<hi && input[b].path[h]==x) ++b;
      Word w=price[x];
      Path child{uniform.take(1,options.size()),simple.take(w,sum),strong.take(Wide(w)*w,square)};
      suffix.edge(h,child,a,b==a?capacity.bound(detail[h][x],h):0);
      if(b==a) {
        Bill exit{};exit.exits=1;
        for(U i=0;i<tests.size();++i) tests[i].price(child[i],exit,23-h);
      } else {
        const auto before=suffix.layer;
        require(cycle.extend(root+h,h%8,SIZE_MAX,state,stack[h+1],x),"lost observed choice");
        walk(h+1,a,b,child,matching && x==bound[h]);
        if(options.size()>1) suffix.check(h,capacity,detail[h][x],before);
      }
      a=b;
    }
    require(a==hi,"missed child");
  }
  void run(const std::string& f,Detail& extra) {
    walk(0,0,input.size(),{},true);
    receipts::reconstruct(input,path.data(),order,cycle.table);
    if(extra.costs.is_open()) {
      suffix.report(extra.costs,f,input,ref);
      suffix.turns(extra.turns,f,ref);
      Groups{}.report(extra.groups,f,"all",input,ref);
      for(U i=0;i<tests.size();++i) groups[i].report(extra.groups,f,labels[i],input,ref);
    }
    for(U i=0;i<tests.size();++i) {
      handled[i].run(input,f,labels[i]);
      tests[i].print(f,labels[i]);
    }
  }
};
}
int main(int argc,char** argv) {
  Detail extra;
  int start=1;
  if(argc>3 && std::string_view(argv[1])=="--details") {
    extra.open(argv[2]);
    start=3;
  }
  require(argc>start,"expected [--details directory] A or B");
  std::cout<<"family,policy,b,step,guaranteed,guaranteed_good,guaranteed_ship,known,exits,unseen,priced,"
    "trials,confirmed,caps,probes,reference,repeat_low,repeat_high,mean_known,mean_exits,mean_unseen,"
    "mean_priced,mean_trials,mean_confirmed,mean_caps,mean_probes,mean_ship,hit_phases\n";
  for(int j=start;j<argc;++j) Replay(argv[j],seed(argv[j])).run(argv[j],extra);
  extra.close();
}
