// Comparing an altered root state with an archived probe. Follow only
// the originally attempted choices, on their original prefixes. Record
// any new work that would be required, without taking it.
#include "rebuild.hpp"
#include "predictive.hpp"
#include "features.hpp"
#include <omp.h>

namespace {
using namespace repr;
using Cycle=Rebuild<16>::Cycle;
using State=Cycle::State;
struct Effects {
  Word n=0,old=0,common=0,active=0,changed=0,exact=0,changed_cost=0;
  Word pruned=0,missing=0,surplus=0,skipped=0,added=0,opened=0;
  Word witnessed=0,unsettled=0,uncharged=0,upper=0,shrunk=0,grew=0,stable=0;
  Word lost=0,newwork=0;
  void add(const Effects& v) {
    n+=v.n;old+=v.old;common+=v.common;active+=v.active;changed+=v.changed;
    exact+=v.exact;changed_cost+=v.changed_cost;pruned+=v.pruned;missing+=v.missing;
    surplus+=v.surplus;skipped+=v.skipped;added+=v.added;
    opened+=v.opened;witnessed+=v.witnessed;unsettled+=v.unsettled;
    uncharged+=v.uncharged;upper+=v.upper;shrunk+=v.shrunk;grew+=v.grew;stable+=v.stable;
    lost+=v.lost;newwork+=v.newwork;
  }
};
struct Pass {
  const Tape& t;
  const Cycle& cycle;
  const List& bound;
  Rebuild<16> op;
  predict::Block forward;
  Cycle::Payload lists;
  std::array<State,41> stack;
  std::array<Row,64> data;
  Row* const y=data.data()+24;
  Effects one;

  Pass(const Tape& tape,const Cycle& c,const Inverter& rule,const List& b)
      :t(tape),cycle(c),bound(b),op(c,rule.g),forward(rule) {}
  State* start(const Node& root,int mode) {
    if(mode<0) return op.build(y);
    forward.closure(y);
    // Keep selected original lists and drop all other domain corrections.
    // Propagate in the forward direction until all five links are unchanged.
    for(U j=0;j<5;++j) {
      auto xs=t.pool[root.dom[j]];
      if((mode>>j)&1) lists[j].assign(xs.begin(),xs.end());
      else lists[j]=forward.guess[j];
    }
    if(mode) {
      U same=0;
      for(U i=0;same<5;i=(i+3)%5) {
        auto& zs=lists[(i+3)%5];
        auto n=zs.size();
        std::erase_if(zs,[&](Row z){
          for(Row x:lists[i]) if(forward.table.edge(y,i,x,z)) return false;
          return true;
        });
        same=zs.size()==n?same+1:0;
      }
    }
    cycle.load(stack[0],lists);
    return &stack[0];
  }
  bool same(const State& at,const Node& ref) {
    bool smaller=false,bigger=false;
    for(U j=0;j<5;++j) {
      Rows xs=*at.lists[(ref.depth+j)%8];
      Rows ys=t.pool[ref.dom[j]];
      if(std::ranges::equal(xs,ys)) continue;
      smaller|=!std::includes(xs.begin(),xs.end(),ys.begin(),ys.end());
      bigger|=!std::includes(ys.begin(),ys.end(),xs.begin(),xs.end());
    }
    one.shrunk+=smaller;one.grew+=bigger;
    return !smaller&&!bigger;
  }
  void visit(U id,const State& s) {
    auto& a=t.nodes[id];
    if(same(s,a)) {
      // Equal inherited lists, path, lower bound and join imply the
      // original subtree is identical until the original stopping point.
      one.common+=a.cost;
      one.stable+=a.cost;
      one.witnessed+=a.status==Live;
      return;
    }
    ++one.active;
    U h=a.depth; // Relative to the original 24-row record.
    U k=h%8;
    auto xs=t.pool[a.dom[0]].subspan(a.skip,a.tried);
    Rows ys=*s.lists[k];
    if(a.bound) {
      require(bound.size()==24+h+a.bound,"bad bound position");
      auto z=bound[24+h];
      ys=ys.subspan(std::lower_bound(ys.begin(),ys.end(),z)-ys.begin());
    }
    U child=id+1,q=0;
    for(auto x:xs) {
      // Each accepted option has precisely one subsequent subtree,
      // except the final success, which has no following frame.
      bool down=child<a.next && t.nodes[child].row==x;
      bool winner=h==39 && a.status==Live && xs.back()==x;
      while(q<ys.size() && ys[q]<x) {++one.added;++q;}
      if(q==ys.size() || ys[q]!=x) {
        ++one.skipped;
      } else {
        ++q;++one.common;
        bool ok=cycle.extend(y+h,k,SIZE_MAX,s,stack[h+1],x);
        if(ok && down) visit(child,stack[h+1]);
        else if(ok && winner) ++one.witnessed;
        else if(ok) ++one.opened;
        else if(down || winner) ++one.pruned;
      }
      if(down) child=t.nodes[child].next;
    }
    require(child==a.next,"incomplete child traversal");
    if(a.status==Dead) one.added+=ys.size()-q;
  }
  void run(U id,int mode,Effects& dest) {
    one={};
    auto& a=t.nodes[id];
    auto& trial=t.input[a.parent];
    std::copy(trial.path.begin(),trial.path.end(),data.begin());
    auto root=start(a,mode);
    one.n=1;one.old=a.cost;
    if(root) {
      for(U j=0;j<5;++j) {
        Rows old=t.pool[a.dom[j]],now=*root->lists[j];
        require(mode<0 ? std::ranges::includes(old,now) : std::ranges::includes(now,old),
                "unexpected inclusion at the root");
      }
      visit(id,*root);
    }
    else ++one.missing;
    one.changed=one.active || one.missing;
    one.changed_cost=one.changed?a.cost:0;
    require(one.common<=a.cost && one.witnessed<=U(a.status==Live),"bad old prefix charge");
    one.lost=a.status==Live && !one.witnessed;
    one.surplus=one.added>0;
    one.newwork=one.opened>0;
    one.unsettled=one.added || one.opened || one.lost || a.status==Capped;
    one.exact=!one.unsettled;
    one.upper=one.unsettled?8192:one.common;
    if(one.unsettled) one.uncharged=a.cost;
    // Domain counts can change which optional joins run. Test the
    // direction on the original cut, measure both signs below it.
    if(mode==31) require(!one.changed,"full list control changed");
    dest.add(one);
  }
};
void run(std::string f,U stride) {
  auto src=sources("E20").front();
  auto table=table_for(src);
  rlife::llsss::rows::Order order(rlife::llsss::Geometry::parse("3c8-f2b"));
  Cycle cycle(order,rlife::llsss::RuleTable::parse(src.rule),rlife::llsss::EdgeMode::Even,10,false);
  auto original=seed(f);
  Tape t(f);
  std::vector<U> roots;
  for(U i=0;i<t.nodes.size();i=t.nodes[i].next)
    if(!(mix(t.nodes[i].parent)&(stride-1))) roots.push_back(i);
  for(int mode:{-1,0,1,4,2,8,16,3,7,15,30,31}) {
    auto begin=Clock::now();
    std::vector<std::array<Effects,3>> all(omp_get_max_threads());
    #pragma omp parallel
    {
      auto& row=all[omp_get_thread_num()];
      Pass pass(t,cycle,*table,original.bound);
      #pragma omp for schedule(dynamic,256)
      for(U j=0;j<roots.size();++j) {
        U id=roots[j];
        pass.run(id,mode,row[t.nodes[id].status]);
      }
    }
    for(U j=0;j<3;++j) {
      Effects s;
      for(auto& a:all) s.add(a[j]);
      fragments::csv(std::cout,f,stride,mode,std::array{"dead","live","cap"}[j],
          s.n,s.old,s.changed,s.changed_cost,s.missing,s.active,s.shrunk,s.grew,s.stable,s.common,s.skipped,
          s.pruned,s.added,s.opened,s.surplus,s.newwork,s.witnessed,s.lost,s.exact,s.unsettled,s.uncharged,s.upper);
    }
    std::cout<<std::flush;
    std::cerr<<f<<' '<<mode<<" in "<<seconds(begin)<<"s\n";
  }
}
}
int main(int argc,char** argv) {
  require(argc>=3,"difference stride A|B...");
  U stride=std::stoul(argv[1]);
  require(std::has_single_bit(stride),"stride should be power of two");
  std::cout<<"family,stride,mode,status,records,old,changed,changed_old,empty,different_frames,smaller_frames,larger_frames,"
      "same_subtree_choices,common_choices,skipped,pruned,extra_choices,extra_children,records_extra,records_opened,"
      "witnessed,lost,exact,unknown,unknown_old,upper\n";
  for(int j=2;j<argc;++j) run(argv[j],stride);
}
