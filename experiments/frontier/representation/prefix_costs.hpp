#pragma once
// What if the grid stops at row H, and the ordinary generator takes
// over for the remaining rows through 24? Accumulate from the known
// prefix trie only, including all paid first exits from the trie.
#include "grid.hpp"
#include "capacity.hpp"
#include <sstream>

namespace repr::grid {
struct PrefixCosts {
  using Path=std::array<Interval,3>;
  enum Which:U {Prefixes,Productive,Trials,Confirmed,Caps,Probes,First,Reference,Before,After,Priced,Fields};
  using Bill=std::array<Word,Fields>;
  struct Family {
    Path path;
    U start,end,target;
    Bill bill{};
    Word generation=0,extra=0;
  };
  struct Charge {
    Path path;
    U price;
    bool edge;
    Word extra=0;
  };
  std::array<std::vector<Family>,4> family;
  std::array<std::vector<Charge>,16> above;
  Word all=0;
  std::array<Word,24> layer{};

  // The remaining generation work is known only as one total across
  // all the exits in the job. It cannot be charged independently to
  // every productive prefix when finding a lower bound on successes.
  Word unplaced(const std::string& tag,Word probes) const {
    std::ifstream source("experiments/frontier/search-results/engine/late/replay.csv");
    std::string s;
    std::getline(source,s);
    while(std::getline(source,s)) {
      std::replace(s.begin(),s.end(),',',' ');
      Word block,index,full,generated,known,kept,capped;
      std::istringstream in(s);
      require(bool(in>>block>>index>>full>>generated>>known>>kept>>capped),"ledger format");
      if(std::to_string(block)+"-"+std::to_string(index)==code(tag)) {
        require(full<Capacity::infinity && known==probes && full>=known+all &&
                generated==family[0].back().end,"mismatched replay total");
        return full-known-all;
      }
    }
    throw std::logic_error("missing original choice total");
  }

  static void turns_header(std::ostream& out) {
    out<<"family,h,policy,b,allocation,allowance,unplaced,points,prefixes,productive,"
          "possible,local,guaranteed,low,high,ref_possible,ref_guaranteed,ref_first\n";
  }
  void turns(std::ostream& out,const std::string& tag,U ref) const {
    Word probes=0;
    for(const auto& g:family[0]) probes+=g.bill[Probes];
    Word pool=unplaced(tag,probes);
    constexpr std::array names={"equal","count","square"};
    for(U i=0;i<family.size();++i) {
      U h=4*(i+1);
      for(U j=0;j<3;++j) for(U b:{6,8,10,12}) {
        Word step=unit>>b,q=unit/step;
        Word before=0;
        struct Exit {Word limit,points,rows;};
        std::vector<Exit> gaps;
        for(U d=0;d<h;++d) for(auto& e:above[d]) if(e.edge) {
          auto size=e.path[j].count(step);
          if(!size) continue;
          ++before;
          if(e.extra) gaps.push_back({e.extra,size,h-1-d});
        }
        std::vector<const Family*> chosen;
        for(auto& g:family[i]) if(g.path[j].count(step)) chosen.push_back(&g);
        for(bool scaled:{false,true}) for(Word budget:{128,512,2048,8192,32768,131072}) {
          Word points=0,positive=0,possible=0,certain=0,low=before,extra=0;
          U reaches=0,sure=0,correct=0;
          std::vector<Word> slack;
          for(auto e:gaps) extra+=std::min(e.limit,e.points*(e.rows+budget));
          for(auto g:chosen) {
            auto& w=g->bill;
            Word n=g->path[j].count(step);
            points+=n;
            Word limit=(scaled?n:1)*budget;
            Word cost=g->generation+w[First];
            low+=std::min(cost,limit);
            positive+=w[Productive];
            if(cost>limit) continue;
            extra+=std::min(g->extra,limit-cost);
            if(!w[Productive]) continue;
            ++possible;
            Word needed=limit-cost+1;
            if(needed>g->extra) ++certain;
            else slack.push_back(needed);
            if(w[Reference]) {
              reaches=1;
              sure=needed>std::min(g->extra,pool);
              correct=ref==g->target;
            }
          }
          std::sort(slack.begin(),slack.end());
          Word covered=possible,remain=pool;
          for(auto n:slack) {
            if(n>remain) break;
            remain-=n;--covered;
          }
          Word high=std::min(q*(h+budget),low+std::min(pool,extra));
          require(certain<=covered && covered<=positive && points<=q && low<=high,
                  "inconsistent bounded turns");
          out<<tag<<','<<h<<','<<names[j]<<','<<b<<','<<(scaled?"point":"prefix")<<','
             <<budget<<','<<pool<<','<<points<<','<<chosen.size()<<','<<positive<<','
             <<possible<<','<<certain<<','<<covered<<','<<low<<','<<high<<','
             <<reaches<<','<<sure<<','<<correct<<'\n';
        }
      }
    }
  }

  void prefix(U h,U start,U end,const Path& paid,U options,const std::vector<Trial>& input) {
    if(h<16 && options>1) above[h].push_back({paid,options,false});
    if(h && h<=16 && !(h%4)) {
      U target=start;
      while(target<end && (!input[target].alive || input[target].capped)) ++target;
      family[h/4-1].push_back({paid,start,end,target});
    }
    for(U i=0;i<family.size() && h>=4*(i+1);++i) {
      auto& g=family[i].back();
      require(start>=g.start && end<=g.end,"lost prefix owner");
      g.bill[After]+=options;
    }
    all+=options;
    layer[h]+=options;
  }
  void edge(U h,const Path& paid,U index,Word extra) {
    if(h<16) above[h].push_back({paid,1,true,extra});
    for(U i=0;i<family.size() && h>=4*(i+1);++i) {
      auto& g=family[i].back();
      if(index<=g.target) {
        ++g.generation;
        g.extra=std::min(g.extra+extra,Capacity::infinity);
      }
    }
  }
  void check(U h,const Capacity& capacity,const Mass& x,const std::array<Word,24>& before) const {
    Word accounted=0;
    for(U j=h+1;j<24;++j) {
      Word n=layer[j]-before[j];
      if(j-h<=10) require(n<=capacity.layer(x,j-h),"underpriced visible descendants");
      accounted+=n;
    }
    require(accounted<=capacity.bound(x,h),"underpriced known generation");
  }
  static void header(std::ostream& out) {
    out<<"family,h,policy,b,method,known_total,prefixes,productive,trials,confirmed,caps,"
          "probes,first,reference,before,after,priced\n";
    out<<std::setprecision(16);
  }

  void report(std::ostream& out,const std::string& tag,const std::vector<Trial>& input,U ref) {
    for(U i=0;i<family.size();++i) {
      U h=4*i+4;
      U pos=0;
      Bill total{};
      for(auto& g:family[i]) {
        auto& a=g.bill;
        require(g.start==pos && g.start<g.end,"gap in tape");
        a[Prefixes]=1;
        a[Reference]=g.start<=ref && ref<g.end;
        for(;pos<g.end;++pos) {
          auto& t=input[pos];
          if(!a[Confirmed]) a[First]+=t.probe;
          a[Trials]++;
          a[Probes]+=t.probe;
          a[Confirmed]+=t.alive && !t.capped;
          a[Caps]+=t.capped;
        }
        a[Productive]=bool(a[Confirmed]);
        require((g.target<g.end)==bool(a[Productive]) && g.generation<=a[After] &&
                (a[Productive] || g.generation==a[After]),"incorrect first hit");
        for(U k=0;k<Fields;++k) total[k]+=a[k];
      }
      require(pos==input.size(),"incomplete tape");
      for(U d=0;d<h;++d)
        for(auto& e:above[d]) total[e.edge?Before:Priced]+=e.price;
      require(total[Before]+total[After]==all,"generation mismatch");
      auto emit=[&](const char* policy,U b,const char* method,Word step,const auto& values) {
        out<<tag<<','<<h<<','<<policy<<','<<b<<','<<method<<','<<all;
        for(auto v:values) out<<','<<double(v)/double(step);
        out<<'\n';
      };
      emit("all",0,"all",1,total);
      for(U j=0;j<3;++j) for(U b=0;b<bins;++b) {
        constexpr std::array names={"equal","count","square"};
        Word step=unit>>b;
        Bill hard{},fixed{};
        std::array<Wide,Fields> mean{};
        auto add=[&](Interval a,U k,Word v) {
          hard[k]+=a.m>=step?v:0;
          fixed[k]+=a.count(step)?v:0;
          mean[k]+=Wide(v)*std::min(step,a.m);
        };
        for(U d=0;d<h;++d)
          for(auto& e:above[d]) add(e.path[j],e.edge?Before:Priced,e.price);
        for(auto& g:family[i])
          for(U k=0;k<Fields;++k) add(g.path[j],k,g.bill[k]);
        for(U k=0;k<Fields;++k)
          require(hard[k]<=fixed[k] && fixed[k]<=total[k] &&
                  Wide(hard[k])*step<=mean[k] && mean[k]<=Wide(total[k])*step,"bad price");
        require(fixed[Before]<=h*(unit/step) && mean[Before]<=h*unit,"width bound");
        emit(names[j],b,"cutoff",1,hard);
        emit(names[j],b,"fixed",1,fixed);
        emit(names[j],b,"mean",step,mean);
      }
    }
  }
};
} // namespace repr::grid
