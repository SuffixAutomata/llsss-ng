// What is visible to an ordering policy that has only the five current
// lists and pair links? Use no future lookahead inside this relaxation.
#include "section.hpp"
#include <omp.h>

namespace {
using namespace repr;
enum Mode : U { Chrono, Raw, Static, Uniform, Minimum, Center, Ideal, Modes };
constexpr const char* names[Modes]={"chronological","lists","marginals","cycle","conditional","split","oracle"};
struct Total {
  Word prices[Modes]{},labels[Modes]{},roots=0,entries=0,bounds=0,cycles=0,paths=0,
       direct=0,retained=0,both=0,first=0,chrono=0,chrono_edges=0,best=0,pairs=0,edges=0,matrices=0,maxcycles=0;
  void add(const Total& a) {
    for(U i=0;i<Modes;++i) { prices[i]+=a.prices[i];labels[i]+=a.labels[i]; }
    roots+=a.roots;entries+=a.entries;bounds+=a.bounds;cycles+=a.cycles;paths+=a.paths;
    direct+=a.direct;retained+=a.retained;both+=a.both;
    first+=a.first;chrono+=a.chrono;chrono_edges+=a.chrono_edges;best+=a.best;
    pairs+=a.pairs;edges+=a.edges;matrices+=a.matrices;
    maxcycles=std::max(maxcycles,a.maxcycles);
  }
};
struct Group {
  std::array<U,Modes> prices{},labels{},scores{};
};
struct Partition {
  std::vector<U> ids,sample;
  std::vector<Group> groups;
};
struct Audit {
  Ring graph;
  std::array<Partition,32> by;
  std::vector<U> keys,slot;
  std::vector<Group> sum;
  Word volume[32],cost[32];
  U move[32];
  // Build all projections of the actual T block via keys (parent, value).
  void partition(const Section& s) {
    U n=s.seen.size();
    require(n && n<(1U<<21),"projection key too large");
    U size=std::bit_ceil(3*n);
    keys.resize(size);slot.resize(size);
    for(U m=0;m<32;++m) {
      auto& q=by[m];
      q.sample.clear();q.ids.resize(n);
      if(!m) {
        q.sample.push_back(0);
        std::fill(q.ids.begin(),q.ids.end(),0);
      } else {
        U v=std::countr_zero(m);
        auto& prev=by[m&(m-1)];
        std::fill(keys.begin(),keys.end(),none);
        for(U x=0;x<n;++x) {
          U key=prev.ids[x]*1024+s.seen[x][v];
          U j=mix(key)&(size-1);
          while(keys[j]!=none && keys[j]!=key) j=(j+1)&(size-1);
          if(keys[j]==none) {
            keys[j]=key;slot[j]=q.sample.size();
            q.sample.push_back(x);
          }
          q.ids[x]=slot[j];
        }
      }
      q.groups.resize(q.sample.size());
      volume[m]=graph.projection(m);
      require(q.sample.size()<=volume[m],"observed block too large");
    }
    require(by.back().groups.size()==n,"duplicate block");
    std::fill(by.back().groups.begin(),by.back().groups.end(),Group{});
    cost[31]=0;
    for(int m=30;m>=0;--m) {
      cost[m]=~Word(0);
      for(U i=0;i<5;++i) if(!(m>>i&1)) {
        U child=m|(1U<<i);
        auto a=volume[child]+cost[child];
        if(a<cost[m]) {cost[m]=a;move[m]=i;}
      }
    }
  }
  static U around(U m,U i) {
    if(!m) return 0;
    U score=0;
    for(U j=backward(i);!(m>>j&1);j=backward(j)) ++score;
    U extra=0;
    for(U j=forward(i);!(m>>j&1);j=forward(j)) ++extra;
    return std::max(score,extra);
  }
  void measure(const Section& s,U h,Total& ans) {
    graph.make(s,h);
    partition(s);
    for(auto& v:s.tried) {
      bool ok=graph.member(s.seen[v.path],(1U<<v.pos)-1,v.pos,v.x);
      ans.direct+=v.direct;ans.retained+=ok;ans.both+=(ok && v.direct);
    }
    for(int m=30;m>=0;--m) {
      auto& p=by[m];
      for(auto& g:p.groups) g.scores.fill(none);
      for(U i=0;i<5;++i) if(!(m>>i&1)) {
        auto& q=by[m|(1U<<i)];
        sum.assign(p.groups.size(),Group{});
        for(U j=0;j<q.groups.size();++j) {
          auto& dest=sum[p.ids[q.sample[j]]];
          auto& src=q.groups[j];
          for(U k=0;k<Modes;++k) {
            dest.prices[k]+=src.prices[k];dest.labels[k]+=1+src.labels[k];
          }
        }
        U radius=around(m,i);
        for(U j=0;j<p.groups.size();++j) {
          auto& dest=p.groups[j];
          U allowed=graph.supported(s.seen[p.sample[j]],m,i);
          require(allowed && allowed<=graph.n[i],"bad conditional count");
          U price=sum[j].prices[Ideal]+allowed;
          U scores[]={i,graph.n[i],graph.size[i],U(i!=move[m]),allowed,
                      allowed*8+radius,price};
          for(U k=0;k<Modes;++k) if(scores[k]<dest.scores[k]) {
            dest.scores[k]=scores[k];
            dest.prices[k]=sum[j].prices[k]+allowed;
            dest.labels[k]=sum[j].labels[k];
          }
        }
      }
    }
    auto& root=by[0].groups[0];
    require(root.labels[Chrono]==s.labels,"chronological trie mismatch");
    for(U k=0;k<Modes;++k) {
      require(root.labels[k]<=root.prices[k] && root.prices[k]>=root.prices[Ideal],"bad projected prices");
      ans.prices[k]+=root.prices[k];ans.labels[k]+=root.labels[k];
    }
    ++ans.roots;
    ans.first+=graph.n[0];ans.entries+=std::accumulate(graph.n.begin(),graph.n.end(),0U);
    ans.bounds+=std::accumulate(graph.size.begin(),graph.size.end(),0U);
    ans.pairs+=graph.pairs;ans.edges+=graph.edges;ans.matrices+=graph.compositions;
    ans.cycles+=volume[31];ans.paths+=s.seen.size();
    ans.chrono+=s.chrono;ans.chrono_edges+=s.labels;ans.best+=cost[0];
    ans.maxcycles=std::max(ans.maxcycles,volume[31]);
  }
};
}
int main(int argc,char** argv) {
  require(argc==2,"sections A|B");
  std::string f=argv[1];
  auto data=trials(f);
  auto r=seed(f);
  std::cout<<"h,roots,paths,cycles,max_cycles,cycle_optimal,first,entries,supported,pairs,edges,"
             "composed_cells,projected,projected_labels,direct,retained,both";
  for(auto name:names) std::cout<<','<<name<<','<<name<<"_labels";
  std::cout<<'\n';
  for(U h:{4,9,14,19}) {
    auto [start,ends]=Section::ranges(data,h);
    auto begin=Clock::now();
    std::vector<Total> partial(omp_get_max_threads());
    #pragma omp parallel
    {
      Section section(r);
      Audit audit;
      auto& summary=partial[omp_get_thread_num()];
      #pragma omp for schedule(dynamic,32)
      for(U j=0;j<start.size()-1;++j) {
        section.open(data,h,std::span(ends).subspan(start[j],start[j+1]-start[j]));
        audit.measure(section,h,summary);
      }
    }
    Total a;
    for(auto& x:partial) a.add(x);
    require(a.paths==ends.size(),"wrong block total");
    std::cout<<h<<','<<a.roots<<','<<a.paths<<','<<a.cycles<<','<<a.maxcycles<<','<<a.best<<','
             <<a.first<<','<<a.entries<<','<<a.bounds<<','<<a.pairs<<','<<a.edges<<','<<a.matrices<<','
             <<a.chrono<<','<<a.chrono_edges<<','<<a.direct<<','<<a.retained<<','<<a.both;
    require(a.both>=a.chrono_edges && a.retained<=a.prices[Chrono],"conditioning mismatch");
    for(U i=0;i<Modes;++i) std::cout<<','<<a.prices[i]<<','<<a.labels[i];
    std::cout<<'\n'<<std::flush;
    std::cerr<<f<<' '<<h<<" in "<<seconds(begin)<<"s\n";
  }
}
