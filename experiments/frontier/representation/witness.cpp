// Test cross-incidence between the archived T roots and all their
// recorded successful continuation words. No trial or extension search.
#include "deduction.hpp"
#include <omp.h>
#include <cstring>

namespace {
using namespace repr;
struct Sample {
  U trial;
  std::array<Row,64> path;
  const Row* suffix() const {return path.data()+24;}
};
struct Input {
  std::vector<Trial> t;
  Pool pool;
  std::vector<DomainIds> dom;
  std::vector<Sample> words;
  Record root;
  U width;
  explicit Input(std::string tag):root(seed(tag)) {
    Tape tape(tag);
    width=(tape.input.size()+63)/64;
    for(U i=0;i<tape.nodes.size();) {
      const auto& node=tape.nodes[i];
      require(node.depth==0 && node.parent==dom.size(),"trial index mismatch");
      dom.push_back(node.dom);
      if(node.status==Live) {
        auto& s=words.emplace_back();
        s.trial=node.parent;
        std::copy_n(tape.input[s.trial].path.begin(),24,s.path.begin());
        U j=node.next-1,child=none;
        for(int depth=39;depth>=0;--depth) {
          auto& v=tape.nodes[j];
          require(v.depth==depth && v.status==Live && v.tried,"wrong positive spine");
          auto list=tape.pool[v.dom[0]];
          U k=v.skip+v.tried-1;
          require(k<list.size(),"bad spine symbol");
          s.path[24+depth]=list[k];
          if(child!=none) require(s.path[24+depth]==tape.nodes[child].row,"wrong node");
          child=j;
          j=v.parent;
        }
        require(j==s.trial,"wrong probe root");
      }
      i=node.next;
    }
    t=std::move(tape.input);
    pool=std::move(tape.pool);
    require(t.size()==dom.size(),"incomplete tape");
  }
};
struct Index {
  U width;
  std::array<std::vector<Word>,5> v;
  explicit Index(U n):width(n) {for(auto& a:v) a.resize(1024*width);}
  Word* get(U h,U x) {return v[h].data()+x*width;}
  void fill(const Table& table,const Input& data,bool domain) {
    #pragma omp parallel for schedule(dynamic,64)
    for(U k=0;k<width;++k) for(U i=k*64;i<data.t.size() && i<(k+1)*64;++i) {
      const Row* y=data.t[i].path.data()+24;
      Word bit=Word(1)<<(i%64);
      for(int j=0;j<5;++j) {
        auto add=[&](Row x){get(j,x)[k]|=bit;};
        if(domain) for(auto x:data.pool[data.dom[i][j]]) add(x);
        else table.enumerate(y[j-16],y[j-8],y[j-5],add);
      }
    }
  }
};
struct Hits {
  Word pairs[17]{},shared[17]{},max_other[17]{};
  Word costs[17]{},earlier[17]{},later[17]{},ancestor[17]{},late_work[17]{},died[17]{},stopped[17]{};
  Word common[17][17]{};
};
void check(std::string tag) {
  Input data(tag);
  auto table=make_table();
  auto start=Clock::now();
  for(auto& x:data.words) {
    auto y=x.suffix();
    for(int j=0;j<40;++j)
      require(table.evolve(y[j-16],y[j-8],y[j])==y[j-5],"incorrect recorded witness");
  }
  std::cout<<"index,h,queries,targets,pairs,queries_shared,max_other,other_cost,earlier,earlier_cost,"
             "later,same16,dead,capped";
  for(U j=0;j<=16;++j) std::cout<<",prefix"<<j;
  std::cout<<'\n';
  for(bool domain:{false,true}) {
    Index index(data.width);
    index.fill(table,data,domain);
    std::cerr<<tag<<" "<<domain<<" built in "<<seconds(start)<<"s\n";
    std::vector<Hits> all(omp_get_max_threads());
    #pragma omp parallel
    {
      auto& a=all[omp_get_thread_num()];
      #pragma omp for schedule(dynamic,32)
      for(auto& word:data.words) {
        U owner=word.trial;
        auto z=word.suffix();
        U seen[17]{};
        Word* list[5];
        for(U h=0;h<5;++h) {
          list[h]=index.get(h,z[h]);
          require(list[h][owner/64]>>(owner%64)&1,"lost original");
        }
        for(U k=0;k<data.width;++k) {
          Word v=list[0][k];
          seen[1]+=std::popcount(v);
          for(U j=1;j<5 && v;++j) {
            v&=list[j][k];seen[j+1]+=std::popcount(v);
          }
          while(v) {
            U i=k*64+std::countr_zero(v);v&=v-1;
            const auto& other=data.t[i];
            auto y=other.path.data()+24;
            auto value=[&](int j){return j<0 ? y[j] : z[j];};
            U common=std::mismatch(other.path.begin(),other.path.end(),word.path.begin()).first-other.path.begin();
            require(i==owner || common<=16,"sharing in fewer than eight differing rows");
            U h=5;
            for(;;) {
              if(h>5) ++seen[h];
              if(i!=owner) {
                a.earlier[h]+=owner<i;
                a.later[h]+=owner>i;
                a.costs[h]+=other.probe;
                if(owner<i) a.late_work[h]+=other.probe;
                a.ancestor[h]+=common==16;
                ++a.common[h][common];
                a.died[h]+=!other.alive;
                a.stopped[h]+=other.capped;
              }
              if(h==16) break;
              int j=h;
              if(table.evolve(value(j-16),value(j-8),z[j])!=z[j-5]) break;
              ++h;
            }
          }
        }
        for(U j=1;j<=16;++j) {
          require(seen[j],"missing original lift");
          a.pairs[j]+=seen[j]-1;
          a.shared[j]+=seen[j]>1;
          a.max_other[j]=std::max(a.max_other[j],Word(seen[j]-1));
        }
      }
    }
    for(U j=1;j<=16;++j) {
      auto sum=[&](auto get) {
        Word n=0;
        for(auto& a:all) n+=get(a);
        return n;
      };
      Word largest=0;
      for(auto& a:all) largest=std::max(largest,a.max_other[j]);
      std::cout<<(domain?"lists":"physical")<<','<<j<<','<<data.words.size()<<','<<data.t.size()
               <<','<<sum([&](auto& a){return a.pairs[j];})<<','<<sum([&](auto& a){return a.shared[j];})
               <<','<<largest;
      if(j>=5) {
        for(auto m:{&Hits::costs,&Hits::earlier,&Hits::late_work,&Hits::later,
                    &Hits::ancestor,&Hits::died,&Hits::stopped})
          std::cout<<','<<sum([&](auto& a){return (a.*m)[j];});
        for(U k=0;k<=16;++k) std::cout<<','<<sum([&](auto& a){return a.common[j][k];});
      } else std::cout<<std::string(24,',');
      std::cout<<'\n';
    }
    std::cout<<std::flush;
    std::cerr<<tag<<" checked after "<<seconds(start)<<"s\n";
  }
}
}
int main(int argc,char** argv) {
  require(argc==2,"witness A|B");
  check(argv[1]);
}
