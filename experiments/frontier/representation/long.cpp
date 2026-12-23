// Persistence in the union of archive snapshots. A descendant at a
// later depth is positive evidence only. Absence can mean unrecorded.
#include "walks.hpp"
#include "../fragments/artifact.hpp"

namespace {
using namespace repr;
// Keep the first saved payload per literal prefix. Missing outcomes and
// duplicates are counted separately. Never use the suffix of a later
// record to set a score at a cut.
struct Mark {
  U id, depth, remaining, final, ancestor4, ancestor8, ancestor16, ancestor24;
  U ancestor64, copies, reference, bound;
  Word product, cycles;
  Row n[5], variation[5], live, extent, occupied, changes;
  Row mirror, outside;
};
static_assert(sizeof(Mark)==96);
std::vector<Row> ship() {
  std::ifstream in(scratch("ships/b36s245-3c8-w20even-span2120.rows"));
  std::string line;
  require(bool(std::getline(in,line)),"missing reference");
  List path(16);
  Row x;
  while(in>>x) path.push_back(x);
  require(path.size()==2136,"bad reference");
  return path;
}
void run(std::string name,const std::string& dir) {
  fragments::Tree tree(dir+"/"+name+".bin");
  U height=tree.height();
  auto& g=tree.g;
  require(g.slots()==5,"requires five domains");
  U last=0;
  for(auto& r:tree.tips) last=std::max<U>(last,r.source);
  std::vector<Row> end(tree.edge.size());
  std::vector<U> leaves(tree.edge.size());
  std::vector<U> first;
  for(U k=0;k<tree.tips.size();++k) {
    auto& r=tree.tips[k];
    if(!k || r.id!=tree.tips[k-1].id) first.push_back(k);
    if(r.source==last) leaves[r.id]=1;
  }
  for(U h=height;h;--h) {
    for(U i=tree.level[h];i<tree.level[h+1];++i) {
      end[i]=std::max<U>(end[i],h);
      auto j=tree.edge[i].parent;
      end[j]=std::max(end[i],end[j]);
      leaves[j]+=leaves[i];
    }
  }
  auto target=ship();
  std::vector<U> reference(height+1,none);
  if(name=="E20") {
    reference[0]=0;
    for(U h=1;h<=height;++h)
      for(U i=tree.level[h];i<tree.level[h+1];++i)
        if(tree.edge[i].parent==reference[h-1] && tree.edge[i].value==target[h-1]) {
          reference[h]=i;
          break;
        }
  }
  std::vector<Mark> result(first.size());
  auto rule=make_table();
  #pragma omp parallel
  {
    Counter count(rule);
    #pragma omp for schedule(dynamic,4096)
    for(U k=0;k<first.size();++k) {
      auto& r=tree.tips[first[k]];
      auto& m=result[k];
      U i=m.id=r.id;
      auto h=m.depth=tree.depth(i);
      m.remaining=end[i]-h;
      m.final=leaves[i];
      m.bound=r.bound;
      m.reference=i==reference[h];
      m.copies=(k+1==first.size()?tree.tips.size():first[k+1])-first[k];
      auto y=tree.window(i);
      auto z=i;
      std::array<U*,5> a{&m.ancestor4,&m.ancestor8,&m.ancestor16,&m.ancestor24,&m.ancestor64};
      const U age[]={4,8,16,24,64};
      for(U j=0;j<5;++j) {
        z=tree.up(z,age[j]-(j?age[j-1]:0));
        *a[j]=z;
      }
      U used=0;
      for(U j=0;j<2*g.p;++j) {
        m.live+=std::popcount(y[j]);
        used|=y[j];
        m.mirror+=y[j]&1;
        m.outside+=y[j]>>(g.w-1);
        if(j>=g.p) m.changes+=std::popcount(U(y[j]^y[j-g.p]));
      }
      m.extent=std::bit_width(used);
      m.occupied=std::popcount(used);
      std::array<Rows,5> lists;
      m.product=1;
      for(U j=0;j<5;++j) {
        auto xs=lists[j]=tree.dom[r.d[j]];
        m.n[j]=xs.size();
        for(auto x:xs) m.variation[j]|=xs[0]^x;
        m.product=m.product>(~Word(0))/xs.size() ? ~Word(0) : m.product*xs.size();
      }
      if(name=="E20") {
        Feature obs{};
        count.count(y.data()+16,lists,obs);
        m.cycles=obs.cycles;
        require(m.product==obs.product,"product disagreement");
      }
    }
  }
  save(scratch(name)+".marks",result);
  std::cerr<<name<<" records "<<tree.tips.size()<<" distinct "<<result.size()
           <<" final tips "<<leaves[0]<<" known "
           <<std::ranges::count_if(result,[](auto& x){return x.reference!=0;})<<'\n';
}
}
int main(int argc,char** argv) {
  require(argc==3,"long E20|O25|O21 scratch_index_directory");
  run(argv[1],argv[2]);
}
