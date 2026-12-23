// Full visible walks around the contracted ring. Each omitted
// intermediate needs a witness, with no multiplicity for that witness.
#include "walks.hpp"
#include <omp.h>
using namespace repr;
int main(int argc,char** argv) {
  require(argc==2,"features A|B");
  std::string f=argv[1];
  Tape t(f);
  auto rule=make_table();
  std::vector<U> roots;
  for(U i=0;i<t.nodes.size();i=t.nodes[i].next) roots.push_back(i);
  std::vector<Feature> a(roots.size());
  #pragma omp parallel
  {
    Counter count(rule);
    #pragma omp for schedule(dynamic,2048)
    for(U i=0;i<a.size();++i) {
      auto& v=t.nodes[roots[i]];
      a[i].ids=v.dom;
      std::array<Rows,5> lists;
      for(U k=0;k<5;++k) lists[k]=t.pool[v.dom[k]];
      const auto& x=t.input[v.parent];
      count.count(x.path.data()+24,lists,a[i]);
      require(a[i].cycles || !x.alive || x.capped,"lost a witness");
    }
  }
  std::cerr<<f<<" features "<<a.size()<<" reference index "<<reference(f,t.input)<<'\n';
  save(scratch(f)+".features",a);
}
