// Read the bound from each literal archived tip. The existing index
// has already verified the checkpoint hashes, header and row domains.
#include "transducer.hpp"
#include "disclosed.hpp"

namespace {
using namespace repr;
using namespace repr::disclosed;

struct Signal {
  Row visited=0,attempted=0;
  std::array<Row,4> entropy{};
  std::array<Row,4> population{};
  std::array<Row,4> extent{};
  std::array<Row,4> changes{};
};
void run(std::string series,std::string dir) {
  Tree tree(dir+"/"+series+".bin");
  auto bound=attach(tree,series);
  auto& g=tree.g;
  InverseCount count(g);
  const int p=g.p,k=g.k;
  std::vector<U> first;
  for(U i=0;i<tree.tips.size();++i)
    if(!i || tree.tips[i].id!=tree.tips[i-1].id) first.push_back(i);
  std::vector<Signal> score(first.size());
  #pragma omp parallel for schedule(dynamic,4096)
  for(U i=0;i<first.size();++i) {
    auto j=first[i];
    auto& r=tree.tips[j];
    auto& s=score[i];
    std::array<Row,18+48> path{};
    Row* cut=path.data()+2*p;
    tree.past(r.id,path.data(),2*p);
    s.attempted=r.bound ? r.bound-1 : 0;
    for(int d=0;d<s.attempted;++d) {
      Row* t=cut+d;
      *t=bound[j][d];
      if(!g.valid(t[-2*p],t[-p],*t,t[k-p])) break;
      auto bits=count(t);
      ++s.visited;
      for(U e=d/8;e<4;++e) {
        s.entropy[e]+=bits;
        s.population[e]+=std::popcount(*t);
        s.extent[e]+=std::bit_width(*t);
        s.changes[e]+=std::popcount(U(*t^t[-p]));
      }
      if(d>=32) {
        s.entropy[3]+=bits;
        s.population[3]+=std::popcount(*t);
        s.extent[3]+=std::bit_width(*t);
        s.changes[3]+=std::popcount(U(*t^t[-p]));
      }
    }
  }
  Word total=0,stop=0;
  for(auto& s:score) {total+=s.visited;stop+=s.visited!=s.attempted;}
  save(scratch(series)+".bound",score);
  std::cerr<<series<<" unique "<<score.size()<<" stored steps "<<total<<" stopped "<<stop<<'\n';
}
}
int main(int argc,char** argv) {
  require(argc==3,"bound E20|O25|O21 scratch_index_directory");
  run(argv[1],argv[2]);
}
