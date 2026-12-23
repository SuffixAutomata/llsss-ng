// Compare every cut of the actual ship with the one late probe cohort.
// No branching. For the seed-relative segment use the saved five lists.
#include "walks.hpp"
using namespace repr;

int main() {
  using namespace rlife::llsss;
  std::ifstream in(scratch("ships/b36s245-3c8-w20even-span2120.rows"));
  std::string line;
  require(bool(std::getline(in,line)),"missing trajectory");
  List path(16);
  Row x;
  while(in>>x) path.push_back(x);
  require(path.size()==2136,"bad flattened ship");
  path.resize(path.size()+32);
  using Cycle=rows::ProjectedCycle<16>;
  const rows::Order order(Geometry::parse("3c8-f2b"));
  Cycle c(order,RuleTable::parse("B36/S245"),EdgeMode::Even,10,false);
  Counter count(c.table);
  std::cout<<"start,depth,d0,d1,d2,d3,d4,volume,cycles,live16,span16\n";
  for(U h0:{16,1898}) {
    Cycle::Payload payload;
    if(h0==16) require(c.begin(path.data()+16,payload,SIZE_MAX),"bad start");
    else {
      auto s=seed("A");
      require(std::equal(s.path.begin(),s.path.end(),path.begin()+h0-16),"inactive seed");
      std::copy(s.domain.begin(),s.domain.end(),payload.begin());
    }
    std::vector<Cycle::State> stack(path.size());
    c.load(stack[h0],payload);
    for(U h=h0;h<=2152;++h) {
      U k=(h-h0)%8;
      std::array<Rows,5> d;
      for(U j=0;j<5;++j) {
        d[j]=*stack[h].lists[(k+j)%8];
        require(std::ranges::binary_search(d[j],path[h+j]),"missing reference row");
      }
      Feature obs{};
      count.count(path.data()+h,d,obs);
      require(obs.cycles,"missing reference cycle");
      U pop=0,bits=0;
      for(U i=h-16;i<h;++i) {pop+=std::popcount(path[i]);bits|=path[i];}
      std::cout<<h0<<','<<h;
      for(auto x:d) std::cout<<','<<x.size();
      std::cout<<','<<obs.product<<','<<obs.cycles<<','<<pop<<','<<std::bit_width(bits)<<'\n';
      if(h<2152)
        require(c.extend(path.data()+h,k,SIZE_MAX,stack[h],stack[h+1],path[h]),"bad extension");
    }
  }
}
