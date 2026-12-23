// Count actual lookups separately from timing. In particular, a right
// miss with an empty result does not need the left cache.
#include "memo.hpp"
using namespace contact;
namespace {
template<class Cache>
void count(const std::string& family,const std::vector<Trial>& inputs,U slots){
  Replay<Nested<Cache>> p(seed(family));
  p.run(inputs);
  const auto& t=p.cycle.table;
  auto report=[&](const char* label,const Counters& c){
    std::cout<<family<<','<<label<<','<<slots<<','<<c.lookups<<','<<c.hits<<'\n';
  };
  if constexpr(requires{t.full;}) report("whole",t.full);
  else {
    report("right",t.right);
    report("left",t.left);
  }
}
}
int main(int argc,char** argv){
  require(argc==2,"profile A|B");
  const std::string family=argv[1];
  auto inputs=subset(family,32,11,1024);
  std::cout<<"family,cache,slots,lookups,hits\n";
  count<Whole<14,4,true>>(family,inputs,16384);
  count<Whole<10,4,true>>(family,inputs,1024);
  count<Split<10,true>>(family,inputs,1024);
}
