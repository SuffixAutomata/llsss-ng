// How much is a per-batch decision worth? Repeat the same blocks in
// lexical order. Each method has its own worker, fresh on every pass.
// No outcome determines a block boundary or starting order.
#include "memo.hpp"
using namespace contact;
namespace {
constexpr U block=1024,stride=64,offset=29;
void compare(const Record& s,const std::vector<Trial>& a,U pass){
  Replay<Nested<Standard>> standard(s);
  Replay<Standard> native(s);
  Replay<Whole<10,4>> whole(s);
  Replay<Split<10>> sides(s);
  for(U i=offset*block;i<a.size();i+=stride*block){
    std::vector<Trial> v(a.begin()+i,a.begin()+std::min<size_t>(i+block,a.size()));
    auto run=[&](auto& worker,const char* name){
      auto start=Clock::now();
      worker.run(v);
      double t=elapsed(start);
      const auto& m=worker.metric;
      std::cout<<s.block<<','<<i<<','<<pass<<','<<name<<','<<m.paths<<','<<m.nodes
               <<','<<m.choices<<','<<m.kept<<','<<m.capped<<','<<t<<'\n';
    };
    for(U j=0;j<4;++j)switch((i/(block*stride)+j+pass)%4){
    case 0:run(standard,"standard");break;
    case 1:run(native,"native");break;
    case 2:run(whole,"whole");break;
    case 3:run(sides,"sides");break;
    }
  }
  std::cout.flush();
}
}
int main(int argc,char** argv){
  require(argc==2,"batches A|B");
  auto s=seed(argv[1]);
  auto a=trials(argv[1]);
  std::cout<<"block,first,pass,method,paths,input_nodes,choices,kept,capped,elapsed_s\n";
  for(U pass=0;pass<6;++pass)compare(s,a,pass);
}
