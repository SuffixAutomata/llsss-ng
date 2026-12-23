#include "chain.hpp"
using namespace contact;
namespace {
template<class Table>
void run(const Record& s,const std::vector<Trial>& a,std::string name,U round){
  auto begin=Clock::now();
  Replay<Table> replay(s);
  double init=elapsed(begin);
  auto start=Clock::now();
  replay.run(a);
  auto end=elapsed(start);
  auto& m=replay.metric;
  std::cout<<s.block<<','<<round<<','<<name<<','<<m.paths<<','<<m.nodes<<','<<m.choices
           <<','<<m.kept<<','<<m.capped<<','<<init<<','<<end<<'\n'<<std::flush;
}
using Fn=void(*)(const Record&,const std::vector<Trial>&,std::string,U);
}
int main(int argc,char** argv){
  require(argc>=6,"time family stride offset block rounds [methods...]");
  std::string family=argv[1];auto s=seed(family);
  auto a=subset(family,std::stoul(argv[2]),std::stoul(argv[3]),std::stoul(argv[4]));
  std::vector<std::pair<std::string,Fn>> methods={
    {"standard",run<Nested<Standard>>},{"whole",run<Nested<Whole<14,4>>>},{"small",run<Nested<Whole<10,4>>>},
    {"split",run<Nested<Split<0>>>},{"sides",run<Nested<Split<10>>>},
    {"native",run<Standard>},{"joint",run<Chain>}};
  for(int i=6;i<argc;++i)
    require(std::ranges::any_of(methods,[&](auto& m){return m.first==argv[i];}),"unknown method");
  if(argc>6)std::erase_if(methods,[&](auto& m){
    return std::find(argv+6,argv+argc,m.first)==argv+argc;
  });
  require(!methods.empty(),"unknown method");
  std::cout<<"block,round,method,paths,input_nodes,choices,kept,capped,setup_s,elapsed_s\n";
  for(U round=0;round<std::stoul(argv[5]);++round){
    for(auto& [name,fn]:methods)fn(s,a,name,round);
    std::rotate(methods.begin(),methods.begin()+1,methods.end());
  }
}
