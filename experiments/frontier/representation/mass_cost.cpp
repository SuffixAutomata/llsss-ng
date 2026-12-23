// Time the local score at recorded late probe roots. The comparison
// uses the full incoming lists, without varying any of the choices.
#include "mass_count.hpp"
#include "features.hpp"

namespace {
using namespace repr;
using Projection=rlife::llsss::rows::Projection<16>;

struct Batch {
  std::string name;
  const std::vector<Trial> input;
  const std::vector<Feature> feat;
  const Pool pool;
  explicit Batch(std::string f):name(f),input(trials(f)),feat(load<Feature>(scratch(f)+".features")),
       pool{load<Row>(scratch(f)+".lists")} {require(input.size()==feat.size(),"bad features");}
  template<class Table>
  Word sum(const Table& scorer,const std::vector<U>& ids,Word& rows,Word& nodes) const {
    Word sum=0;
    rows=nodes=0;
    for(U i:ids) {
      const auto& f=feat[i];
      const auto* t=input[i].path.data()+24;
      Weights weights(scorer,t,8,3,pool[f.ids[2]],pool[f.ids[3]]);
      ++nodes;
      for(auto x:pool[f.ids[0]]) {++rows;sum+=weights(x).short_path();}
    }
    return sum;
  }
  void compare(const Projection& literal,const Counts10& simple) const {
    U top=0;
    for(U i=0;i<input.size();++i) {
      const auto& f=feat[i];
      if(f.sizes[0]<2) continue;
      top=std::max(top,U(std::bit_width(f.sizes[0])-1));
      const auto* t=input[i].path.data()+24;
      Weights a(literal,t,8,3,pool[f.ids[2]],pool[f.ids[3]]);
      Weights b(simple,t,8,3,pool[f.ids[2]],pool[f.ids[3]]);
      for(auto x:pool[f.ids[0]]) {
        auto r=a(x),s=b(x);
        require(r.inverse==s.inverse && r.outgoing==s.outgoing && r.incoming==s.incoming &&
                r.weighted==s.weighted && r.distinct==s.distinct,"count disagrees");
      }
    }
    for(U k=1;k<=top;++k) {
      std::vector<U> ids;
      for(U i=0;i<input.size();++i)
        if(U(std::bit_width(feat[i].sizes[0])-1)==k) ids.push_back(i);
      Word base=0;
      for(U pass=0;pass<4;++pass) {
        bool fast=pass==1 || pass==2;
        Word rows,nodes;
        auto start=Clock::now();
        Word value=fast?sum(simple,ids,rows,nodes):sum(literal,ids,rows,nodes);
        auto ns=std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-start).count();
        if(!pass) base=value;
        require(value==base,"bad timed sum");
        if(nodes) fragments::csv(std::cout,name,k,pass,fast?"lookup":"lists",nodes,rows,value,ns);
      }
    }
  }
};
}
int main(int argc,char** argv) {
  require(argc>=2,"expected A or B");
  Projection literal(rlife::llsss::RuleTable::parse("B36/S245"),rlife::llsss::EdgeMode::Even,10,false);
  Counts10 simple(literal);
  std::cout<<"family,log_size,pass,method,records,options,sum_score,score_ns\n";
  for(int i=1;i<argc;++i) Batch(argv[i]).compare(literal,simple);
}
