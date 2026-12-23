// Compare identical three-transfer calls, preserving order within
// each size bin. No outcome contributes to the choice of bin.
#include "chain.hpp"
using namespace contact;
namespace {
struct Call {
  Row a,c,d,e,f;
  U start,n,m;
  bool answer;
};
struct Trace:Standard {
  using Standard::Standard;
  using Row=even20::Row;
  mutable std::vector<Call> calls;
  mutable List values;
  bool nested(Row a,std::span<const Row> bs,Row c,Row d,Row e,Row f,std::span<const Row> ys)const{
    for(auto y:ys){
      bool hit=false;
      materialize(c,{&d,1},e,f,y,[&](Row u){
        if(!hit)hit=std::ranges::any_of(bs,[&](Row b){return through(a,b,c,d,u);});
      });
      if(hit)return true;
    }
    return false;
  }
  bool chain(Row a,const List& bs,Row c,Row d,Row e,Row f,const List& ys)const{
    bool ok=nested(a,bs,c,d,e,f,ys);
    calls.push_back({a,c,d,e,f,U(values.size()),U(bs.size()),U(ys.size()),ok});
    values.insert(values.end(),bs.begin(),bs.end());
    values.insert(values.end(),ys.begin(),ys.end());
    return ok;
  }
  template<bool joint>
  double run(const Combine& t,const std::vector<Call>& v)const{
    auto start=Clock::now();
    for(auto& q:v){
      auto b=std::span<const Row>(values.data()+q.start,q.n);
      auto ys=std::span<const Row>(b.data()+q.n,q.m);
      bool hit=false;
      if constexpr(joint){
        for(auto y:ys)if(t.match(q.a,b,q.c,q.d,q.e,q.f,y)){hit=true;break;}
      }else hit=nested(q.a,b,q.c,q.d,q.e,q.f,ys);
      require(hit==q.answer,"transfer disagreement");
    }
    return elapsed(start);
  }
  void report(std::string family,const Combine& t)const{
    std::cout<<"family,lower_q,lower_y,calls,hit,nested_s,joint_s\n";
    for(U j=1;j<=16;j*=2)for(U k=1;k<=4;k*=2){
      std::vector<Call> v;
      U hits=0;
      for(auto& a:calls)if(a.n>=j && (a.n<j*2 || j==16) && a.m>=k && (a.m<k*2 || k==4)){
        v.push_back(a);hits+=a.answer;
      }
      if(v.empty())continue;
      std::array<double,5> n{},m{};
      for(U i=0;i<5;++i){
        if(i%2)n[i]=run<false>(t,v);
        m[i]=run<true>(t,v);
        if(!(i%2))n[i]=run<false>(t,v);
      }
      std::sort(n.begin(),n.end());std::sort(m.begin(),m.end());
      std::cout<<family<<','<<j<<','<<k<<','<<v.size()<<','<<hits<<','<<n[2]<<','<<m[2]<<'\n'<<std::flush;
    }
  }
};
}
int main(int argc,char** argv){
  require(argc==2,"requests A|B");
  auto v=subset(argv[1],128,11,1024);
  Replay<Trace> p(seed(argv[1]));
  p.run(v);
  p.cycle.table.report(argv[1],Combine(p.rule));
}
