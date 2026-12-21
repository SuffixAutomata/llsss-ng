#include "domain.hpp"
using namespace fragments;

int main(){
  using B=Bits<1>;
  vector<Factor<B>> v;
  for(U z=1;z<65536;++z){
    Rows d;
    vector<B> a;
    U vars=0;
    for(U x=0;x<16;++x)if((z>>x)&1){
      a.push_back({x});d.push_back(x);vars|=x^d[0];
    }
    auto info=describe(d,4);
    v.clear();factor<B>(a,B{vars},v);
    // Every lossless bipartition should be precisely a union of factors.
    for(U m=0;m<16;++m){
      bool product=true,union_of_factors=true;
      for(U x:d)for(U y:d)product&=(z>>((x&m)|(y&~m)))&1;
      for(auto [b,n]:v)union_of_factors&=!(b.a[0]&m) || !(b.a[0]&~m);
      require(product==union_of_factors,"factor error");
    }
    set<U> cols;
    for(U i=0;i<4;++i){
      U x=0;for(U j=0;j<d.size();++j)x|=(((d[j]^d.front())>>i)&1)<<j;
      if(x)cols.insert(x);
    }
    require(info.vars==popcount(vars) && info.lits==cols.size(),"column error");
    for(U k=1;k<=4;++k){
      U count=0;
      for(U x=0;x<16;++x){
        bool ok=true;
        for(U i=0;i<=4-k;++i){
          bool has=false;
          for(auto y:d)has|=(((x^y)>>i)&((1u<<k)-1))==0;
          ok&=has;
        }
        count+=ok;
      }
      require(info.join[k]==count,"projection error");
    }
  }
  vector<Bits<4>> a;
  for(U x=0;x<8;++x)for(U y=0;y<16;++y) {
    Bits<4> b{};b.put(62,x);b.put(128,x);b.put(187,y);b.put(252,15^y);a.push_back(b);
  }
  vector<Factor<Bits<4>>> p;
  auto m=varying<Bits<4>>(a);
  factor<Bits<4>>(a,m,p);
  require(p.size()==7 && literals<Bits<4>>(a,m)==7 && rank2<Bits<4>>(a,m)==7,
          "long-range dependence error");
  cerr<<"All nonempty four-bit relations and a 256-bit check passed\n";
}
