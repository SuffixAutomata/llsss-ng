#pragma once
#include "families.hpp"

namespace fragments {
// A lag4 key is a *recorded* 24-row string in a lossless coordinate
// system. The three omitted positions per period are deterministic CA
// outputs at the other positions. Decode these alone, never advance.
using Key=array<U,5>;
inline constexpr U src[5]={5,3,6,4,7};
inline Key key(const Trial& t) {
  Key a{};
  for(U i=0;i<5;++i)for(U j=0;j<3;++j)
    a[i]|=U(t.path[src[i]+8*j])<<(10*j);
  return a;
}
inline Geo even_geo(){return geom(8,3,10,"even","B36/S245");}
inline Trial decode(Key a,const even20::Record& seed) {
  auto g=even_geo();
  Trial t{};
  auto& y=t.path;
  auto get=[&](int i)->R{return i<0?seed.path[i+16]:y[i];};
  for(U i=0;i<5;++i)for(U j=0;j<3;++j)y[src[i]+8*j]=(a[i]>>(10*j))&1023;
  for(int i=0;i<24;++i)if(i%8>=5){
    for(int x=0;x<10;++x) {
      int c=g.bit(get(i-8),x);
      int n=g.three(get(i-16),x)+g.three(get(i-8),x)+g.three(get(i),x)-c;
      y[i-5]|=g.value(c,n)<<x;
    }
  }
  require(key(t)==a,"corrupt compressed trace");
  return t;
}
inline bool legal(const Trial& t,const even20::Record& seed) {
  auto g=even_geo();
  auto get=[&](int i){return i<0?seed.path[i+16]:t.path[i];};
  for(int i=0;i<24;++i)if(!g.valid(get(i-16),get(i-8),get(i),get(i-5)))return false;
  for(int i=0;i<5;++i)
    if(!binary_search(seed.domain[i].begin(),seed.domain[i].end(),get(i)))return false;
  return true;
}

inline vector<Key> recorded_keys(string s) {
  ifstream in("build/wave/lag4-"+trialname(s)+"--1.bin",ios::binary|ios::ate);
  require(in && in.tellg()>0 && in.tellg()%sizeof(Key)==0,"invalid recorded keys");
  vector<Key> data(in.tellg()/sizeof(Key));in.seekg(0);
  in.read((char*)data.data(),sizeof(Key)*data.size());
  require(in && is_sorted(data.begin(),data.end()) &&
          adjacent_find(data.begin(),data.end())==data.end(),"keys missing or not sorted");
  return data;
}

inline vector<Trial> observed(string s,string mode) {
  if(mode=="lag"){
    auto keys=recorded_keys(s);auto seed=trialseed(s);
    vector<Trial> a(keys.size());
    #pragma omp parallel for schedule(static)
    for(U i=0;i<keys.size();++i)a[i]=decode(keys[i],seed);
    return a;
  }
  auto a=trials(s);
  if(mode=="all")return a;
  if(mode=="ok16"){
    auto v=recorded_keys(s);
    erase_if(a,[&](const Trial& x){return !binary_search(v.begin(),v.end(),key(x));});
  }else if(mode=="kept" || mode=="confirmed"){
    erase_if(a,[&](const Trial& x){return !x.alive||(x.capped && mode=="confirmed");});
  }else throw runtime_error("unknown population");
  return a;
}
} // namespace fragments
