#pragma once
#include "artifact.hpp"

namespace fragments {
template<size_t N> struct Bits {
  array<W,N> a{};
  void put(U i,W v) {
    a[i/64]|=v<<(i%64);
    if(i%64 && i/64+1<N)a[i/64+1]|=v>>(64-i%64);
  }
  W get(U i)const {
    auto v=a[i/64]>>(i%64);
    if(i%64 && i/64+1<N)v|=a[i/64+1]<<(64-i%64);
    return v;
  }
  W bit(U i)const{return (a[i/64]>>(i%64))&1;}
  bool any()const{for(auto v:a)if(v)return true;return false;}
  U weight()const {U n=0;for(auto v:a)n+=popcount(v);return n;}
  U low()const {
    for(U i=0;i<N;++i)if(a[i])return 64*i+countr_zero(a[i]);
    return 64*N;
  }
  U high()const {
    for(U i=N;i;--i)if(a[i-1])return 64*i-countl_zero(a[i-1]);
    return 0;
  }
  Bits& operator|=(Bits v){for(U i=0;i<N;++i)a[i]|=v.a[i];return *this;}
  Bits& operator^=(Bits v){for(U i=0;i<N;++i)a[i]^=v.a[i];return *this;}
  Bits operator^(Bits v)const{return v^=*this;}
  Bits operator|(Bits v)const{return v|=*this;}
  Bits operator&(Bits v)const{for(U i=0;i<N;++i)v.a[i]&=a[i];return v;}
  auto operator<=>(const Bits&)const=default;
  struct Hash{
    size_t operator()(const Bits& v)const{
      W x=0;
      for(W w:v.a)x=mix(x^w);
      return x;
    }
  };
};

template<class B>
U distinct(span<const B> a,B mask) {
  if(a.size()<=32) {
    B s[32];
    U n=0;
    for(auto x:a){
      x=x&mask;
      U i=0;while(i<n && s[i]!=x)++i;
      if(i==n)s[n++]=x;
    }
    return n;
  }
  if constexpr(sizeof(B)==sizeof(W)){
    if(mask.high()<=14){
      static thread_local array<U,16384> seen{};
      static thread_local U tag=0;
      if(++tag==0){seen.fill(0);++tag;}
      U n=0;
      for(auto x:a) {
        U& cur=seen[(x&mask).a[0]];
        if(cur!=tag){++n;cur=tag;}
      }
      return n;
    }
  }
  unordered_set<B,typename B::Hash> s;
  for(auto x:a)s.insert(x&mask);
  return s.size();
}

template<class B>
B varying(span<const B> a) {
  B m{};
  for(auto x:a)m|=x^a.front();
  return m;
}

template<class B> struct Factor {
  B mask;
  U n;
};

// Prime Cartesian factors over arbitrary disjoint subsets of the varying
// bits. Split at one varying bit. Every prime not containing the pivot is
// unchanged in either cofactor. Test candidates from the smaller one
// against the ORIGINAL relation. Equality of sizes certifies lossless join.
// What remains must be the prime containing the pivot. Constants omitted.
template<class B>
void factor(span<const B> a,B m,vector<Factor<B>>& v) {
  U n=a.size();
  if(n<=1)return;
  const U w=m.weight();
  if(w<32 && (1u<<w)==n) {
    while(m.any()){
      B b{};b.put(m.low(),1);v.push_back({b,2});m^=b;
    }
    return;
  }
  auto trivial=[&](){v.push_back({m,n});};
  if(n<=3){trivial();return;}
  U pivot=m.low(),n1=0;
  for(auto x:a)n1+=x.bit(pivot);
  U small=n1<=(n-n1);
  if(min(n1,n-n1)==1){trivial();return;}
  vector<B> sub;
  sub.reserve(min(n1,n-n1));
  for(auto x:a)if(x.bit(pivot)==small)sub.push_back(x);
  size_t k=v.size(),first=k;
  factor<B>(sub,varying<B>(sub),v);
  B rest=m;
  U size=n;
  for(size_t i=first;i<v.size();++i){
    auto [b,count]=v[i];
    if(size%count==0 && distinct(a,b)==count &&
        W(distinct(a,m^b))*count==n) {
      v[k++]={b,count};rest^=b;size/=count;
    }
  }
  v.resize(k);
  require(rest.any() && size>1,"missing pivot component");
  v.push_back({rest,size});
}

template<class B>
U rank2(span<const B> a,B m) {
  constexpr U Max=sizeof(B)*8;
  B basis[Max];
  U n=0;
  for(auto x:a){
    x^=a.front();
    while(x.any()){
      U p=x.low();
      if(!basis[p].any()){basis[p]=x;++n;break;}
      x^=basis[p];
    }
    if(n==m.weight())break;
  }
  return n;
}

// Number of distinct columns of the truth table up to complement,
// excluding constants. Useful even when entire regions are correlated.
template<class B>
U literals(span<const B> a,B m) {
  if(a.size()<=64) {
    W cols[sizeof(B)*8];
    U n=0;
    while(m.any()){
      U i=m.low();B b{};b.put(i,1);m^=b;
      W c=0;
      for(U j=0;j<a.size();++j)c|=a[j].bit(i)<<j;
      cols[n++]=(c&1)?((~c)&(~W(0)>>(64-a.size()))):c;
    }
    sort(cols,cols+n);
    return unique(cols,cols+n)-cols;
  }
  // Partition refinement avoids transposing a very large table.
  vector<B> blocks{m};
  for(auto x:a){
    x^=a.front();
    for(U i=blocks.size();i>0;--i){
      B b=x&blocks[i-1];
      if(b.any() && b!=blocks[i-1]){
        blocks[i-1]^=b;
        blocks.push_back(b);
      }
    }
    if(blocks.size()==m.weight())break;
  }
  return blocks.size();
}
} // namespace fragments
