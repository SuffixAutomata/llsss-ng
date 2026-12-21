#include "artifact.hpp"

using namespace fragments;
namespace {
constexpr U D=24;
struct Event{U h,l,r;};
struct Observation {
  // All values are measured on two pre-existing continuations.
  R delta,required,focus,violation,local;
  U stencil;
};
using Run=array<Observation,D>;

Observation reaction(const Geo& g,const R* a,const R* b,int i){
  // b before i is disclosed. Which equations would the old reference
  // value fail with those changed inputs?
  U violation=0;
  array<U,13> mask{};
  for(int x=0;x<=10;++x){
    U m=g.mask(b[i-16],b[i-8],b[i-5],x,false);
    mask[x+1]=m;
    if(!(m>>g.three(a[i],x)&1))violation|=1u<<x;
    require((m>>g.three(b[i],x))&1,"bad target");
  }
  U delta=a[i]^b[i],required=0,focus=0,covered=0;
  // Two separate runs cannot touch the same present equation.
  // Gaps of just one zero may still interact.
  U remaining=delta;
  while(remaining){
    U run=remaining&-remaining;
    for(;;){
      auto next=run|(((run<<1)|(run<<2))&remaining);
      if(next==run)break;
      run=next;
    }
    U contact=(run|(run<<1)|(run>>1))&violation;
    if(contact){
      if(!focus)focus=run;
      covered|=contact;required|=run;
    }
    remaining^=run;
  }
  require(covered==violation,"violation outside every change");
  if(!violation)return {R(delta),0,0,0,0,0};
  int x=countr_zero(violation);
  U near=0;
  for(int j=-2;j<=2;++j)near=(near<<1)|g.bit(a[i],x+j);
  U local=(x<<7)|(mask[x+1]<<3)|((near>>1)&7);
  U stencil=(x<<17)|(mask[x]<<13)|(mask[x+1]<<9)|(mask[x+2]<<5)|near;
  return {R(delta),R(required),R(focus),R(violation),R(local),stencil};
}
W key(Observation q,U target,U feature){
  U label=target==0?q.delta:target==1?q.required:q.focus;
  U k=feature==0?q.violation:feature==1?q.local:feature==2?((U(q.local)<<11)|q.violation):q.stencil;
  if(!q.violation)k=1u<<29;
  return W(k)<<10|label;
}
struct Book {
  vector<W> entries;
  unordered_map<W,U> rank,simple;
  U classes=0;
  void fit(){
    sort(entries.begin(),entries.end());
    vector<pair<U,U>> hist;
    for(U i=0;i<entries.size();){
      W k=entries[i]>>10;
      hist.clear();
      while(i<entries.size() && (entries[i]>>10)==k){
        U j=i+1;while(j<entries.size() && entries[j]==entries[i])++j;
        hist.emplace_back(j-i,entries[i]&1023);i=j;
      }
      sort(hist.begin(),hist.end(),[](auto a,auto b){return a.first!=b.first?a.first>b.first:a.second<b.second;});
      ++classes;
      for(U j=0;j<hist.size();++j)rank.emplace(k<<10|hist[j].second,j+1);
      // Control ordering over exactly the same observed response dictionary.
      sort(hist.begin(),hist.end(),[](auto a,auto b){
        return pair{popcount(a.second),a.second}<pair{popcount(b.second),b.second};
      });
      for(U j=0;j<hist.size();++j)simple.emplace(k<<10|hist[j].second,j+1);
    }
    entries.clear();entries.shrink_to_fit();
  }
  U find(W k)const {
    auto i=rank.find(k);return i==rank.end()?UINT32_MAX:i->second;
  }
};
struct Stats {
  W n=0,violations=0,changes=0,required=0,focus=0,optional=0;
  W seen=0,top1=0,top4=0,top16=0,top64=0,chain1=0,chain4=0,chain16=0,chain64=0;
  W small1=0,small4=0,small16=0;
  void observe(Observation q,U idx,U worst,U control){
    ++n;violations+=!!q.violation;changes+=!!q.delta;required+=popcount(q.required);
    focus+=popcount(q.focus);optional+=popcount(U(q.delta^q.required));
    if(q.violation){
      seen+=idx!=UINT32_MAX;
      top1+=idx<=1;top4+=idx<=4;top16+=idx<=16;top64+=idx<=64;
      small1+=control<=1;small4+=control<=4;small16+=control<=16;
    }
    chain1+=worst<=1;chain4+=worst<=4;chain16+=worst<=16;chain64+=worst<=64;
  }
  void emit(ostream& out,U task,U feature,U age,const Book& b)const{
    csv(out,array{"whole","required","focus"}[task],array{"violations","local","joint","stencil"}[feature],
        age,b.classes,b.rank.size(),n,violations,changes,required,focus,optional,seen,top1,top4,top16,top64,
        chain1,chain4,chain16,chain64,small1,small4,small16);
  }
};
} // namespace

int main(int argc,char** argv) {
  require(argc==3,"usage: reaction scratch_dir output.csv");
  Tree t(string(argv[1])+"/E20.bin",false);
  ifstream f(string(argv[1])+"/E20.events",ios::ate|ios::binary);
  require(f && f.tellg()>0 && f.tellg()%sizeof(Event)==0,"missing fork table");
  vector<Event> e(f.tellg()/sizeof(Event));
  f.seekg(0);f.read((char*)e.data(),sizeof(Event)*e.size());
  require(bool(f),"event input incomplete");
  vector<uint8_t> test(t.edge.size());
  for(auto& x:e)if(x.h>=1658)test[x.l]=test[x.r]=1;
  for(U i=t.edge.size()-1;i;--i)if(test[i])test[t.edge[i].parent]=1;
  erase_if(e,[&](auto x){return x.h<1658 && (x.h>1514 || test[t.up(x.l,24+1+64)]);});
  vector<Run> samples(e.size());
  #pragma omp parallel for schedule(static)
  for(U i=0;i<e.size();++i){
    R a[41],b[41];
    t.past(e[i].l,a,41);t.past(e[i].r,b,41);
    for(U j=1;j<=D;++j)samples[i][j-1]=reaction(t.g,a+16,b+16,j);
  }
  array<ostringstream,12> lines;
  #pragma omp parallel for schedule(dynamic,1)
  for(U j=0;j<lines.size();++j){
    U task=j/4,feature=j%4;
    Book b;
    for(U i=0;i<e.size();++i)if(e[i].h<1658)
      for(auto q:samples[i])b.entries.push_back(key(q,task,feature));
    b.fit();
    array<Stats,D+1> stat{};
    for(U i=0;i<e.size();++i)if(e[i].h>=1658) {
      U worst=0;
      for(U k=0;k<D;++k){
        auto q=samples[i][k];
        W code=key(q,task,feature);
        U idx=b.find(code),control=idx==UINT32_MAX?idx:b.simple.at(code);
        worst=max(worst,idx);
        stat[k+1].observe(q,idx,worst,control);stat[0].observe(q,idx,worst,control);
      }
    }
    for(U k=0;k<=D;++k)stat[k].emit(lines[j],task,feature,k,b);
  }
  ofstream out(argv[2]);
  csv(out,"target","feature","age","classes","entries","events","violations","row_changes",
      "required_bits","focus_bits","optional_bits","seen","top1","top4","top16","top64",
      "chain1","chain4","chain16","chain64","small1","small4","small16");
  for(auto& l:lines)out<<l.str();
}
