#pragma once
// Local propagation on already known 24-row records of even-20.
// Neither the choice of cell nor the implication tables can see the
// record whose labels will be revealed.
#include "observed.hpp"
#include "trajectory.hpp"

namespace fragments::band {
constexpr U cells=240,equations=264;
constexpr U ternary(U x){
  U result=0;
  for(int k=9;k>=0;--k)result=3*result+((x>>k)&1);
  return result;
}
struct Answer {R bits,ones;};
struct Lookup {
  vector<Answer> rule;
  vector<R> broken;
  vector<array<int,10>> pressure;
  // Unknown, fixed zero, fixed one are ternary digits 0, 1, 2.
  void fill(const Blocker& gate){
    U n=gate.states;
    rule.resize(2*ternary(n-1)+1,{UINT16_MAX,0});
    broken.resize(rule.size());
    for(U f=0;f<n;++f)for(U x=0;x<n;++x)if(!(x&~f)){
      U i=f*n+x;
      if(!gate.possible[i])continue;
      U at=ternary(f)+ternary(x);
      auto& a=rule[at];a={0,0};
      broken[at]=gate.clause[i];
      for(U m=(n-1)^f;m;m&=m-1){
        U bit=m&-m,p=i+bit*n;
        bool zero=gate.possible[p],one=gate.possible[p+bit];
        require(zero||one,"bad implication table");
        if(!zero||!one){a.bits|=bit;if(one)a.ones|=bit;}
      }
    }
    // Score only one factor at a time from its truth table. More
    // immediate implications are better, especially on small scopes.
    pressure.resize(rule.size());
    for(U f=0;f<n;++f)for(U x=0;x<n;++x)if(!(x&~f)){
      U at=ternary(f)+ternary(x);
      if(rule[at].bits)continue;
      auto deps=gate.essential[f*n+x];
      for(U m=deps;m;m&=m-1){
        U t=ternary(m&-m);
        int a=popcount(rule[at+t].bits),b=popcount(rule[at+2*t].bits);
        pressure[at][countr_zero(m)]=(a+b)*1024+(1<<(10-popcount(deps)));
      }
    }
  }
  // Generalized arc consistency on a supplied initial row list.
  void fill(const Rows& domain){
    rule.resize(59049,{UINT16_MAX,0});
    for(U f=0;f<1024;++f)for(U v:domain){
      auto& a=rule[ternary(f)+ternary(v&f)];
      if(a.bits==UINT16_MAX)a={R(1023^f),R(v&~f)};
      else {a.bits&=~(a.ones^v);a.ones&=a.bits;}
    }
    pressure.resize(rule.size());
    for(U f=0;f<1024;++f)for(U x=f;;x=(x-1)&f){
      U at=ternary(f)+ternary(x);
      if(!rule[at].bits)for(U m=1023^f;m;m&=m-1){
        U t=ternary(m&-m);
        int a=popcount(rule[at+t].bits),b=popcount(rule[at+2*t].bits);
        pressure[at][countr_zero(m)]=(a+b)*1024;
      }
      if(!x)break;
    }
  }
};
struct Wire {U factor,place,slot;};
struct Circuit {
  array<Lookup,9> tables;
  const Answer* table[equations+5];
  const R* broken[equations];
  const array<int,10>* pressure[equations+5];
  array<R,equations+5> initial{};
  U id[equations+5][10]{},degree[cells]{},size=equations;
  Wire edge[cells][11]{};
  Circuit(const Circuit&)=delete;
  Circuit& operator=(const Circuit&)=delete;
  Circuit(const Layout& g,const even20::Record& seed,bool lists=false){
    for(U k=0;k<4;++k)tables[k].fill(g.tables[k]);
    for(U i=0;i<equations;++i){
      auto& s=g.scope[i];
      U type=s.table-g.tables.data();require(type<4,"wrong geometry");
      table[i]=tables[type].rule.data();
      broken[i]=tables[type].broken.data();
      pressure[i]=tables[type].pressure.data();
      for(U j=0;j<s.table->k;++j){
        int u=s.id[j];
        U place=ternary(1u<<j);
        if(u<0){
          int v=u+160;
          initial[i]+=place*(1+((seed.path[v/10]>>(v%10))&1));
        }else{
          require(u<int(cells) && degree[u]<10,"index exceeds recorded frame");
          id[i][j]=u;
          edge[u][degree[u]++]={i,place,j};
        }
      }
    }
    if(lists)for(U r=0;r<5;++r){
      U f=size++;auto& lut=tables[4+r];
      lut.fill(seed.domain[r]);table[f]=lut.rule.data();pressure[f]=lut.pressure.data();
      for(U j=0;j<10;++j){
        U u=r*10+j;
        id[f][j]=u;
        require(degree[u]<11,"too many row factors");
        edge[u][degree[u]++]={f,ternary(1u<<j),j};
      }
    }
  }
};
struct State {
  array<R,equations+5> code;
  array<R,24> unknown{};
  U length=0,cursor=0;
  array<uint8_t,cells> queue{};
  U left()const{return cells-length;}
  bool free(U id)const{return unknown[id/10]>>(id%10)&1;}
  void add(U id){
    U bit=1u<<(id%10);
    auto& v=unknown[id/10];
    if(!(v&bit))return;
    v^=bit;queue[length++]=id;
  }
  void row(U j){
    for(U m=unknown[j];m;m&=m-1)queue[length++]=j*10+countr_zero(m);
    unknown[j]=0;
  }
  void process(U f,const Circuit& q,const Trial& t){
    auto [bits,ones]=q.table[f][code[f]];
    require(bits!=UINT16_MAX,"contradictory local equation");
    for(U m=bits;m;m&=m-1){
      U k=countr_zero(m),u=q.id[f][k];
      require(((t.path[u/10]>>(u%10))&1)==((ones>>k)&1),"false implication");
      add(u);
    }
  }
  void close(const Circuit& q,const Trial& t){
    while(cursor<length){
      U x=queue[cursor++];
      U digit=1+((t.path[x/10]>>(x%10))&1);
      for(U j=0;j<q.degree[x];++j){
        auto [f,b,slot]=q.edge[x][j];
        code[f]+=digit*b;
        process(f,q,t);
      }
    }
  }
  State(const Circuit& q,const Trial& t,U pinned=5):code(q.initial){
    unknown.fill(1023);
    for(U i=24-pinned;i<24;++i)row(i);
    for(U f=0;f<q.size;++f)if(q.initial[f]||f>=equations)process(f,q,t);
    close(q,t);
  }
  int score(U id,const Circuit& q)const{
    int x=0;
    for(U i=0;i<q.degree[id];++i){
      auto [f,place,slot]=q.edge[id][i];
      x+=q.pressure[f][code[f]][slot];
    }
    return x;
  }
  // Consume the archived answer at the selected site, then recompute
  // closure. Only the site, never its value, is chosen here.
  U disclose(const Circuit& q,const Trial& t,U phase,U order)const{
    State v=*this;
    U n=0;
    while(v.left()){
      U best=cells;int value=INT32_MIN;
      for(U j=phase;j<19;j+=phase?8:1){
        for(U m=v.unknown[j];m;m&=m-1){
          U i=10*j+countr_zero(m);
          int w=order==0?-int(i):order==1?int(i):v.score(i,q);
          if(w>value){best=i;value=w;}
        }
      }
      require(best<190,"missing feedback site");
      v.add(best);v.close(q,t);++n;
    }
    return n;
  }
  void verify(const Layout& g,const even20::Record& seed,const Trial& t,U end)const{
    Known y("",g.geo,seed.path,t.path);
    Record check(y,g,0,true,end);
    for(U i=0;i<cells;++i)require(free(i)!=bool(check.fixed[i]),"two closures disagree");
  }
};
} // namespace fragments::band
