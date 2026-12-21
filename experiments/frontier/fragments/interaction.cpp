#include "flips.hpp"
#include "effect.hpp"
using namespace fragments;
namespace {
struct State {
  W site[8]{};
  array<R,12> prefix{};
  U family=0;
};
struct Observation {
  W replacement;   // changed inputs at both sites after single recorded flips
  U id;
  R code;          // the positions and the two original values
  bool supported;
};
struct Region {
  array<W,8> mask{};
  U sites=0;
};
W local(W site,U b){
  U x=b%10,start=x?x-1:0;
  return (site>>(6*start))&(x?0x3ffff:0xfff);
}
struct Data {
  vector<State> states;
  vector<Observation> edges;
  vector<array<Region,4096>> area;
  void load(string root,U family,const Tables& tables){
    auto a=observed(root,"lag");Ports g(a);
    U base=states.size();states.resize(base+a.size());
    #pragma omp parallel for schedule(static)
    for(U i=0;i<a.size();++i){
      struct {R a[16];W site[8];} w;
      copy_n(a[i].path.data()+8,16,w.a);tables.compute(w);
      auto& s=states[base+i];
      copy_n(w.site,8,s.site);copy_n(a[i].path.data(),12,s.prefix.begin());s.family=family;
    }
    vector<vector<Observation>> lists(omp_get_max_threads());
    #pragma omp parallel for schedule(static)
    for(U i=0;i<a.size();++i){
      W values=g.p[g.owner[i]].v;
      W active=0;
      W edit[bits];
      for(U b=0;b<bits;++b) {
        U j=g.across(i,b,false);
        if(j==empty_id)continue;
        active|=W(1)<<b;
        edit[b]=local(states[base+j].site[3+b/10],b);
      }
      auto& v=lists[omp_get_thread_num()];
      while(active){
        U b=countr_zero(active);active&=active-1;
        for(W z=active&far(b);z;z&=z-1){
          U c=countr_zero(z);
          U slot=g.slot(values^(W(1)<<b)^(W(1)<<c));
          bool present=g.literal(i,g.key[slot])!=empty_id;
          R code=b+64*c+4096*((values>>b)&1)+8192*((values>>c)&1);
          v.push_back({edit[b]|(edit[c]<<18),base+i,code,present});
        }
      }
    }
    for(auto& v:lists)edges.insert(edges.end(),v.begin(),v.end());
    cerr<<root<<" observations through "<<edges.size()<<'\n';
  }
  void shells(){
    area.resize(7);
    for(U a=0;a<50;++a)for(U b=a+1;b<50;++b){
      U key=64*b+a;
      array<R,8> row{};
      for(U c:{a,b}){
        U i=3+c/10,x=c%10;
        row[i]|=x?(7u<<(x-1)):3u;
        row[i-3]|=1u<<x;
      }
      for(U rad=0;rad<area.size();++rad){
        // 0 uses positions/orientation alone. 1 is the exact changed
        // factors. 2..5 add shells. 6 is the full physical signature.
        if(rad==0)continue;
        auto& r=area[rad][key];
        for(U i=0;i<8;++i)for(U x=0;x<=10;++x)if(rad==6 || row[i]>>x&1){
          r.mask[i]|=W(x==10?3:63)<<(6*x);++r.sites;
        }
        auto old=row;
        for(U i=0;i<8;++i){
          U u=old[i],v=old[(i+3)%8]|old[(i+5)%8];
          row[i]=(u|(u<<1)|(u<<2)|(u>>1)|(u>>2)|v|(v<<1)|(v>>1))&2047;
        }
      }
    }
  }
};
struct Counts {
  W n=0,closed=0,groups=0,repeat=0,far=0,ambiguous=0,far_ambiguous=0,error=0,
    cross=0,cross_unanimous=0,cross_disagree=0,seen_failure=0,false_ban=0,sites=0;
  void add(U m,U yes,bool diverse,U other,U pass,U footprint){
    if(!m)return;
    n+=m;closed+=yes;++groups;sites+=W(m)*footprint;
    if(m>=2)repeat+=m;
    if(diverse)far+=m;
    if(yes && yes<m){
      ambiguous+=m;error+=min(yes,m-yes);
      if(diverse)far_ambiguous+=m;
    }
    if(other) {
      cross+=m;
      if(!pass || pass==other){cross_unanimous+=m;cross_disagree+=pass?m-yes:yes;}
      if(!pass){seen_failure+=m;false_ban+=yes;}
    }
  }
  void emit(ostream& out,string name,U l)const{
    csv(out,name,l,n,closed,groups,repeat,far,ambiguous,far_ambiguous,error,cross,cross_unanimous,
        cross_disagree,seen_failure,false_ban,double(sites)/n);
  }
};
struct Order {
  W hash;
  U index;
  auto operator<=>(const Order&)const=default;
};
array<Counts,3> analyze(const Data& d,U l){
  auto& e=d.edges;auto& s=d.states;
  auto eq=[&](auto& a,auto& b){
    if(a.code!=b.code)return false;
    if(!l)return true;
    if(a.replacement!=b.replacement)return false;
    auto& r=d.area[l][a.code&4095];
    for(U j=0;j<8;++j)
      if((s[a.id].site[j]^s[b.id].site[j])&r.mask[j])return false;
    return true;
  };
  vector<Order> keys(e.size());
  for(U i=0;i<e.size();++i) {
    auto& a=e[i];W v=a.code;
    if(l){
      v=mix(v|(a.replacement<<14));
      auto& r=d.area[l][a.code&4095];
      for(U j=0;j<8;++j)v=mix(v^(s[a.id].site[j]&r.mask[j]));
    }
    keys[i]={v,i};
  }
  sort(keys.begin(),keys.end());
  // Check all fingerprints. Resolve any true collisions by sorting the
  // complete projected strings inside the tied block.
  for(U i=0;i<keys.size();){
    U end=i+1;bool collision=false;
    while(end<keys.size() && keys[end].hash==keys[i].hash){
      collision|=!eq(e[keys[i].index],e[keys[end].index]);
      ++end;
    }
    if(collision)sort(keys.begin()+i,keys.begin()+end,[&](Order x,Order y){
      auto& a=e[x.index];auto& b=e[y.index];
      if(a.code!=b.code)return a.code<b.code;
      if(l && a.replacement!=b.replacement)return a.replacement<b.replacement;
      auto& r=d.area[l][a.code&4095];
      for(U j=0;j<8;++j){
        auto u=s[a.id].site[j]&r.mask[j],v=s[b.id].site[j]&r.mask[j];
        if(u!=v)return u<v;
      }
      return false;
    });
    i=end;
  }
  array<Counts,3> counts{};
  for(U i=0;i<keys.size();){
    auto& a=e[keys[i].index];U j=i;
    U m[2]{},yes[2]{},first[2]{};
    bool diverse[2]{};
    while(j<keys.size() && keys[j].hash==keys[i].hash){
      auto& b=e[keys[j].index];
      if(!eq(a,b))break;
      auto& u=s[b.id];auto fam=u.family;
      if(!m[fam])first[fam]=b.id;
      else diverse[fam]|=s[first[fam]].prefix!=u.prefix;
      ++m[fam];yes[fam]+=b.supported;++j;
    }
    U size=d.area[l][a.code&4095].sites;
    for(U z=0;z<2;++z)counts[z].add(m[z],yes[z],diverse[z],m[1-z],yes[1-z],size);
    counts[2].add(j-i,yes[0]+yes[1],(m[0]&&m[1])||diverse[0]||diverse[1],0,0,size);
    i=j;
  }
  if(l==6)require(!counts[2].ambiguous,"full physical signature mismatch");
  return counts;
}
} // namespace
int main(int argc,char** argv) {
  require(argc==2,"usage: interaction output.csv");
  Data d;auto table=make_unique<Tables>();
  d.load("A",0,*table);d.load("B",1,*table);d.shells();
  array<array<Counts,3>,7> a;
  #pragma omp parallel for schedule(dynamic,1)
  for(U l=0;l<7;++l)a[l]=analyze(d,l);
  ofstream out(argv[1]);
  csv(out,"cohort","level","pairs","closed","groups","repeated","cross_prefix","ambiguous",
      "ambiguous_cross_prefix","minority","in_other","other_unanimous","wrong","other_all_open",
      "unsafe_bans","mean_sites");
  for(U l=0;l<7;++l)for(U z=0;z<3;++z)a[l][z].emit(out,z==0?"A":z==1?"B":"union",l);
}
