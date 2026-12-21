#include "effect.hpp"
#include "artifact.hpp"
using namespace fragments;
namespace {
constexpr U H=1898;
struct Range {
  U l=0,r=0;
  bool outside(U i)const{return i<l || i>=r;}
  void intersect(Range s){l=max(l,s.l);r=min(r,s.r);}
};

struct Window {
  R a[16];
  W site[8]; // 6 bits per site, then 2 bits for the dead halo
  Range relatives;
};
struct Target {
  U family16,family64,cost;
  bool A,B;
};

struct Data {
  vector<Window> current,prior;
  vector<Target> target;
  U cp=0;
  Data(const Tree& t,bool full) {
    require(t.height()==H && t.g==geom(8,3,10,"even","B36/S245"),"expected E20");
    const U first=t.level[H],n=t.level[H+1]-first;
    auto ids=t.tip_ids(H);
    require(ids.size()==n,"target should be a complete saved cohort");
    vector<Range> desc(t.edge.size());
    for(U i=0;i<n;++i)desc[first+i]={i,i+1};
    // A previous observation is unrelated to target j when j is
    // outside the interval descending from its 64-row ancestor.
    for(U i=t.edge.size()-1;i;--i)if(desc[i].r){
      auto& p=desc[t.edge[i].parent];
      if(!p.r)p=desc[i];else p.l=desc[i].l;
    }
    map<pair<U,U>,U> work;
    for(string name:{"jump01","xkeys"}){
      ifstream f("build/wave/"+name+".csv");
      string s;getline(f,s);
      while(getline(f,s)){
        replace(s.begin(),s.end(),',',' ');
        istringstream x(s);U b,i,ref,mode,c;
        require(bool(x>>b>>i>>ref>>mode>>c),"invalid cost trace");
        if(!mode && !ref)require(work.emplace(pair{b,i},c).second,"duplicate work");
      }
    }
    U cost_n=0;W cost=0;
    auto tab=make_unique<Tables>();
    current.resize(n);target.resize(n);
    auto tips=t.tips.end()-n;
    for(U i=0;i<n;++i){
      auto& v=current[i];
      U id=first+i;
      t.past(id,v.a,16);tab->compute(v);
      auto& tip=tips[i];
      require(tip.id==id,"target order mismatch");
      auto key=pair{tip.block,tip.index};
      auto it=work.find(key);
      U c=it!=work.end()?it->second:0;
      bool A=key==pair{7986u,54u},B=key==pair{7927u,243u};
      target[i]={t.up(id,16),t.up(id,64),B?0:c,A,B};
      cost_n+=it!=work.end();cost+=c;
    }
    require(cost_n==5787 && cost==157075413,"missing trace records");
    U lo=t.level[80],hi=t.level[H-64+1];
    vector<uint8_t> saved(hi);
    for(auto& e:t.tips)if(e.id>=lo && e.id<hi)saved[e.id]=1;
    cp=count(saved.begin(),saved.end(),1);
    prior.resize(full?hi-lo:cp);
    vector<U> anc;
    if(full){
      anc.resize(hi);
      for(U i=0;i<hi;++i)anc[i]=t.edge[i].parent;
      // Since every ancestor is earlier, walk backwards for in-place doubling.
      for(U s=1;s<64;s*=2)for(U i=hi;i-->0;)anc[i]=anc[anc[i]];
    }
    vector<U> where(t.height()+1);
    U a=0,b=cp;
    for(U h=80;h<=H-64;++h){
      where[h]=a;
      for(U i=t.level[h];i<t.level[h+1];++i)a+=saved[i];
    }
    require(a==cp,"missing older tips");
    #pragma omp parallel for schedule(dynamic,1)
    for(U h=80;h<=H-64;++h){
      U x=where[h],y=b+t.level[h]-lo-x;
      for(U i=t.level[h];i<t.level[h+1];++i){
        if(!full && !saved[i])continue;
        auto& v=prior[saved[i]?x++:y++];
        t.past(i,v.a,16);
        tab->compute(v);
        U u=full?anc[i]:t.up(i,64);
        v.relatives=desc[u];
        if((i&65535)==0)require(u==t.up(i,64),"ancestor error");
      }
    }
    cerr<<"target "<<target.size()<<" previous tips "<<cp<<" previous records "<<prior.size()<<'\n';
  }
};

// Raw includes the two rows of known inputs with their lateral halo,
// plus any known output. A semantic key suffices for the first TWO
// periods of physical constraints at the selected sites, for arbitrary
// values on the open interface. It never incorporates queued pruning.
struct Tile {
  U x,w,j,n;
  bool deep;
};
struct Feature {
  Tile f;
  bool semantic;
  U lane[8]{};
  U mask=0,halo=0;
  W site=0;
  Feature(Tile tile,bool reduced):f(tile),semantic(reduced){
    for(U i=0;i<f.n;++i)lane[i]=(f.j+3*i)%8;
    mask=((1u<<f.w)-1)<<f.x;
    halo=mask|(mask<<1)|(mask>>1);
    site=((W(1)<<(6*f.w))-1)<<(6*f.x);
    if(f.x+f.w==10)site|=W(3)<<60;
  }
  W value(const Window& t,U j)const{
    if(semantic)return t.site[j]&site;
    U c=j<5?t.a[11+j]&mask:0;
    return (t.a[j]&halo)|((t.a[j+8]&halo)<<10)|(c<<20);
  }
  W hash(const Window& t)const{
    W v=0;
    for(U i=0;i<f.n;++i)v=(v^value(t,lane[i]))*0x9e3779b97f4a7c15ULL+0xd6e8feb86659fd93ULL;
    return mix(v);
  }
  bool same(const Window& a,const Window& b)const{
    for(U i=0;i<f.n;++i)if(value(a,lane[i])!=value(b,lane[i]))return false;
    return true;
  }
  U active(const Window& v)const{
    U tally=0;
    for(U i=0;i<f.n;++i){
      U j=lane[i];
      tally+=popcount(v.a[j]&mask)+popcount(v.a[j+8]&mask);
    }
    return tally;
  }
};

struct Key {
  U first=UINT32_MAX,last=0;
  Range saved{},all{};
};
struct Reuse {
  W records=0,keys=0,repeat=0,other16=0,other64=0,stored=0,old=0,any=0;
  void add(W wt,bool first,bool other,bool outside16,bool outside64,bool cp,bool all){
    records+=wt;keys+=wt*first;repeat+=wt*other;
    other16+=wt*outside16;other64+=wt*outside64;stored+=wt*cp;old+=wt*all;any+=wt*(outside64||all);
  }
};
struct Result {
  array<Reuse,5> q{};
  void run(const Data& d,Feature f,bool deep){
    U n=d.current.size();
    U cap=bit_ceil(n*3/2);
    vector<U> ids(cap,UINT32_MAX),which(n);
    vector<W> hashes(cap);
    vector<Key> index;index.reserve(n);
    for(U i=0;i<n;++i){
      const auto& v=d.current[i];W hash=f.hash(v);
      U r=hash&(cap-1);
      while(ids[r]!=UINT32_MAX && (hash!=hashes[r] || !f.same(v,d.current[index[ids[r]].first])))
        r=(r+1)&(cap-1);
      if(ids[r]==UINT32_MAX) {
        ids[r]=index.size();hashes[r]=hash;
        index.push_back({i,i,{0,n},{0,n}});
      }
      index[ids[r]].last=i;
      which[i]=ids[r];
    }
    auto update=[&](U start,U end,bool saved){
      U needed=0;
      for(auto& k:index)needed+=k.all.l<k.all.r;
      for(U i=start;i<end && needed;++i) {
        const auto& v=d.prior[i];W hash=f.hash(v);
        U r=hash&(cap-1);
        while(ids[r]!=UINT32_MAX) {
          if(hashes[r]==hash){
            Key& k=index[ids[r]];
            if(f.same(v,d.current[k.first])){
              if(k.all.l<k.all.r){
                k.all.intersect(v.relatives);
                if(saved)k.saved=k.all;
                needed-=k.all.l>=k.all.r;
              }
              break;
            }
          }
          r=(r+1)&(cap-1);
        }
      }
    };
    update(0,d.cp,true);
    if(deep)update(d.cp,d.prior.size(),false);
    for(U i=0;i<n;++i) {
      const Key& k=index[which[i]];
      auto& a=d.target[k.first];auto& b=d.target[k.last];auto& t=d.target[i];
      auto add=[&](U cohort,U w){
        q[cohort].add(w,i==k.first,k.last!=k.first,a.family16!=b.family16,a.family64!=b.family64,
                      k.saved.outside(i),k.all.outside(i));
      };
      add(0,1);
      if(f.active(d.current[i])*4>=f.f.n*f.f.w)add(1,1); // >=1/8 live on two known cores
      if(t.cost)add(2,t.cost);
      if(t.A)add(3,1);
      if(t.B)add(4,1);
    }
  }
};
} // namespace

int main(int argc,char** argv) {
  require(argc==3,"usage: reuse E20.bin result.csv");
  Tree t(argv[1]);Data d(t,true);
  vector<Tile> tests;
  // Fixed relative position and phase. Add both the full-tree and
  // saved-tip baselines. Deep panels stream through ALL old prefixes.
  for(U n=1;n<=8;++n)for(U w=1;w<=10;++w)for(U x=0;x+w<=10;++x){
    U start=n==8?0:5;
    bool center=x==(10-w)/2;
    bool deep=center && ((n==8 && w<=6) || (n==4 && w<=8) || (n==2 && w>=3) ||
      (n==1 && w==10) || (n==3 && w>=3 && w<=7) || (n==6 && w<=6));
    if(!center && !((n==2 || n==4 || n==8) && (w<=6 || w==8)))continue;
    tests.push_back({x,w,start,n,deep});
  }
  // Run full scans first, in separate pairs of raw and semantic features.
  stable_sort(tests.begin(),tests.end(),[](auto a,auto b){return a.deep>b.deep;});
  ofstream out(argv[2]);
  csv(out,"x","width","start","phases","key","cohort","target","first","repeated","outside16",
      "outside64","old_tips","old_all","either","previous_tips","previous_prefixes");
  auto name=array{"all","active","work","A","B"};
  vector<Result> results(tests.size()*2);
  for(U start=0;start<results.size();start+=16) {
    U end=min<U>(results.size(),start+16);
    #pragma omp parallel for schedule(dynamic,1)
    for(U j=start;j<end;++j) {
      auto f=tests[j/2];
      results[j].run(d,Feature(f,j%2),f.deep);
    }
    for(U j=start;j<end;++j) {
      auto f=tests[j/2];
      for(U k=0;k<5;++k){
        auto& r=results[j].q[k];
        csv(out,f.x,f.w,f.j,f.n,j%2?"signature":"literal",name[k],r.records,
            !k?to_string(r.keys):"",r.repeat,r.other16,r.other64,r.stored,
            f.deep?to_string(r.old):"",f.deep?to_string(r.any):"",d.cp,
            f.deep?to_string(d.prior.size()):"");
      }
    }
    out.flush();cerr<<end<<" of "<<results.size()<<" projections\n";
  }
}
