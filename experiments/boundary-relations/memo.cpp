#include "probe.hpp"
#include <unordered_map>
using namespace rlife::llsss;
using namespace std;
using U=uint32_t;
using A=uint64_t;
struct Bits{
 A v[4]={};
 void set(int i){v[i>>6]|=1ul<<(i&63);}
 bool get(int i)const{return v[i>>6]>>(i&63)&1;}
 void merge(const Bits& b){for(int i=0;i<4;i++)if(b.v[i])__atomic_fetch_or(v+i,b.v[i],__ATOMIC_RELAXED);}
 bool overlaps(const Bits& b)const{return ((v[0]&b.v[0])|(v[1]&b.v[1])|(v[2]&b.v[2])|(v[3]&b.v[3]));}
 Bits flip()const{Bits o;for(int k=0;k<4;k++){A m=v[k];while(m){int i=k*64+__builtin_ctzl(m);o.set((i>>4)+16*(i&15));m&=m-1;}}return o;}
};
struct Rel{
 uint16_t out[256]={};
 bool operator==(const Rel& b)const{return !memcmp(out,b.out,sizeof out);}
 Bits apply(const Bits& in)const{
  Bits ans;
  for(int k=0;k<4;k++){A m=in.v[k];while(m){int i=k*64+__builtin_ctzl(m),b=i&15;ans.v[b>>2]|=A(out[i])<<((b&3)*16);m&=m-1;}}
  return ans;
 }
};
struct Hash{size_t operator()(const Rel&r)const{size_t h=0;for(auto x:r.out)h=h*1000003+x;return h;}};

struct Entry{
 Bits in,out;
 int key=-1;
};
struct alignas(64) Cache {
 vector<Entry> slots=vector<Entry>(4096);
 A hits[2]={},misses[2]={};
 Bits apply(const Rel &r,int id,int pass,const Bits& in){
  int key=id*2+pass;
  A hash=key+12345;
  for(A v:in.v)hash=(hash^v)*0x9e3779b97f4a7c15ULL;
  auto &slot=slots[hash>>52];
  if(slot.key==key&&!memcmp(&slot.in,&in,sizeof(Bits))){hits[pass]++;return slot.out;}
  misses[pass]++;
  slot.key=key;slot.in=in;
  return slot.out=r.apply(in);
 }
};
struct Pair{Rel f,b;};
struct alignas(64) Stats{A all=0,joint=0,four=0,both=0;void tick(bool a,bool b){all++;joint+=a;four+=b;both+=(a&&b);}void add(Stats t){all+=t.all;joint+=t.joint;four+=t.four;both+=t.both;}
 void print(){cout<<all<<" quartet "<<joint<<" independent "<<four<<" both "<<both<<endl;}};
int main(int argc,char**argv){
 Options opt;opt.loadfile=argv[1];opt.inspection_only=true;opt.worker_count=12;opt.explicitly_set.insert("threads");
 Solver s(opt);auto&t=s.slices_;int h=s.height_,n=t.size();
 if(s.options_.rule!="B3/S12"||s.geometry_.period!=7||s.geometry_.displacement!=3||s.options_.left_edge!=EdgeMode::Odd||s.geometry_.diagonal()||s.options_.right_edge!=EdgeMode::Background)abort();
 auto ok=[&](int top,int mid,int bot,int target){return s.rule_.accepts(top|(mid<<3)|(bot<<6)|((target&2)<<8));};
 U T[2][128][16]={};
 for(int key=0;key<128;key++)for(int tri=0;tri<8;tri++)if(s.rule_.accepts((key&63)|(tri<<6)|((key>>6)<<9))){
  for(int a=0;a<16;a++){
    if((a>>(tri&3))&1)T[0][key][a]|=1<<(tri>>1);
    if((a>>(tri>>1))&1)T[1][key][a]|=1<<(tri&3);
  }
 }
 auto encode=[&](auto at){return at(-14)|(at(-13)<<3)|(at(-10)<<6)|(at(-7)<<9)|(at(-6)<<12)|(at(-3)<<15)|((at(-4)&2)<<17);};
 vector<int> id(1<<19);vector<Pair> table;unordered_map<Rel,int,Hash> ids;
 for(int key=0;key<(1<<19);key++){
  int t0=key&7,t1=(key>>3)&7,t4=(key>>6)&7,m0=(key>>9)&7,m1=(key>>12)&7,m4=(key>>15)&7,d0=(key>>17)&2;
  Rel r;
  for(int x=0;x<8;x++)if(ok(t0,m0,x,d0))
   for(int y=0;y<8;y++)if(ok(t1,m1,y,m4))
    for(int z=0;z<8;z++)if(ok(t4,m4,z,x))
     for(int w=0;w<8;w++)if(ok(m1,y,w,z)){
      auto col=[&](int j){return ((x>>j)&1)|(((y>>j)&1)<<1)|(((z>>j)&1)<<2)|(((w>>j)&1)<<3);};
      r.out[col(0)*16+col(1)]|=1u<<col(2);
     }
  auto [it,inserted]=ids.emplace(r,table.size());id[key]=it->second;
  if(inserted){Pair p;p.f=r;for(int i=0;i<256;i++)for(int c=0;c<16;c++)if(r.out[i]>>c&1)p.b.out[c*16+(i&15)]|=1u<<(i>>4);table.push_back(p);}
 }
 cout<<"compiled "<<table.size()<<" distinct tables"<<endl;
 vector<vector<Bits>> R(n);vector<vector<U>> baseline(n);
 for(int i=0;i<n;i++){R[i].resize(t[i].leaf_count());baseline[i].resize(t[i].leaf_count());}
 if(R.back().size()!=1)abort();R.back()[0].set(0);baseline.back()[0]=0x1111;
 vector<Bits>L(t[0].leaf_count());vector<U> base(L.size());
 for(size_t a=0;a<L.size();a++){
  auto hist=t[0].lineage(a+t[0].leaf_begin());
  auto at=[&](int j){int x=hist[h+j];return (x&1)*5+(x&2);};
  const auto &r=table[id[encode(at)]].f;
  for(int x=0;x<16;x++)for(int y=0;y<16;y++)if((r.out[y*16+x]>>y)&1)L[a].set(x*16+y);
  for(int j=0;j<4;j++)for(int f=0;f<4;f++)if(ok(at(j-14),at(j-7),((f&1)*2+(f>>1)*5),at(j-4)))base[a]|=1u<<(4*j+f);
 }
 Cache cache[12];Stats edge[12],leaf;
 vector<vector<A>> freq(12,vector<A>(1<<19));
 auto full=[](U x){return ((x+0u)&15)&&(x&240)&&(x&3840)&&(x&61440);};
 for(int pass=1;pass>=0;pass--)for(int a=0;a<n-1;a++){
  int i=pass?n-2-a:a;
  vector<Bits> next(pass?0:t[i+1].leaf_count());vector<U> bn(next.size());
  auto from=pass?R[i+1].data():L.data(),to=pass?R[i].data():next.data();
  auto src=pass?baseline[i+1].data():base.data(),dst=pass?baseline[i].data():bn.data();
  auto b=t[i].leaf_begin(),c=t[i+1].leaf_begin();
  s.walk_current_edges_parallel(i,[&](auto l,auto r,const auto& hist,auto&,auto,int tid){
    l-=b;r-=c;
    U key=encode([&](int j){return hist[h+j];});
    auto &p=table[id[key]];
    auto out=cache[tid].apply(pass?p.b:p.f,id[key],pass,from[pass?r:l]);
    U mask=src[pass?r:l],val=0;
    for(int j=0;j<4;j++){
     int y=h+j;int kk=hist[y-14]|(hist[y-7]<<3)|((hist[y-4]&2)<<5);
     val|=T[pass][kk][(mask>>(4*j))&15]<<(4*j);
    }
    if(!pass){freq[tid][key]++;edge[tid].tick(out.overlaps(R[i+1][r]),full(val&baseline[i+1][r]));}
    to[pass?l:r].merge(out);if(val)__atomic_fetch_or(&dst[pass?l:r],val,__ATOMIC_RELAXED);
  });
  if(!pass){
    for(size_t x=0;x<L.size();x++)leaf.tick(L[x].overlaps(R[i][x]),full(base[x]&baseline[i][x]));
    L.swap(next);base.swap(bn);
  }
  if(pass==1&&i==0)for(auto &slice:R)for(auto&x:slice)x=x.flip();
  cout<<"pass "<<pass<<" position "<<i<<endl;
 }
 leaf.tick(L[0].overlaps(R.back()[0]),full(base[0]&baseline.back()[0]));Stats total;
 for(auto q:edge)total.add(q);cout<<"edges ";total.print();cout<<"leaves ";leaf.print();
 for(int pass:{0,1}){A hits=0,miss=0;for(auto&c:cache){hits+=c.hits[pass];miss+=c.misses[pass];}cout<<"hits "<<pass<<" "<<hits<<" misses "<<miss<<endl;}
 vector<A> count(table.size());int raw=0;for(int i=0;i<(1<<19);i++){A m=0;for(auto &f:freq)m+=f[i];raw+=!!m;count[id[i]]+=m;}
 sort(count.rbegin(),count.rend());int distinct=count_if(count.begin(),count.end(),[](auto x){return x;});
 cout<<raw<<" raw "<<distinct<<" distinct"<<endl;
 A cum=0;for(int i=0;i<distinct;i++){cum+=count[i];if((i&(i+1))==0)cout<<i+1<<" "<<cum<<endl;}
}
