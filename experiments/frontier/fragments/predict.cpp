#include "switches.hpp"
using namespace fragments;

namespace {
constexpr U ages[]={5,8,10,12,15,16,24};
constexpr U d=24;
struct Event {U h,left,right;};
struct Pattern {
  array<R,25> whole,edit,before;
};
struct Features {
  U source;
  array<U,6> context;
};
using Patterns=array<Pattern,size(ages)>;
using Table=vector<Patterns>;
struct Score {
  W train=0,queries=0,keys=0,stored=0,seen=0,hit1=0,hit4=0,hit8=0,hit16=0,hit64=0,hit=0;
  void emit(ostream& out,U age,string mode,string feature)const{
    csv(out,age,mode,feature,train,queries,keys,stored,seen,hit1,hit4,hit8,hit16,hit64,hit);
  }
};

// Predict the recorded response using only a reference trajectory
// and the location of its initial 0 -> 1 edit. Tests never evaluate a
// proposed response. Scores are lookups of the held-out observed label.
Features context(const Geo& g,const R* a,U x,U which) {
  U three=0,central=0,wide=0,row=0;
  for(int j=-1;j<=1;++j){
    int y=int(x)+j;
    U m=g.mask(a[-11],a[-3],a[0],y,false);
    wide=(wide<<4)|m;
    if(!j)central=m;
    three=(three<<1)|g.bit(a[5],y);
  }
  for(int j=-2;j<=2;++j)row=(row<<1)|g.bit(a[5],int(x)+j);
  // Incidence of violations at +8 and +16 given only the initial
  // change. These use the reference assignment on every free site.
  U failures=0;
  for(int t:{8,16})for(int j=-1;j<=1;++j){
    int y=int(x)+j;
    if(y<0){failures<<=1;continue;}
    int extra=1+int(y==0 && x==0); // mirror doubles the left column
    int live=g.bit(a[t-8],y)+(t==8 && j==0);
    int current=g.three(a[t-16],y)+g.three(a[t-8],y)+g.three(a[t],y)+extra-live;
    failures=(failures<<1)|(g.value(live,current)!=g.bit(a[t-5],y));
  }
  U small=(x<<7)|(central<<3)|three;
  return {which,{x,small,(small<<6)|failures,(x<<17)|(wide<<5)|row,
                 (x<<6)|failures,(x<<9)|(three<<6)|failures}};
}

struct Entry {
  U code,label;
  bool test;
  auto operator<=>(const Entry&)const=default;
};
Score predict(const vector<Features>& f,const vector<U>& label,U kind) {
  vector<Entry> data;data.reserve(f.size());
  for(U i=0;i<f.size();++i)data.push_back({f[i].context[kind],label[i],f[i].source==2});
  sort(data.begin(),data.end());
  Score s;
  struct Item {U train,id,test;};
  vector<Item> counts;
  for(U i=0;i<data.size();){
    U j=i,tests=0;counts.clear();
    while(j<data.size() && data[j].code==data[i].code) {
      U left=j,id=data[j].label;
      while(j<data.size() && data[j].code==data[i].code && data[j].label==id && !data[j].test)++j;
      U split=j;
      while(j<data.size() && data[j].code==data[i].code && data[j].label==id)++j;
      if(split>left)counts.push_back({split-left,id,j-split});
      tests+=j-split;s.train+=split-left;
    }
    s.queries+=tests;
    if(!counts.empty()){s.seen+=tests;++s.keys;s.stored+=counts.size();}
    sort(counts.begin(),counts.end(),[](auto a,auto b){
      return a.train!=b.train?a.train>b.train:a.id<b.id;
    });
    for(U k=0;k<counts.size();++k){
      U n=counts[k].test;
      s.hit1+=!k?n:0;s.hit4+=k<4?n:0;s.hit8+=k<8?n:0;
      s.hit16+=k<16?n:0;s.hit64+=k<64?n:0;s.hit+=n;
    }
    i=j;
  }
  return s;
}

void run(ostream& out,const Table& patterns,const vector<Features>& features,U k,U kind){
  vector<U> order(patterns.size());iota(order.begin(),order.end(),0);
  auto cmp=[&](U i,U j){
    auto& a=patterns[i][k];auto& b=patterns[j][k];
    if(!kind)return a.whole<b.whole;
    return a.edit==b.edit?(kind==2 && a.before<b.before):a.edit<b.edit;
  };
  sort(order.begin(),order.end(),cmp);
  vector<U> label(order.size());
  U m=0;
  for(U i=0;i<order.size();++i){
    if(i && cmp(order[i-1],order[i]))++m;
    label[order[i]]=m;
  }
  for(U feature=0;feature<6;++feature){
    auto s=predict(features,label,feature);
    s.emit(out,ages[k],array{"whole","component","signed"}[kind],
        array{"position","local","local+defects","stencil","defects","bits+defects"}[feature]);
  }
}
} // namespace

int main(int argc,char** argv){
  require(argc==3,"usage: predict scratch_dir output.csv");
  Tree t(string(argv[1])+"/E20.bin",false);
  ifstream f(string(argv[1])+"/E20.events",ios::ate|ios::binary);
  require(f && f.tellg()>0 && f.tellg()%sizeof(Event)==0,"missing fork table");
  vector<Event> events(f.tellg()/sizeof(Event));
  f.seekg(0);f.read((char*)events.data(),sizeof(Event)*events.size());
  require(bool(f),"event input incomplete");
  // Hold out late forks. Remove the entire training event if its
  // ancestor 64 rows before the edit leads to ANY test history.
  vector<uint8_t> test(t.edge.size());
  for(auto& e:events)if(e.h>=1658)test[e.left]=test[e.right]=1;
  for(U i=t.edge.size()-1;i;--i)if(test[i])test[t.edge[i].parent]=1;
  erase_if(events,[&](auto e){
    return e.h<1658 && (e.h>1514 || test[t.up(e.left,24+1+64)]);
  });
  vector<Features> features(events.size());
  Table patterns(events.size());
  Guards gate(t.g);
  #pragma omp parallel for schedule(dynamic,256)
  for(U i=0;i<events.size();++i){
    auto [h,l,r]=events[i];R ux[41],uy[41];
    t.past(l,ux,41);t.past(r,uy,41);
    const R *a=ux+16,*b=uy+16;
    U x=countr_zero(U(*a^*b));
    require(x<10 && *b==(*a|(1u<<x)),"noncanonical orientation");
    features[i]=context(t.g,a,x,h<1658?1:2);
    Switches base,semantic;
    U k=0;
    for(U j=0;j<=d;++j){
      gate.extend(base,semantic,a,b,j);
      if(j!=ages[k])continue;
      auto& p=patterns[i][k++];
      U group=semantic.root(x);
      for(U t=0;t<=j;++t){
        p.whole[t]=a[t]^b[t];
        for(U z=a[t]^b[t];z;z&=z-1){
          U bit=countr_zero(z);
          if(semantic.root(10*t+bit)==group)p.edit[t]|=1u<<bit;
        }
        p.before[t]=p.edit[t]&a[t];
      }
    }
  }
  vector<ostringstream> lines(size(ages)*3);
  #pragma omp parallel for schedule(dynamic,1)
  for(U k=0;k<lines.size();++k)run(lines[k],patterns,features,k/3,k%3);
  ofstream out(argv[2]);
  csv(out,"age","type","feature","training","test","keys","entries","known_key","top1","top4",
      "top8","top16","top64","any");
  for(auto& o:lines)out<<o.str();
}
