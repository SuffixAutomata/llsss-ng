// A favorable lookup test: charge the encoding separately, assume
// all exact side masks already exist and keep them for fallback.
#include "questions.hpp"
#include <random>
#include <sstream>

namespace {
using namespace repr;
struct Span {U begin,end;};
template<class F> double timed(F job) {
  auto t=Clock::now();
  job();
  return seconds(t);
}
struct Calls {
  std::vector<Pair> data;
  std::vector<Span> spans;
  std::vector<Byte> expected,observed;
  std::string f;
  explicit Calls(std::string name) : data(load<Pair>(scratch(name)+".pairs")), f(name) {
    auto q=load<Question>(scratch(f)+".questions");
    for(auto v:q) {
      spans.push_back({v.offset,v.offset+v.pairs});
      expected.push_back(v.witnesses!=0);
    }
    observed.resize(spans.size());
  }
  bool exact(Span s) const {
    for(U j=s.begin;j<s.end;++j) if(data[j].left & data[j].right) return true;
    return false;
  }
};

template<class Lane,U count> void measure(Calls& t,Word kernel,Word selected,std::ostream& out) {
  struct Tag {Lane left,right;};
  constexpr U mask=(1U<<count)-1;
  U forget=0;
  for(U j=0;j<64;++j) if((kernel>>j)&1) forget|=j;
  require((64>>std::popcount(forget))==count && std::popcount(selected)==count,"invalid code");
  std::array<std::array<Lane,256>,8> table{};
  for(U j=0;j<8;++j) for(U x=0;x<256;++x) {
    U z=0;
    for(U b=0;b<8;++b) if(x>>b&1) {
      U pos=8*j+b;
      U small=0,k=0;
      for(U i=0;i<6;++i) if(!(forget>>i&1)) small|=((pos>>i)&1)<<k++;
      z|=1U<<small;
      if(selected>>pos&1)
        z|=1U<<(count+std::popcount(selected&((Word(1)<<pos)-1)));
    }
    table[j][x]=z;
  }
  std::vector<Tag> tags(t.data.size());
  auto encode=[&](Word z) {
    Lane v=0;
    for(U j=0;j<8;++j) v|=table[j][z>>(8*j)&255];
    return v;
  };
  double build=timed([&] {
    for(U j=0;j<t.data.size();++j) tags[j]={encode(t.data[j].left),encode(t.data[j].right)};
  });
  auto partial=[&](Span s)->int {
    U seen=0;
    for(U j=s.begin;j<s.end;++j) {
      seen|=tags[j].left&tags[j].right;
      if(seen>mask) return 1;
    }
    return seen ? -1 : 0;
  };
  U unresolved=0;
  for(auto s:t.spans) unresolved+=partial(s)<0;
  auto early=[&](Span s) {
    int z=partial(s);
    return z<0?t.exact(s):bool(z);
  };
  auto lazy=[&](Span s) {
    for(U j=s.begin;j<s.end;++j) {
      U z=tags[j].left&tags[j].right;
      if(z>mask || (z && (t.data[j].left&t.data[j].right))) return true;
    }
    return false;
  };
  for(U random=0;random<=1;++random) {
    std::vector<U> index(t.spans.size());
    std::iota(index.begin(),index.end(),0);
    if(random) {std::mt19937 engine(529);std::shuffle(index.begin(),index.end(),engine);}
    std::array<std::array<double,5>,3> times;
    for(U r=0;r<=5;++r) for(U p=0;p<3;++p) {
      U m=(p+r)%3;
      auto run=[&](auto calc) {
        for(U j=0;j<index.size();++j) {
          U i=random?index[j]:j;
          t.observed[j]=calc(t.spans[i]);
        }
      };
      double dt=timed([&] {
        if(!m) run([&](Span s){return t.exact(s);});
        if(m==1) run(early);
        if(m==2) run(lazy);
      });
      if(r) times[m][r-1]=dt;
      for(U j=0;j<index.size();++j)
        require(t.observed[j]==t.expected[index[j]],"answer changed");
    }
    out<<t.f<<','<<count<<','<<sizeof(Tag)<<','<<random<<','<<unresolved<<','<<build;
    for(auto& v:times) {
      std::sort(v.begin(),v.end());
      out<<','<<v[2];
    }
    out<<'\n';
  }
}
}
int main(int argc,char** argv) {
  require(argc==2,"query result_directory");
  std::string dir=argv[1];
  std::ofstream out(dir+"/query.csv");
  out<<"family,labels,bytes_per_pair,random,unresolved,build_s,exact_s,whole_s,lazy_s\n";
  for(std::string f:{"A","B"}) {
    Calls t(f);
    std::ifstream in(dir+"/codes.csv");
    std::string s;
    U n=0;
    while(std::getline(in,s)) {
      if(s[0]==f[0] || s[2]!=f[0]) continue;
      auto k=s[4]-'0';
      auto end=s.rfind(',');
      Word selected=std::stoull(s.substr(end+1));
      U p=0;
      for(U i=0;i<9;++i) p=s.find(',',p)+1;
      Word kernel=std::stoull(s.substr(p));
      if(k==2) {measure<Byte,4>(t,kernel,selected,out);++n;}
      if(k==3) {measure<Row,8>(t,kernel,selected,out);++n;}
      if(k==4) {measure<U,16>(t,kernel,selected,out);++n;}
    }
    require(n==3,"missing held-out code");
  }
}
