// What does a six-bit interface have to transmit? Two fixed lossy
// transfers: allow equality of labels on the two sides (overestimate)
// or require a common member of a selected set (underestimate).
#include "tape.hpp"
#include <cmath>
#include <set>
#include <omp.h>

namespace {
using namespace repr;
struct Pair {Word left,right;};
struct Question {U offset,pairs;Word witnesses;};
constexpr Word bit(U i) {return Word(1)<<i;}
using Colors=std::array<Byte,64>;
template<class F> void each(Word mask,F func) {
  for(;mask;mask&=mask-1) func(std::countr_zero(mask));
}
constexpr U index(U x,U y) {return 64*std::min(x,y)+std::max(x,y);}
using Weights=std::array<U,4096>;
using Counts=std::array<U,7>;
struct Data {
  std::vector<Pair> sides;
  std::vector<Question> questions;
  std::vector<Row> edges;
  std::vector<U> start;
  std::vector<Word> differences;
  std::string f;
  explicit Data(std::string name,std::string prefix):sides(load<Pair>(scratch(name)+".pairs")),
      questions(load<Question>(scratch(name)+".questions")),f(name) {
    Weights stamp{},count{};
    start.push_back(0);
    U i=0,empty=0;
    for(auto& v:questions) if(!v.witnesses) {
      ++i;
      Word diff=0;
      for(U j=v.offset;j<v.offset+v.pairs;++j) {
        auto [a,b]=sides[j];
        require(!(a&b),"negative with witness");
        if(b) each(a,[&](U x){
          each(b,[&](U y) {
            diff|=bit(x^y);
            U key=index(x,y);
            if(stamp[key]!=i) {
              edges.push_back(key);
              stamp[key]=i;
              ++count[key];
            }
          });
        });
      }
      empty+=!diff;
      differences.push_back(diff);
      start.push_back(edges.size());
    }
    std::array<U,3> pair_stats{0,none,0};
    for(U x:count) if(x) {
      ++pair_stats[0];
      pair_stats[1]=std::min(pair_stats[1],x);
      pair_stats[2]=std::max(pair_stats[2],x);
    }
    auto out=std::ofstream(prefix+".conflict.csv");
    out<<"family,calls,negative,independent,edges,distinct,minimum,maximum\n";
    out<<name<<','<<questions.size()<<','<<i<<','<<empty<<','<<edges.size()<<','
       <<pair_stats[0]<<','<<pair_stats[1]<<','<<pair_stats[2]<<'\n';
    out=std::ofstream(prefix+".alphabet.csv");
    out<<"side,records,distinct,singletons,unique_values,smallest_singleton,largest_singleton,zero,"
          "bits,common_64,common_4096\n";
    for(auto s:{"left","right","witness"}) {
      bool witness=s[0]=='w';
      std::vector<Word> all;
      if(witness) for(auto& q:questions) all.push_back(q.witnesses);
      else for(auto& p:sides) all.push_back(s[0]=='l'?p.left:p.right);
      std::sort(all.begin(),all.end());
      std::vector<U> freq;
      U low=none,high=0,unique=0,n=0,zero=0;
      double bits=0;
      for(U l=0,r;l<all.size();l=r) {
        r=l+1;
        while(r<all.size() && all[l]==all[r]) ++r;
        U c=r-l;
        freq.push_back(c);
        double p=double(c)/all.size();
        bits-=p*std::log2(p);
        if(!all[l]) zero=c;
        if(std::has_single_bit(all[l])) {
          ++unique; n+=c;
          low=std::min(low,c);high=std::max(high,c);
        }
      }
      std::sort(freq.rbegin(),freq.rend());
      out<<s<<','<<all.size()<<','<<freq.size()<<','<<n<<','<<unique<<','<<low<<','<<high<<','
         <<zero<<','<<std::setprecision(10)<<bits;
      for(U k:{64,4096}) out<<','<<std::accumulate(freq.begin(),freq.begin()+std::min<U>(freq.size(),k),Word(0));
      out<<'\n';
    }
    sides.clear();
    sides.shrink_to_fit();
  }

  U reject(const Colors& colors,Weights* losses=nullptr) const {
    Weights stamp{};
    U n=0;
    for(U i=0;i<differences.size();++i) {
      U l=start[i],r=start[i+1];
      U j=l;
      for(;j<r;++j) if(colors[edges[j]>>6]==colors[edges[j]&63]) break;
      if(j<r) continue;
      ++n;
      if(losses) for(;l<r;++l) {
        U cell=index(colors[edges[l]>>6],colors[edges[l]&63]);
        if(stamp[cell]!=i+1) {++(*losses)[cell]; stamp[cell]=i+1;}
      }
    }
    return n;
  }
  // One hierarchy, greedily minimize *newly lost calls* at each merge.
  std::array<Colors,7> hierarchy() const {
    std::array<Colors,7> result;
    Colors c;
    std::iota(c.begin(),c.end(),0);
    Word active=~Word(0);
    for(U k=64;;--k) {
      if(std::has_single_bit(k)) result[std::countr_zero(k)]=c;
      if(k==1) break;
      Weights cost{};
      reject(c,&cost);
      U best=none;
      each(active,[&](U i){ each(active,[&](U j) {
        if(i<j && (best==none || cost[index(i,j)]<cost[best])) best=index(i,j);
      }); });
      U a=best>>6,b=best&63;
      for(auto& x:c) if(x==b) x=a;
      active^=bit(b);
    }
    return result;
  }
  std::array<Word,7> representatives() const {
    std::array<Word,7> result{};
    Word chosen=0;
    for(U k=1;k<=64;++k) {
      std::array<U,64> gain{};
      for(auto& q:questions) if(!(q.witnesses&chosen)) each(q.witnesses,[&](U j){++gain[j];});
      U best=none;
      each(~chosen,[&](U j){if(best==none || gain[j]>gain[best]) best=j;});
      chosen|=bit(best);
      if(std::has_single_bit(k)) result[std::countr_zero(k)]=chosen;
    }
    return result;
  }
  U accept(Word chosen) const {
    return std::ranges::count_if(questions,[&](const Question& v){return (chosen&v.witnesses)!=0;});
  }
};

struct Linear {
  Word kernel;
  U bits;
  bool literal;
  std::array<U,2> hits;
};
std::vector<Linear> codes() {
  std::set<Word> all{1};
  std::vector<Word> queue{1};
  for(U i=0;i<queue.size();++i) {
    auto k=queue[i];
    each(~k,[&](U v){
      auto z=k;
      each(k,[&](U u){z|=bit(u^v);});
      if(all.insert(z).second) queue.push_back(z);
    });
  }
  std::vector<Linear> candidates;
  U count=0;
  for(auto a:all) {
    U m=0;
    each(a,[&](U j){m|=j;});
    U n=std::popcount(a);
    require(std::has_single_bit(n),"invalid subspace size");
    bool literal=(1U<<std::popcount(m))==n;
    count+=literal;
    candidates.push_back({a,U(6-std::countr_zero(n)),literal,{}});
  }
  require(count==64 && candidates.size()==2825,"linear channel count");
  return candidates;
}
void adaptive(const Data& d,std::vector<Linear>& v,U f,std::ostream& out) {
  Counts linear{},literal{};
  #pragma omp parallel
  {
    std::vector<U> value(v.size());
    Counts local{},direct{};
    #pragma omp for schedule(static)
    for(U i=0;i<d.differences.size();++i) {
      Word diff=d.differences[i];
      U a=6,b=6;
      for(U j=0;j<v.size();++j) {
        auto& c=v[j];
        if(diff&c.kernel) continue;
        ++value[j];
        a=std::min(a,c.bits);
        if(c.literal) b=std::min(b,c.bits);
      }
      ++local[a];++direct[b];
    }
    #pragma omp critical
    {
      for(U j=0;j<v.size();++j) v[j].hits[f]+=value[j];
      for(U j=0;j<=6;++j) {linear[j]+=local[j];literal[j]+=direct[j];}
    }
  }
  for(U j=0;j<=6;++j) out<<d.f<<','<<j<<','<<literal[j]<<','<<linear[j]<<'\n';
}
} // namespace
int main(int argc,char** argv) {
  require(argc==2,"codes results_directory");
  std::string dir=argv[1];
  std::array<Data,2> data{Data("A",dir+"/A"),Data("B",dir+"/B")};
  auto v=codes();
  auto out=std::ofstream(dir+"/adaptive.csv");
  out<<"family,minimum_bits,literal,linear\n";
  for(U i=0;i<2;++i) adaptive(data[i],v,i,out);
  auto fixed=std::ofstream(dir+"/codes.csv");
  fixed<<"train,test,bits,negative,positive,literal,linear,merged,restricted,mask_kernel,"
         "linear_kernel,colors,anchors\n";
  for(U i=0;i<2;++i) {
    const auto& train=data[i];
    auto c=train.hierarchy();
    auto anchors=train.representatives();
    for(U j=0;j<=6;++j) {
      const Linear *p=nullptr,*q=nullptr;
      for(auto& a:v) if(a.bits==j) {
        if(a.literal && (!p || a.hits[i]>p->hits[i])) p=&a;
        if(!q || a.hits[i]>q->hits[i]) q=&a;
      }
      for(U k=0;k<2;++k) {
        auto& t=data[k];
        auto reject=t.reject(c[j]);
        auto accept=t.accept(anchors[j]);
        U no=t.differences.size(),yes=t.questions.size()-no;
        require(p && q && reject<=no && accept<=yes && (j<6 || (reject==no && accept==yes)),"bad channel");
        fixed<<train.f<<','<<t.f<<','<<j<<','<<no<<','<<yes<<','<<p->hits[k]<<','<<q->hits[k]
             <<','<<reject<<','<<accept<<','<<p->kernel<<','<<q->kernel<<",\"";
        for(U a=0;a<64;++a) fixed<<(a?" ":"")<<U(c[j][a]);
        fixed<<"\","<<anchors[j]<<'\n';
      }
    }
  }
}
