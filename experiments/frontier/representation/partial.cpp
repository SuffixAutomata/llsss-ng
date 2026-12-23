// Exact and one-sided partial classifiers under a promised input
// universe. Every rule here is a match on a subset of phase words.
#include "population.hpp"
#include <iomanip>

namespace {
using namespace language;
struct Count {
  W keys[2]{},only[2]{},covered[2]{},work[2]{};
  W distinct=0,mixed=0;
};

struct Solve {
  const Population& data;
  const Coordinates& co;
  std::string sample;
  std::vector<char> y;
  std::vector<signed char> length;
  std::vector<std::array<U,2>> first;
  std::vector<U> best,mask,cheap;
  std::vector<double> ratio;
  U total=0;
  explicit Solve(const Population& p,const Coordinates& c,std::string mode) :
    data(p),co(c),sample(mode),y(p.classes(mode)),length(y.size(),6),
    first(y.size()),best(y.size()),mask(y.size()),cheap(y.size()),ratio(y.size(),6.) {
    total=std::count(y.begin(),y.end(),1);
  }
  void run(std::ostream& subsets,std::ostream& curve,std::ostream& covers) {
    std::array<Count,6> sum{};
    for(int k=1;k<=5;++k) {
      for(U m=1;m<=full;++m) if(std::popcount(m)==k) {
        Count c;
        first.assign(co.count(m),{});
        for(U i=0;i<y.size();++i) ++first[co.id(m,i)][U(y[i])];
        for(auto [a,b]:first) {
          c.distinct+=a||b;
          c.mixed+=a&&b;
          c.keys[0]+=a>0;c.keys[1]+=b>0;
          c.only[0]+=a && !b;c.only[1]+=b && !a;
        }
        for(U i=0;i<y.size();++i) {
          auto& row=first[co.id(m,i)];
          U z=y[i];
          if(row[1-z]) continue;
          ++c.covered[z];
          c.work[z]+=data.work[i];
          if(length[i]>k) {
            length[i]=k;
            ++sum[k].covered[z];
            sum[k].work[z]+=data.work[i];
          }
          if(z) {
            if(row[1]>best[i]) {best[i]=row[1];mask[i]=m;}
            double unit=double(k)/row[1];
            if(unit<ratio[i]) {ratio[i]=unit;cheap[i]=m;}
          }
        }
        auto& s=sum[k];
        subsets<<sample<<','<<m<<','<<k<<','<<c.distinct<<','<<c.mixed;
        for(U z=0;z<2;++z) {
          s.keys[z]+=c.keys[z];s.only[z]+=c.only[z];
          subsets<<','<<c.keys[z]<<','<<c.only[z]<<','<<c.covered[z]<<','<<c.work[z];
        }
        subsets<<'\n';
      }
      auto& s=sum[k];
      curve<<sample<<','<<k<<','<<y.size()<<','<<total;
      for(U z=0;z<2;++z)
        curve<<','<<s.keys[z]<<','<<s.only[z]<<','<<s.covered[z]<<','<<s.work[z];
      curve<<'\n';
    }
    require(std::ranges::all_of(length,[](auto v){return v<=5;}),"unresolved tuple");
    // Group targets that chose the same highest-coverage signature.
    // The union of chosen signatures is a constructive upper bound.
    std::vector<W> signatures;
    double lb=0,cost=0;
    for(U i=0;i<y.size();++i) if(y[i]) {
      require(best[i]>0 && ratio[i]<=5,"no complete signature");
      lb+=1./best[i];
      cost+=ratio[i];
    }
    for(auto by_words:{false,true}) {
      signatures.clear();
      for(U i=0;i<y.size();++i) if(y[i]) {
        U m=by_words ? cheap[i] : mask[i];
        signatures.push_back((W(m)<<32)|co.id(m,i));
      }
      std::sort(signatures.begin(),signatures.end());
      signatures.erase(std::unique(signatures.begin(),signatures.end()),signatures.end());
      W words=0;
      std::array<U,6> histogram{};
      for(auto e:signatures) {
        U n=std::popcount(e>>32);
        words+=n;++histogram[n];
      }
      covers<<sample<<','<<(by_words?"size":"terms")<<','<<y.size()<<','<<total<<','
            <<std::setprecision(14)<<lb<<','<<cost<<','<<signatures.size()<<','<<words;
      for(U k=1;k<=5;++k) covers<<','<<histogram[k];
      covers<<'\n';
    }
  }
};
}
int main(int argc,char** argv) {
  require(argc==3,"partial A|B file_stem");
  std::string prefix=argv[2];
  Population p(argv[1]);
  Coordinates c(p.words);
  std::ofstream subsets(prefix+".subsets.csv"),curve(prefix+".pure.csv"),covers(prefix+".covers.csv");
  subsets<<"test,mask,k,keys,mixed,other_keys,only_other,pure_other,other_choices,"
            "target_keys,only_target,pure_target,target_choices\n";
  curve<<"test,k,universe,target,other_keys,only_other,first_other,other_choices,"
          "target_keys,only_target,first_target,target_choices\n";
  covers<<"test,by,universe,target,lower_terms,lower_words,terms,words,n1,n2,n3,n4,n5\n";
  for(auto s:{"physical","in16","random16","keep","random40"}) {
    Solve test(p,c,s);
    test.run(subsets,curve,covers);
    std::cerr<<prefix<<' '<<s<<" universe "<<test.y.size()<<" targets "<<test.total<<'\n';
  }
}
