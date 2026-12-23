// Candidate counts before sharing any inverse steps. At each state
// consider exactly the anti-diagonal determined by the chosen row.
#include "fibers.hpp"
#include <sstream>

using namespace repr;
int main(int argc,char** argv) {
  require(argc==3,"composition A|B all|kept|lag");
  auto start=Clock::now();
  std::string tag=std::string(argv[1])+"."+argv[2];
  Cohort data(argv[1],argv[2],true);
  Chains counts(data,true);
  counts.fill(data);
  counts.disk(true,tag);
  std::cerr<<tag<<" composed in "<<seconds(start)<<"s\n";
  Terrain sky(4);
  std::cout<<"code,start,after,length,groups,possible,limited,generated,filtered\n";
  std::vector<std::string> lines(shapes);
  #pragma omp parallel
  {
    std::vector<U> link;
    for(U k=0;k<24;++k) {
      #pragma omp for schedule(dynamic,1)
      for(U z=0;z<sky.levels[k].size();++z) {
        U m=sky.levels[k][z];
        sky.make(data,m,link);
        const auto& a=sky.cuts[m];
        std::ostringstream out;
        a.moves([&](U s,U target,U r){
          if(r<2) return;
          U t=a.pos[s],j=s;
          for(U i=1;i<r;++i) j=next_phase(j);
          require(t==a.pos[j]+5*(r-1),"wrong chain");
          bool extra=a.q[j]>1;
          Word single=0,limited=0,total=0,filtered=0;
          for(U h=1;h<=r;++h) {
            U x=t-5*(r-h);
            Word n=0,l=0;
            for(U i=0;i<data.n;++i) if(a.at(i)==i) {
              n+=counts.number(data,x,h,i,false);
              if(extra) l+=counts.number(data,x,h,i,true);
            }
            single=n;
            limited=extra?l:n;
            total+=single;
            filtered+=limited;
          }
          out<<m<<','<<s<<','<<target<<','<<r<<','<<a.n<<','<<single<<','<<limited<<','
             <<total<<','<<filtered<<'\n';
        });
        lines[m]=out.str();
      }
      #pragma omp single
      {
        for(auto m:sky.levels[k]) std::cout<<lines[m];
        if(k) for(auto m:sky.levels[k-1]) std::vector<U>().swap(sky.cuts[m].group);
      }
    }
  }
}
