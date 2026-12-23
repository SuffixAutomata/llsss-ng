// Counts for every causally saturated shape in a three-period box.
#include "cuts.hpp"
#include <sstream>

using namespace repr;
int main(int argc,char** argv) {
  require(argc==3,"skyline A|B all|kept|lag");
  auto start=Clock::now();
  Cohort data(argv[1],argv[2],true);
  Terrain sky(4);
  std::cout<<"code,depth,maxq,groups";
  for(auto kind:{"one","two"}) for(U s=0;s<8;++s) std::cout<<','<<kind<<s;
  std::cout<<'\n';
  std::vector<std::string> lines(shapes);
  #pragma omp parallel
  {
    std::vector<U> link;
    for(U k=0;k<=24;++k) {
      #pragma omp for schedule(dynamic,1)
      for(U z=0;z<sky.levels[k].size();++z) {
        U m=sky.levels[k][z];
        sky.make(data,m,link);
        auto& a=sky.cuts[m];
        std::ostringstream out;
        out<<m<<','<<k<<','<<a.peak<<','<<a.n;
        for(U pass=0;pass<2;++pass) for(U s=0;s<8;++s) {
          U t=a.pos[s];
          Word count=0;
          if(t<24 && a.q[s]>0 && (!pass || a.q[s]>=2)) {
            const auto& cost=(pass?data.two:data.one)[t];
            for(U i=0;i<data.n;++i) if(a.at(i)==i) count+=cost[i];
            require(count>=a.n,"no inverse");
          }
          out<<','<<count;
        }
        lines[m]=out.str();
      }
      #pragma omp single
      {
        for(auto m:sky.levels[k]) std::cout<<lines[m]<<'\n';
        if(k) for(auto m:sky.levels[k-1]) std::vector<U>().swap(sky.cuts[m].group);
        if(k%4==0) std::cerr<<argv[1]<<' '<<argv[2]<<" h "<<k<<" after "<<seconds(start)<<"s\n";
      }
    }
  }
  require(sky.cuts.back().n==data.n,"nonunique complete records");
}
