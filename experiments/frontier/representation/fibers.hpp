#pragma once
#include "cuts.hpp"

namespace repr {
struct Fiber {
  Row count,limited;
};
struct Chains {
  // At most five assignments on the anti-diagonal t,t-5,... .
  // The table index is the first chosen row t and the chain length.
  std::array<std::array<std::vector<Fiber>,6>,24> counts;
  explicit Chains(const Cohort& data,bool allocate) {
    if(allocate) for(U t=5;t<24;++t)
      for(U r=2;r<=t/5+1;++r) counts[t][r].resize(data.n);
  }
  void disk(bool write,std::string tag) {
    std::fstream file;
    file.exceptions(std::ios::failbit|std::ios::badbit);
    file.open(scratch(tag)+".fibers",(write ? std::ios::out : std::ios::in)|std::ios::binary);
    for(U t=5;t<24;++t) for(U k=2;k<=t/5+1;++k) {
      auto& v=counts[t][k];
      auto* base=reinterpret_cast<char*>(v.data());
      if(write) file.write(base,v.size()*sizeof(Fiber));
      else file.read(base,v.size()*sizeof(Fiber));
    }
  }
  U number(const Cohort& d,U t,U r,U i,bool limit) const {
    if(r==1) return (limit?d.two:d.one)[t][i];
    auto& x=counts[t][r][i];
    return limit?x.limited:x.count;
  }
  void fill(const Cohort& d) {
    auto table=make_table();
    // Pull a set of allowed outputs back through one row function.
    // Each input has at most one output. Its exterior must also pass.
    #pragma omp parallel
    {
      std::array<Row,1024> v{},w{};
      #pragma omp for schedule(dynamic,2048)
      for(U i=0;i<d.n;++i) {
        auto y=[&](int t){return t<0 ? d.root.path[t+16] : d.row[t][i];};
        for(int last=0;last<19;++last) {
          U n=0,lim=0;
          auto include=[&](Row x) {
            bool ok=table.direct(y(last-8),x,y(last+3));
            v[n++]=x|(U(ok)<<10);
            lim+=ok;
          };
          if(last<5) for(auto x:d.root.domain[last]) include(x);
          else table.enumerate(y(last-16),y(last-8),y(last-5),include);
          require(n==d.one[last][i] && lim==d.two[last][i],"incorrect initial fiber");
          auto a=v.data(),b=w.data();
          for(int t=last+5,r=2;t<24;t+=5,++r) {
            U m=0,live=0;
            for(U j=0;j<n;++j) {
              Row marker=a[j]&1024;
              table.enumerate(y(t-16),y(t-8),a[j]&1023,[&](Row x) {
                b[m++]=x|marker;
                live+=marker>>10;
              });
            }
            require(m<=1024 && live>0,"bad composite preimage");
            counts[t][r][i]={Row(m),Row(live)};
            n=m;
            std::swap(a,b);
          }
        }
      }
    }
    // Independent direction. Exhaust the 1,024 inputs to the local
    // composed map at regularly spaced archived contexts.
    #pragma omp parallel for schedule(dynamic)
    for(U i=0;i<d.n;i+=4093) {
      auto y=[&](int t){return t<0 ? d.root.path[t+16] : d.row[t][i];};
      for(int t=5;t<24;++t) for(int r=2;r<=t/5+1;++r) {
        U count=0,limited=0;
        for(U p=0;p<1024;++p) {
          Row x=p;
          for(int j=0;j<r;++j) {
            int h=t-5*j;
            if(h<5 && !std::ranges::binary_search(d.root.domain[h],x)) break;
            Row output=table.evolve(y(h-16),y(h-8),x);
            if(output>=1024) break;
            if(j+1==r && output==y(h-5)) {
              ++count;
              limited+=table.direct(y(h-8),x,y(h+3));
            }
            x=output;
          }
        }
        require(count==counts[t][r][i].count && limited==counts[t][r][i].limited,"composition disagrees");
      }
    }
  }
};
} // namespace repr
