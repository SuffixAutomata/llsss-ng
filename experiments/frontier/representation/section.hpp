#pragma once
// At a chronological prefix of length h, keep the five existing lists
// and the five binary necessary conditions. Only paths in T are replayed.
#include "walks.hpp"

namespace repr {
using Cycle = rlife::llsss::rows::ProjectedCycle<16>;
struct Section {
  const rlife::llsss::rows::Order order{rlife::llsss::Geometry::parse("3c8-f2b")};
  const Cycle cycle{order,rlife::llsss::RuleTable::parse("B36/S245"),
                    rlife::llsss::EdgeMode::Even,10,false};
  Cycle::Payload payload{};
  std::array<Cycle::State,25> stack;
  std::array<Row,40> buf{};
  Row* const root=buf.data()+16;
  std::array<Rows,5> lists;
  using Tuple=std::array<Row,5>;
  std::vector<Tuple> seen;
  Word chrono=0,labels=0;
  struct Candidate { U path,pos,x; bool direct; };
  std::vector<Candidate> tried;
  explicit Section(const Record& s) {
    std::copy_n(s.path.data(),16,buf.data());
    std::copy(s.domain.begin(),s.domain.end(),payload.begin());
    cycle.load(stack[0],payload);
  }
  // Index the distinct prefixes at both ends of this five-row block.
  static auto ranges(const std::vector<Trial>& input,U depth) {
    std::vector<U> start,ends;
    for(U i=0;i<input.size();++i) {
      const auto& x=input[i].path;
      U n=i ? std::mismatch(x.begin(),x.begin()+depth+5,input[i-1].path.begin()).first-x.begin() : 0;
      if(n<depth) start.push_back(ends.size());
      if(n<depth+5) ends.push_back(i);
    }
    start.push_back(ends.size());
    return std::pair{start,ends};
  }
  void open(const std::vector<Trial>& input,U h,std::span<const U> sample) {
    seen.clear();tried.clear();chrono=labels=0;
    U first=0;
    for(U i:sample) {
      const auto& path=input[i].path;
      if(!seen.empty())
        first=std::mismatch(path.begin()+h,path.begin()+h+5,root+h).first-path.begin();
      for(U t=first;t<h+5;++t) {
        if(t>=h) {
          if(t==h && seen.empty())
            for(U k=0;k<5;++k) lists[k]=*stack[h].lists[(h+k)%8];
          // At the first changed row the parent has already paid once.
          if(seen.empty() || t>first) {
            const auto& dest=*stack[t].lists[(t+3)%8];
            auto original=lists[t-h];
            U j=0;
            for(Row x:*stack[t].lists[t%8]) {
              while(j<original.size() && original[j]<x) ++j;
              require(j<original.size() && original[j]==x,"enlarged visible domain");
              bool out=std::ranges::any_of(dest,[&](Row y){return cycle.table.direct(root[int(t)-8],x,y);});
              tried.push_back({U(seen.size()),t-h,j,out});
              ++chrono;
            }
          }
          ++labels;
        }
        require(cycle.extend(root+t,t%8,SIZE_MAX,stack[t],stack[t+1],path[t]),"lost trial at block");
      }
      auto& y=seen.emplace_back();
      for(U k=0;k<5;++k) {
        auto it=std::lower_bound(lists[k].begin(),lists[k].end(),path[h+k]);
        require(it!=lists[k].end() && *it==path[h+k],"lost domain member");
        y[k]=it-lists[k].begin();
      }
    }
  }
  bool edge(U h,int k,Row x,Row y) const {
    auto* t=root+h;
    return k<2 ? cycle.table.direct(t[k-8],x,y) :
                 cycle.table.through(t[k-8],x,t[k-13],t[k-5],y);
  }
};
constexpr U forward(U i) {return (i+3)%5;}
constexpr U backward(U i) {return (i+2)%5;}
struct Matrix {
  U n,m,width;
  std::vector<Word> bits;
  void clear(U rows,U cols) {
    n=rows;m=cols;width=(m+63)/64;
    bits.assign(n*width,0);
  }
  bool test(U x,U y) const {return bits[x*width+y/64]>>(y%64)&1;}
  void set(U x,U y) {bits[x*width+y/64]|=Word(1)<<(y%64);}
  template<class Fn> void each(U x,Fn visit) const {
    for(U j=0;j<width;++j) {
      Word b=bits[x*width+j];
      while(b) {
        visit(j*64+std::countr_zero(b));
        b&=b-1;
      }
    }
  }
  void product(const Matrix& a,const Matrix& b) {
    require(a.m==b.n,"bad matrix");
    clear(a.n,b.m);
    for(U x=0;x<n;++x) a.each(x,[&](U z){
      for(U j=0;j<width;++j) bits[x*width+j]|=b.bits[z*width+j];
    });
  }
  U intersection(U x,const Matrix& b,U y) const {
    U k=0;
    for(U j=0;j<width;++j) k+=std::popcount(bits[x*width+j]&b.bits[y*width+j]);
    return k;
  }
};
struct Ring {
  std::array<U,5> n,size;
  Matrix reach[5][5],rev[5][5];
  Word pairs=0,edges=0,compositions=0;
  std::vector<Word> prev,next;
  void make(const Section& at,U h) {
    pairs=edges=compositions=0;
    for(U i=0;i<5;++i) n[i]=at.lists[i].size();
    for(U i=0;i<5;++i) {
      U j=forward(i);
      reach[i][j].clear(n[i],n[j]);
      pairs+=n[i]*n[j];
      for(U x=0;x<n[i];++x) for(U y=0;y<n[j];++y)
        if(at.edge(h,i,at.lists[i][x],at.lists[j][y])) {
          reach[i][j].set(x,y);++edges;
        }
      for(auto& a:at.seen) require(reach[i][j].test(a[i],a[j]),"block not in local ring");
    }
    for(U len=2;len<=5;++len) for(U i=0;i<5;++i) {
      U j=(i+3*len)%5,k=backward(j);
      reach[i][j].product(reach[i][k],reach[k][j]);
      compositions+=n[i]*n[j];
    }
    for(U i=0;i<5;++i) for(U j=0;j<5;++j) {
      auto& a=reach[i][j];
      if(i==j) {
        size[i]=0;
        for(U x=0;x<n[i];++x) size[i]+=a.test(x,x);
        require(size[i],"empty block");
      } else {
        auto& b=rev[j][i];
        b.clear(n[j],n[i]);
        for(U x=0;x<n[i];++x) a.each(x,[&](U y){b.set(y,x);});
      }
    }
  }
  bool member(const Section::Tuple& t,U mask,U i,U x) const {
    if(!mask) return reach[i][i].test(x,x);
    U l=backward(i),r=forward(i);
    while(!(mask>>l&1)) l=backward(l);
    while(!(mask>>r&1)) r=forward(r);
    return reach[l][i].test(t[l],x) && reach[i][r].test(x,t[r]);
  }
  U supported(const Section::Tuple& t,U mask,U i) const {
    if(!mask) return size[i];
    U l=backward(i),r=forward(i);
    while(!(mask>>l&1)) l=backward(l);
    while(!(mask>>r&1)) r=forward(r);
    // Only the segment between the nearest pins affects i.
    return reach[l][i].intersection(t[l],rev[r][i],t[r]);
  }
  // Boolean transfer through omitted slots, integer transfer between
  // retained ones. Every projected tuple counts once regardless of
  // how many lifts it admits.
  Word projection(U mask) {
    if(!mask) return 1;
    U pivot=std::countr_zero(mask);
    for(U k=0;k<5;++k) if((mask>>k&1) && n[k]<n[pivot]) pivot=k;
    if(std::has_single_bit(mask)) return size[pivot];
    Word count=0;
    for(U v=0;v<n[pivot];++v) {
      if(!reach[pivot][pivot].test(v,v)) continue;
      prev.assign(n[pivot],0);prev[v]=1;
      U i=pivot;
      do {
        U j=forward(i);
        while(!(mask>>j&1)) j=forward(j);
        const auto& edge=reach[i][j];
        if(j==pivot) {
          for(U x=0;x<n[i];++x) if(edge.test(x,v)) count+=prev[x];
        } else {
          next.assign(n[j],0);
          for(U x=0;x<n[i];++x) if(prev[x]) edge.each(x,[&](U y){next[y]+=prev[x];});
          prev.swap(next);
        }
        i=j;
      } while(i!=pivot);
    }
    return count;
  }
};
} // namespace repr
