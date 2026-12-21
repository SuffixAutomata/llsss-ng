#pragma once
#include "shapes.hpp"

namespace fragments {
// A fixed partition tree. At depth d split on the first d recorded
// rows, leaving every cell in the common prefix fixed. Comparisons
// across policies always use identical nodes and descendants.
struct Branch {
  U lo,hi,parent,depth;
  U count() const{return hi-lo;}
};
struct Price {
  W pairs=0;                 // all combinations of conditional projections
  U arms=0,common=0,label=0; // two arm sizes, overlap count, sum min(L,R)
  U false_paths=0;
  W false_work=0;            // rejected trials passing both kept projections
};
inline vector<Seam> alternatives() {
  auto a=shapes(even_geo(),24);
  auto i=find_if(a.begin(),a.end(),[](auto& s){return s.shape=="44444444";});
  require(i!=a.end(),"no center seam");iter_swap(a.begin(),i);
  for(U x:{3u,5u,2u,6u,1u,7u})a.push_back(make_seam(10,24,vector<U>(8,x),2));
  return a;
}

struct Archive {
  vector<Branch> nodes;
  vector<U> levels;
  vector<vector<Price>> prices;
  U height()const{return levels.size()-2;}
  U total()const{return nodes.front().count();}
  U start(U h)const{return levels.at(h);}
  void write(string name)const{
    ofstream f(name,ios::binary);
    auto data=[&](const auto& a){
      W size=a.size();f.write((const char*)&size,8);
      f.write((const char*)a.data(),size*sizeof(a[0]));
    };
    data(nodes);data(levels);
    for(const auto& a:prices)data(a);
    f.close();require(bool(f),"cannot save statistics");
  }
  void read(string name){
    ifstream f(name,ios::binary);
    auto data=[&](auto& a){
      W n=0;f.read((char*)&n,8);
      require(n>0 && n<=50000000,"invalid size in statistics");
      a.resize(n);
      require(bool(f.read((char*)a.data(),n*sizeof(a[0]))),"truncated statistics");
    };
    data(nodes);data(levels);
    prices.resize(alternatives().size());
    for(auto& a:prices){
      data(a);require(a.size()==nodes.size(),"branch count changed");
    }
    require(f.peek()==EOF,"extra statistics");
  }
};
} // namespace fragments
