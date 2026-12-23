#pragma once
// Read disclosed prefixes by their original checkpoint coordinates.
// Check the saved cut, list contents and bound length before reuse.
#include "tape.hpp"
#include "../fragments/artifact.hpp"

namespace repr::disclosed {
using Tree=fragments::Tree;
using Bound=std::array<Row,48>;
inline std::vector<Bound> attach(const Tree& tree,std::string series) {
  std::vector<Bound> bound(tree.tips.size());
  std::vector<std::string> paths;
  std::ifstream input("experiments/frontier/fragments/sources.tsv");
  std::string row;
  while(std::getline(input,row))
    if(row.starts_with(series+" ")) paths.push_back("build/wave/"+row.substr(row.rfind(' ')+1));
  require(paths.size() && paths.size()<=16,"bad manifest");
  const auto& g=tree.g;
  #pragma omp parallel for schedule(dynamic,1)
  for(U source=0;source<paths.size();++source) {
    std::vector<std::vector<U>> keys;
    U n=0;
    for(U i=0;i<tree.tips.size();++i) {
      auto& t=tree.tips[i];
      if(t.source!=(1U<<source)) continue;
      if(keys.size()<=t.block) keys.resize(t.block+1);
      auto& v=keys[t.block];
      if(v.size()<=t.index) v.resize(t.index+1,none);
      require(v[t.index]==none,"duplicate archive coordinates");
      v[t.index]=i; ++n;
    }
    std::ifstream in(paths[source],std::ios::binary);
    in.exceptions(std::ios::failbit|std::ios::badbit);
    std::string head(4096,0);
    in.read(head.data(),head.size());
    U at=head.find("XNRF");
    require(at<head.size(),"missing table");
    in.seekg(at+4+16+9+5*4+6*8);
    auto word=[&](){Word x;in.read(reinterpret_cast<char*>(&x),8);return x;};
    auto blocks=word();
    require(blocks+1==keys.size(),"wrong number of blocks");
    std::vector<Word> data;
    for(U b=1;b<=blocks;++b) {
      auto len=word();
      require(len>=3 && len<=(1U<<26),"bad block");
      data.resize(len);
      in.read(reinterpret_cast<char*>(data.data()),len*8);
      U h=data[0],m=data[1],pos=2;
      require(m==keys[b].size(),"bad archive index");
      for(U i=0;i<m;++i) {
        U index=keys[b][i];
        auto& r=tree.tips.at(index);
        Word code=data.at(pos++);
        U shared=code&((Word(1)<<56)-1),bits=code>>63?(g.w==10?10:g.w<=12?12:16):16,per=64/bits;
        require(r.bound<=bound[index].size() && r.bound==((code>>56)&127) &&
                shared<h && tree.depth(r.id)==h,"wrong packed depth");
        U j=h-shared-1;
        auto field=[&]() {
          Word v=data.at(pos+j/per)>>(bits*(j%per));++j;
          return U(v)&((1U<<bits)-1);
        };
        require(field()==tree.edge[r.id].value,"last symbol changed");
        for(U k=0;k<r.bound;++k) {
          auto x=field();
          require(x<(1U<<g.w),"bad bound symbol");
          bound[index][k]=x;
        }
        for(U k=0;k<g.slots();++k) {
          auto xs=tree.dom[r.d[k]];
          require(field()+(bits!=16)==xs.size(),"bad domain length");
          for(auto x:xs) require(x==field(),"wrong domain");
        }
        pos+=(j+per-1)/per;
        --n;
      }
      require(pos==len,"extra data");
    }
    require(n==0,"missing bound");
  }
  return bound;
}
} // namespace repr::disclosed
