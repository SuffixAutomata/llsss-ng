#pragma once
#include "tape.hpp"
namespace repr {
struct Feature {
  std::array<U,5> ids;
  std::array<Row,5> sizes, varying;
  std::array<U,5> pairs;
  U fixed;
  Word product,cycles;
};
static_assert(sizeof(Feature)==80);

inline U reference(const std::string& family,const std::vector<Trial>& inputs) {
  if(family!="A") return none;
  std::ifstream in(scratch("ships/b36s245-3c8-w20even-span2120.rows"));
  std::string line;
  require(bool(std::getline(in,line)),"missing flattened reference");
  List rows;
  Row x;
  while(in>>x) rows.push_back(x);
  require(rows.size()==2120,"wrong reference");
  auto s=seed(family);
  require(std::equal(s.path.begin(),s.path.end(),rows.begin()+1866),"reference seed disagrees");
  for(U i=0;i<inputs.size();++i)
    if(std::equal(inputs[i].path.begin(),inputs[i].path.end(),rows.begin()+1882)) return i;
  throw std::logic_error("reference prefix missing");
}
} // namespace repr
