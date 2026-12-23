#pragma once
#include "tape.hpp"
namespace repr {
// mask=0 is always an unproved result, including a budget exit.
struct Proof {
  Row mask=0, work=0;
};
struct Branch {
  U mask:17;
  U stage:3;
  U spare:12;
};
inline std::vector<U> offsets(const Tape& t) {
  std::vector<U> o(t.nodes.size()+1);
  for(U i=0;i<t.nodes.size();++i) o[i+1]=o[i]+t.nodes[i].tried;
  return o;
}
struct Proofs {
  std::vector<U> base;
  std::vector<Proof> claims;
  std::vector<Branch> branches;
  Proofs(const Tape& t,std::string file)
      : base(offsets(t)), claims(load<Proof>(file+".claims")), branches(load<Branch>(file+".branches")) {
    require(claims.size()==t.nodes.size() && branches.size()==base.back(),"bad proof sizes");
  }
};
} // namespace repr
