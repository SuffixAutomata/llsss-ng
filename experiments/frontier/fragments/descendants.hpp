#pragma once
#include "artifact.hpp"
namespace fragments {
// Longest recorded continuation from each prefix, capped at 64 rows.
inline vector<uint8_t> reach(const Tree& t) {
  vector<uint8_t> length(t.edge.size());
  for(U i=length.size()-1;i;--i) {
    auto& v=length[t.edge[i].parent];
    v=max<U>(v,min<U>(64,length[i]+1));
  }
  return length;
}
} // namespace fragments
