#pragma once
#include "strip.hpp"
#include "../contacts/replay.hpp"

namespace repr {
using Standard=rlife::llsss::rows::Projection<16>;
struct Call {
  Row a,c,d,e,f;
  U start,n,m;
  bool answer;
};
struct Recorder:Standard {
  using Standard::Standard;
  using Row=even20::Row;
  mutable std::vector<Call> calls;
  mutable List values;
  bool chain(Row a,const List& bs,Row c,Row d,Row e,Row f,const List& ys)const {
    bool ok=Standard::chain(a,bs,c,d,e,f,ys);
    calls.push_back({a,c,d,e,f,U(values.size()),U(bs.size()),U(ys.size()),ok});
    values.insert(values.end(),bs.begin(),bs.end());
    values.insert(values.end(),ys.begin(),ys.end());
    return ok;
  }
};

struct Certificate {
  U call;
  Byte left,right;
  Letters letters;
};
static_assert(sizeof(Certificate)==28);

struct Pair {Word left,right;};
struct Question {U offset,pairs;Word witnesses;};
} // namespace repr
