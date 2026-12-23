#pragma once
// Exact local counts for a candidate value x at D0, using only
// previously committed rows and the given lists. No child extension.
#include "tape.hpp"
#include <rlife/row_support.hpp>

namespace repr {
struct Mass {
  Word inverse=0, distinct=0, outgoing=0, incoming=0, weighted=0;
  Word pair() const {return incoming*outgoing;}
  Word short_path() const {return weighted*outgoing;}
};

// Assume 0<2k<p<3k, coprime, w<=15 and a quiescent exterior.
// j=p-2k is the preceding explicit row and k the following one.
// A list at a relative offset i contains candidate values of y[i].
// Calls may include an untried row. A zero count is useful information.
template<class Table>
struct Weights {
  const Table& table;
  const Row* const t;
  const int p,k,d,j;
  const Rows before,after;
  std::vector<U> prior;
  Weights(const Table& rule,const Row* cut,int period,int speed,Rows preceding,Rows following)
      : table(rule),t(cut),p(period),k(speed),d(p-k),j(d-k),before(preceding),after(following) {
    require(k>0 && j>0 && j<k,"expected 2k < p < 3k");
    for(auto z:before)
      prior.push_back(table.inverse(t[d+j-2*p],t[d+j-p],z).count());
  }
  Mass operator()(Row x) const {
    Mass w;
    w.inverse=table.inverse(t[d-2*p],t[d-p],x).count();
    for(auto y:after) w.outgoing+=table.inverse(t[-p],x,y).count();
    // Each generated m uses at least one value z from the preceding
    // list. Count both z and the distinct bottom inputs for this m.
    table.materialize(t[-2*k],before,t[d-2*p],t[d-p],x,[&](Row m) {
      ++w.distinct;
      for(U h=0;h<before.size();++h) {
        Word count=table.inverse(t[-2*k],before[h],m).count();
        w.incoming+=count;
        w.weighted+=count*prior[h];
      }
    });
    return w;
  }
};
} // namespace repr
