#pragma once

#include "row_cycle.hpp"

namespace rlife::llsss::rows {

// A complete table for one local join at cut h. The keys are
// Z[h+p-2k], M[h+p-k] and U[h+p]. Each value is a possible N[h+2p-k].
// At h+k the first key is known (p < 3k), and the other three rows
// become Z, M and Q, in that order.
// Restrictions imposed during those k choices can shrink the exact
// answer. Reusing the older superset is safe for a necessary test.
template <class Row> struct LowerRowsFor {
  struct Entry { Row z, m, u, n; };
  std::vector<Entry> entries;
  bool complete = false;
};

template <class Row> struct PairTransferFor {
  const LowerRowsFor<Row>* prior;
  LowerRowsFor<Row>& next;
  const unsigned limit;
  std::uint64_t& reused;

  void begin(std::size_t product) {
    next.entries.clear();
    next.complete = product <= limit;
  }

  bool collecting() const { return next.complete; }

  bool lookup(Row prior_z, Row z, Row m, std::vector<Row>& qs) const {
    if(!prior || !prior->complete)
      return false;
    ++reused;
    for(auto e : prior->entries)
      if(e.z == prior_z && e.m == z && e.u == m)
        qs.push_back(e.n);
    return true;
  }

  template <class Table>
  bool collect(const Table& table, Row z, Row m, Row top_m, Row top_x, Row x,
               const std::vector<Row>& qs, const std::vector<Row>& ys) {
    bool hit = false;
    for(auto y : ys) {
      // Enumerate U that can produce Y and come from M. Require the
      // same N that gives this U to be possible below some Q.
      table.materialize(top_m, {&m, 1}, top_x, x, y, [&](Row u) {
        if(!next.complete && hit)
          return;
        table.materialize(z, qs, top_m, m, u, [&](Row n) {
          hit = true;
          if(next.entries.size() < 64)
            next.entries.push_back({z, m, u, n});
          else
            next.complete = false;
        });
      });
      // An oversized table is never used for rejection. For the rest
      // of this join an existential witness suffices as usual.
      if(!next.complete && hit)
        break;
    }
    return hit;
  }
};

using LowerRows = LowerRowsFor<Row>;
using PairTransfer = PairTransferFor<Row>;
} // namespace rlife::llsss::rows
