#pragma once

#include "row_cycle.hpp"

namespace rlife::llsss::rows {

// Exact relation for the next two periods given a specific rolling
// window and the domains at its cut. Write A, B for the known periods,
// X, U for the two unknown periods. The first p equations are
//
//    F(A_i, B_i, X_i) = B_{i+k}     i < p-k
//                     = X_{i+k-p}   otherwise.
//
// For i >= p-k retain X_i and use that second equation to eliminate
// X_j, j=i+k-p. Call its determined value the tag of X_i. The two
// remaining equations involving U_i or U_j are precisely
//
//    F(B_i, X_i, U_i) = U_j,    F(B_j, X_j, U_j) = X_{j+k}.
//
// This is one 'through' transfer. For k <= i < p-k, U_i occurs only
// in F(B_i, X_i, U_i) = X_{i+k}, a 'direct' transfer. All these sets
// of quantified variables are disjoint because 2k < p. The retained
// X values form one cycle of p-k layers, with no approximate joins.
//
// Each closed path fixes a distinct X, however many U's support it.
// A large domain abandons this representation before enumerating
// anything. The caller then branches on single rows as usual.
template <class Row> class BandCycleFor {
public:
  enum class Step { Continue, Skip, Stop };

private:
  using Bits = std::uint32_t;
  static constexpr unsigned capacity = 32;
  struct Vertex {
    Row x, tag;
    Bits edges, returns;
  };
  struct Layer {
    int offset;
    unsigned count;
    Vertex rows[capacity];
  };
  Layer layers_[Order::max_period];
  int n_, wrap_, seed_;
  Bits starts_;

  const Layer& layer(int j) const { return layers_[(seed_ + j) % n_]; }

  template <class Filter, class Visit>
  bool visit(int j, Bits choices, Bits seed, Row* x, Filter& filter, Visit& emit) const {
    const auto& current = layer(j);
    for(; choices; choices &= choices-1) {
      const auto pick = Bits{1} << std::countr_zero(choices);
      const auto& v = current.rows[std::countr_zero(choices)];
      const auto first = j ? seed : pick;
      if(!(v.returns & first))
        continue;
      x[current.offset] = v.x;
      if(current.offset >= wrap_)
        x[current.offset-wrap_] = v.tag;
      // Once the destination is chosen, the preceding edge supplies
      // a complete U domain. All suffixes here share that calculation.
      if(j) {
        const auto step = filter(layer(j-1).offset % wrap_, j == 1);
        if(step == Step::Stop)
          return true;
        if(step == Step::Skip)
          continue;
      }
      if(j+1 == n_) {
        const auto last = current.offset % wrap_;
        const auto step = filter(last, false);
        if(step == Step::Stop || (step == Step::Continue && emit(last)))
          return true;
      } else if(visit(j+1, v.edges, first, x, filter, emit)) {
        return true;
      }
    }
    return false;
  }

public:
  template <class Table, class Lists>
  bool build(const Table& table, const Row* t, const Lists& lists, int root, int p, int k) {
    auto domain = [&](int i) -> const auto& { return *lists[(root+i) % p]; };
    starts_ = 0;
    seed_ = 0;
    n_ = wrap_ = p-k;
    for(int i = 0; i < n_; ++i)
      if(domain(i).size() > capacity)
        return false;

    // Walk the original phase cycle. Each wrap absorbs the next
    // phase. Materialize a wrapped row only from the domain of its
    // known predecessor and the possible values of its tag.
    int i = k;
    for(int a = 0; a < n_; ++a) {
      auto& dst = layers_[a];
      dst.offset = i;
      dst.count = 0;
      if(i < wrap_) {
        for(auto v : domain(i))
          dst.rows[dst.count++] = {v, 0, 0, 0};
        i += k;
      } else {
        for(auto z : domain(i-wrap_)) {
          table.materialize(t[i-k-p], domain(i-k), t[i-2*p], t[i-p], z, [&](Row v) {
            if(dst.count < capacity)
              dst.rows[dst.count] = {v, z, 0, 0};
            ++dst.count;
          });
          if(dst.count > capacity)
            return false;
        }
        i += 2*k-p;
      }
      if(!dst.count)
        return true;
      if(dst.count < layers_[seed_].count)
        seed_ = a;
    }

    // Carry the reachable starting values backwards as bits. An
    // ordinary arc-consistency pass could leave a nonclosing path.
    for(int a = n_-1; a >= 0; --a) {
      auto& from = layers_[(seed_+a)%n_];
      const auto& to = layer(a+1);
      Bits reached = 0;
      const int r = from.offset;
      for(unsigned j = 0; j < from.count; ++j) {
        auto& v = from.rows[j];
        for(unsigned b = 0; b < to.count; ++b) {
          const auto& dest = to.rows[b];
          const auto bit = Bits{1} << b;
          const auto endings = a+1 == n_ ? bit : dest.returns;
          if(!endings)
            continue;
          const bool ok = r < wrap_ ? table.direct(t[r-p], v.x, dest.x)
            : table.through(t[r-p], v.x, t[r-wrap_-p], v.tag, dest.x);
          if(ok) {
            v.edges |= bit;
            v.returns |= endings;
          }
        }
        reached |= v.returns;
        if(!a)
          starts_ |= v.returns & (Bits{1} << j);
      }
      if(!reached)
        break;
    }
    return true;
  }

  bool empty() const { return !starts_; }

  template <class Filter, class Visit>
  bool each(Row* x, Filter filter, Visit emit) const {
    return visit(0, starts_, 0, x, filter, emit);
  }

  // Returning true from the callback stops enumeration immediately.
  template <class Visit>
  bool each(Row* x, Visit emit) const {
    return each(x, [](int, bool) { return Step::Continue; }, [&](int) { return emit(); });
  }
};

using BandCycle = BandCycleFor<Row>;
} // namespace rlife::llsss::rows
