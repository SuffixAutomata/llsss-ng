#pragma once

#include "row_cycle.hpp"

namespace rlife::llsss::rows {

// On a wide row the same link can account for millions of tests per
// child. Siblings shrink the source list in different ways. Retain the
// relation on the parent's list, with one bit per (source, target).
// Each pair is tested once, when a query needs it. A worker has one such
// cache per phase, shared across its stack and local to a single rule.
class WideSupport {
  using List = std::vector<WideRow>;
  static constexpr std::size_t max_list = 8192, max_pairs = 12U << 20;

public:
  struct Link {
    WideRow mid, a, b;
    unsigned end;
    bool project;
    bool operator==(const Link&) const = default;
  };

  // Return false without writing output if ordinary propagation is
  // preferable. The caller still has to check the link in that case.
  template <class Table>
  bool filter(const Table& table, Link link, const List& base, const List& xs, const List& ys, List& kept) {
    const auto work = xs.size() * ys.size();
    const auto pairs = base.size() * ys.size();
    if(work < 512 || base.size() > max_list || ys.size() > max_list || pairs > max_pairs)
      return false;
    // Buffer addresses are recycled. Include the actual rows as well
    // as the fixed inputs and any forced blank ending in the key.
    if(link != link_ || base != source_ || ys != target_) {
      link_ = link;
      source_ = base;
      target_ = ys;
      visited_ = 0;
      cells_.clear();
    }
    const auto stride = (base.size()+63)/64;
    if(cells_.empty()) {
      // A single sweep is cheaper than many pairs. Require repeated
      // queries worth at least one complete product.
      if(pairs > 8192) {
        visited_ += work;
        if(visited_ < pairs || visited_ == work)
          return false;
      }
      cells_.assign(2*stride*ys.size(), 0);
    }

    // Translate the current sorted subset into parent indices.
    std::array<Word, max_list/64> active;
    std::fill_n(active.begin(), stride, Word{0});
    std::size_t i = 0;
    for(auto x : xs) {
      while(i < base.size() && base[i] < x)
        ++i;
      if(i == base.size() || base[i] != x)
        return false;
      active[i/64] |= Word{1} << (i%64);
      ++i;
    }
    const auto reached = [&](std::size_t j) {
      // For each word of sources, those known to pass, then those tested.
      auto* row = cells_.data() + 2*stride*j;
      for(std::size_t w = 0; w < stride; ++w)
        if(row[2*w] & active[w])
          return true;
      for(std::size_t w = 0; w < stride; ++w)
        for(auto rest = active[w] & ~row[2*w+1]; rest; rest &= rest-1) {
          const auto x = base[64*w + std::countr_zero(rest)];
          const auto bit = rest & -rest;
          row[2*w+1] |= bit;
          if(link.project ? table.through(link.mid, x, link.a, link.b, ys[j], link.end)
                          : table.direct(link.mid, x, ys[j], link.end)) {
            row[2*w] |= bit;
            return true;
          }
        }
      return false;
    };
    for(std::size_t j = 0; j < ys.size(); ++j)
      if(reached(j))
        kept.push_back(ys[j]);
    return true;
  }

private:
  Link link_{};
  List source_, target_;
  std::size_t visited_ = 0;
  std::vector<Word> cells_;
};

} // namespace rlife::llsss::rows
