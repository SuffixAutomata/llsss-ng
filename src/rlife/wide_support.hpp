#pragma once

#include "row_cycle.hpp"

namespace rlife::llsss::rows {

// On a wide row the same link can account for millions of tests per
// child. Siblings shrink the source list in different ways. Retain the
// relation on the parent's list, with one bit per (source, target).
// Compute a word only when a query reaches it. A worker has one such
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
    if(work < 8192 || base.size() > max_list || ys.size() > max_list || pairs > max_pairs)
      return false;
    // Buffer addresses are recycled. Include the actual rows as well
    // as the fixed inputs and any forced blank ending in the key.
    if(link != link_ || base != source_ || ys != target_) {
      link_ = link;
      source_ = base;
      target_ = ys;
      visited_ = work;
      cells_.clear();
      return false;
    }
    const auto stride = (base.size()+63)/64;
    if(cells_.empty()) {
      // Require repeated queries worth at least one complete product.
      visited_ += work;
      if(visited_ < pairs)
        return false;
      cells_.resize(stride*ys.size());
      ready_.assign(ys.size(), 0);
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
    for(std::size_t j = 0; j < ys.size(); ++j) {
      auto* row = cells_.data() + stride*j;
      for(std::size_t w = 0; w < stride; ++w) {
        if(w == ready_[j]) {
          Word hits = 0;
          const auto last = std::min(base.size(), 64*(w+1));
          for(auto k = 64*w; k < last; ++k) {
            const bool ok = link.project ? table.through(link.mid, base[k], link.a, link.b, ys[j], link.end)
                                         : table.direct(link.mid, base[k], ys[j], link.end);
            hits |= Word{ok} << (k%64);
          }
          row[w] = hits;
          ++ready_[j];
        }
        if(row[w] & active[w]) {
          kept.push_back(ys[j]);
          break;
        }
      }
    }
    return true;
  }

private:
  Link link_{};
  List source_, target_;
  std::size_t visited_ = 0;
  std::vector<Word> cells_;
  std::vector<unsigned char> ready_;
};

} // namespace rlife::llsss::rows
