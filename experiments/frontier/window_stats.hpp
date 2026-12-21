#pragma once

// Instrumented build only. Analyze one saved breadth-first queue at a
// time, keeping intermediate work and completed outputs at separate depths.
#include "rlife/row_cycle.hpp"

#include <cstring>
#include <iostream>
#include <map>

namespace rlife::llsss::rows {

template <class Row> class WindowStats {
  using Window = std::array<Row, 2 * Order::max_period>;
  // Last slot is scratch for the local right-hand rank at one separator.
  using Columns = std::array<unsigned, 21>;
  std::vector<Window> rows_;
  const int height_, bits_;
  std::size_t depth_ = 0;

  void separators(std::vector<Columns>& data, int x, std::size_t total) const {
    auto key = [&](const Columns& c) { return (Word{c[x]} << height_) | c[x+1]; };
    std::sort(data.begin(), data.end(), [&](const auto& a, const auto& b) { return key(a) < key(b); });
    Word groups = 0, left = 0, right = 0, product = 0, exact = 0, entries = 0;
    for(auto a = data.begin(); a != data.end();) {
      auto b = a+1;
      while(b != data.end() && key(*a) == key(*b))
        ++b;
      ++groups;
      const auto size = static_cast<Word>(b-a);
      if(size == 1) {
        ++left;
        ++right;
        ++product;
        ++exact;
        ++entries;
        a = b;
        continue;
      }
      // A byte ordering is sufficient for assigning consecutive ranks.
      // All comparisons cover the actual bits, including at period 9.
      auto by_right = [&](const Columns& u, const Columns& v) {
        return std::memcmp(&u[x+2], &v[x+2], (bits_-x-2)*sizeof(unsigned)) < 0;
      };
      std::sort(a, b, by_right);
      unsigned r = 0;
      for(auto i = a; i != b; ++i) {
        if(i == a || by_right(i[-1], *i))
          ++r;
        i->back() = r;
      }
      auto compare_left = [&](const Columns& u, const Columns& v) {
        return std::memcmp(u.data(), v.data(), x*sizeof(unsigned));
      };
      std::sort(a, b, [&](const auto& u, const auto& v) {
        const auto c = compare_left(u, v);
        return c ? c < 0 : u.back() < v.back();
      });
      // Group equal R lists exactly as in report.py. The cost of an
      // a-by-b rectangle is min(ab, a+b). Up to five pairs there can
      // be no saving. A single R at the separator also saves nothing.
      std::map<std::vector<unsigned>, Word> classes;
      Word l = 0;
      for(auto i = a; i != b;) {
        auto j = i+1;
        while(j != b && !compare_left(*i, *j))
          ++j;
        ++l;
        if(size >= 6 && r > 1 && j-i >= 2) {
          std::vector<unsigned> ids;
          ids.reserve(j-i);
          for(auto q = i; q != j; ++q)
            ids.push_back(q->back());
          ++classes[std::move(ids)];
        } else {
          entries += j-i;
        }
        i = j;
      }
      for(const auto& [ids, count] : classes) {
        const Word n = ids.size();
        entries += std::min(count*n, count+n);
      }
      left += l;
      right += r;
      product += l*r;
      if(l*r == size)
        exact += size;
      a = b;
    }
    std::cout << "window," << depth_ << ',' << total << ',' << data.size() << ",separator," << x << ','
              << groups << ',' << left << ',' << right << ',' << product << ',' << exact << ',' << entries << '\n';
  }

public:
  WindowStats(int p, int bits) : height_(2*p), bits_(bits) {
    if(bits < 1 || bits > 20 || height_ > static_cast<int>(Window{}.size()))
      throw std::invalid_argument("unsupported window size");
  }

  void observe(const Row* path, std::size_t h) {
    if(depth_ != h) {
      report();
      depth_ = h;
    }
    auto& window = rows_.emplace_back();
    std::reverse_copy(path+h-height_, path+h, window.begin());
  }

  void report() {
    if(rows_.empty())
      return;
    const auto total = rows_.size();
    std::sort(rows_.begin(), rows_.end());
    rows_.erase(std::unique(rows_.begin(), rows_.end()), rows_.end());
    std::array<Word, 2 * Order::max_period> common{};
    for(auto i = rows_.begin()+1; i != rows_.end(); ++i)
      ++common[std::mismatch(i->begin(), i->end(), i[-1].begin()).first-i->begin()];
    Word distinct = 1;
    for(int j = 0; j < height_; ++j) {
      distinct += common[j];
      std::cout << "window," << depth_ << ',' << total << ',' << rows_.size() << ",rows," << j+1 << ','
                << distinct << ",,,,,\n";
    }
    if(bits_ >= 4) {
      std::vector<Columns> columns(rows_.size());
      for(std::size_t i = 0; i < rows_.size(); ++i)
        for(int j = 0; j < height_; ++j)
          for(auto m = rows_[i][j]; m; m &= m-1)
            columns[i][std::countr_zero(m)] |= 1U << j;
      for(int x = 1; x < bits_-2; ++x)
        separators(columns, x, total);
    }
    rows_.clear();
    std::cout.flush();
  }
};
} // namespace rlife::llsss::rows
