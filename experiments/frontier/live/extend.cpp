// Independent finite extension test for even-20 B36/S245, 3c/8.
// The physical test uses just the 16 rows before a cut. No solver
// headers, projection, probe budget, loop test or state merging.
// --compare additionally tests membership in saved ranges.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {
using Row = std::uint16_t;
constexpr int width = 10, count = 1 << width, horizon = 57;
int population[count][width+1];

int bit(int r, int x) {
  // Reflect x = -1 onto x = 0. The right exterior is always empty.
  return (r >> std::max(0, x)) & 1;
}

// For a fixed top and middle row, group ALL bottom rows by the image
// of the middle. Include column 10 to reject births outside the strip.
struct Inverse {
  Row head[count], next[count];
  Inverse(int a, int b) {
    std::fill_n(head, count, count);
    unsigned mask[width+1];
    for(int x = 0; x <= width; ++x) {
      const int center = bit(b, x);
      const int above = population[a][x] + population[b][x] - center;
      const unsigned rule = center ? (1<<2 | 1<<4 | 1<<5) : (1<<3 | 1<<6);
      mask[x] = rule >> above;
    }
    for(int c = count-1; c >= 0; --c) {
      unsigned image = 0;
      for(int x = 0; x <= width; ++x)
        image |= ((mask[x] >> population[c][x]) & 1U) << x;
      if(image < count) {
        next[c] = head[image];
        head[image] = c;
      }
    }
  }
};

// For a common history, look for a physical extension covered by some
// but not all of its saved states. Each state supplies five lists and
// a possibly empty inclusive lexical lower bound. Distinct bounds can
// have different lengths. With no states, test all physical extensions.
struct Difference {
  struct Cursor { unsigned owners, tied; };
  unsigned all = 0, permits[5][count]{};
  int length[7]{};
  Row bound[7][horizon+1]{};

  Cursor read(int n) {
    auto value = [](int limit) {
      unsigned x;
      if(!(std::cin >> x) || x > unsigned(limit)) throw std::runtime_error("invalid state");
      return x;
    };
    const auto size = value(7);
    all = (1U << size)-1;
    unsigned tied = 0;
    for(unsigned i = 0; i < size; ++i) {
      length[i] = value(n);
      if(length[i]) tied |= 1U << i;
      for(int j = 0; j < length[i]; ++j) bound[i][j] = value(count-1);
      for(auto& list : permits)
        for(unsigned j = value(count); j; --j) list[value(count-1)] |= 1U << i;
    }
    return {all, tied};
  }

  bool advance(Cursor& c, int offset, Row v) const {
    if(offset < 5) c.owners &= permits[offset][v];
    c.tied &= c.owners;
    for(auto left = c.tied; left; left &= left-1) {
      const int i = std::countr_zero(left);
      const auto lower = bound[i][offset];
      if(v < lower) c.owners &= ~(1U << i);
      if(v != lower || offset+1 == length[i]) c.tied &= ~(1U << i);
    }
    // A failed range cannot return. A range that already accepts
    // and has no remaining tests cannot reject a longer extension.
    return c.owners && (c.owners != all || c.tied || offset < 4);
  }
};

struct Test {
  std::vector<std::unique_ptr<Inverse>> cache{count*count};
  std::vector<int> allocated;
  std::array<Row, 16+horizon+1> path;
  std::uint64_t visits = 0;

  const Inverse& lookup(int a, int b) {
    auto& entry = cache[a*count+b];
    if(!entry) {
      entry = std::make_unique<Inverse>(a, b);
      allocated.push_back(a*count+b);
    }
    return *entry;
  }

  // All indices are relative to the first missing row. At each j we
  // require F(y[j-16], y[j-8], y[j]) = y[j-5]. At the end of a finite
  // test, never demand any equation outside its requested horizon.
  bool extend(Row* y, int left, const Difference* diff = nullptr, Difference::Cursor owners = {}) {
    if(left == 0) return !diff || owners.owners != diff->all;
    ++visits;
    const auto& direct = lookup(y[-16], y[-8]);
    for(Row v = direct.head[y[-5]]; v < count; v = direct.next[v]) {
      auto child = owners;
      if(diff && !diff->advance(child, int(y-path.data())-16, v)) continue;
      // For j=5 there must be a bottom row mapping to v.
      if(left > 5 && lookup(y[-11], y[-3]).head[v] == count) continue;
      if(left > 8) {
        // For j=3 and j=8 the same row w must serve as bottom and image.
        const auto& third = lookup(y[-13], y[-5]);
        const auto& eighth = lookup(y[-8], v);
        Row w = third.head[y[-2]];
        while(w < count && eighth.head[w] == count) w = third.next[w];
        if(w == count) continue;
      }
      *y = v;
      if(extend(y+1, left-1, diff, child)) return true;
    }
    return false;
  }

  void check() {
    std::array<Row, horizon> witness{};
    int lo = 0, hi = horizon+1;
    std::uint64_t refutation = 0;
    while(hi-lo > 1) {
      const int n = (lo+hi)/2;
      visits = 0;
      if(extend(path.data()+16, n)) {
        lo = n;
        std::copy_n(path.begin()+16, n, witness.begin());
      } else {
        hi = n;
        refutation = visits;
      }
    }
    std::cout << lo << ' ' << refutation;
    for(int i = 0; i < lo; ++i) std::cout << ' ' << witness[i];
    std::cout << '\n';
    for(int key : allocated) cache[key].reset();
    allocated.clear();
  }

  void compare(int n) {
    Difference diff;
    auto owners = diff.read(n);
    visits = 0;
    const bool found = extend(path.data()+16, n, diff.all ? &diff : nullptr, owners);
    std::cout << visits << ' ' << found;
    if(found)
      for(int i = 0; i < n; ++i) std::cout << ' ' << path[16+i];
    std::cout << '\n';
  }
};
} // namespace

int main(int argc, char** argv) {
  const bool compare = argc == 2 && std::string_view(argv[1]) == "--compare";
  if(argc > 1 && !compare) return 1;
  std::ios::sync_with_stdio(false);
  std::cin.tie(nullptr);
  for(int r = 0; r < count; ++r)
    for(int x = 0; x <= width; ++x)
      population[r][x] = bit(r, x-1) + bit(r, x) + bit(r, x+1);
  Test test;
  while(std::cin >> std::ws && !std::cin.eof()) {
    int length = 0;
    if(compare && (!(std::cin >> length) || length < 5 || length > horizon+1)) return 1;
    for(int i = 0; i < 16; ++i)
      if(!(std::cin >> test.path[i]) || test.path[i] >= count) return 1;
    if(compare) test.compare(length);
    else test.check();
  }
}
