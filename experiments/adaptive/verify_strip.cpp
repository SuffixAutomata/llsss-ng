// Standalone finite refutation of a Life, HighLife or B36/S245 ship.
// Use -DHIGHLIFE or -DB36S245 to select the other rules.
// No solver headers or precomputed solver tables. Compile with, e.g.
// g++ -O3 -std=c++20 -march=native -fopenmp -DWIDTH=12 verify_strip.cpp
// ./a.out bg 16 512
//
// u = p*y + k*t. If a ship exists, translate its first active row to
// u=2p. Then it has a nonzero first choice, and its blank continuation
// gives a feasible prefix at EVERY height. We try to rule out even a
// prefix long enough to reach the specified cut, allowing blank padding.
// A surviving branch at that cut is inconclusive.
// With --window, start at a supplied 2p-row suffix of an active
// history. Allow a blank first choice and check continuations only.
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <charconv>
#include <cstdlib>
#include <cstdint>
#include <iostream>
#include <iterator>
#include <memory>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>

namespace {
using Word = std::uint64_t;
#ifndef WIDTH
#define WIDTH 12
#endif
#ifndef PERIOD
#define PERIOD 8
#endif
#ifndef JUMP
#define JUMP 3
#endif
constexpr int width = WIDTH, period = PERIOD, jump = JUMP;
constexpr int start = 2 * period, known = period - jump;
static_assert(width >= 6 && width <= 12);
static_assert(period == 7 || period == 8 || period == 9);
static_assert(jump >= 1 && 2 * jump < period && std::gcd(jump, period) == 1);
#ifdef HIGHLIFE
constexpr bool highlife = true;
#else
constexpr bool highlife = false;
#endif
#ifdef B36S245
constexpr bool b36s245 = true;
#else
constexpr bool b36s245 = false;
#endif
static_assert(!highlife || !b36s245, "select one rule");
constexpr int n = 1 << width;
enum Edge { background, odd, even };

struct Set {
  std::array<Word, n / 64> bits;
  bool any() const {
    Word x = 0;
    for(auto v : bits)
      x |= v;
    return x;
  }
  bool has(int row) const { return bits[row / 64] & (Word{1} << (row % 64)); }
  void put(int row) { bits[row / 64] |= Word{1} << (row % 64); }
  template <class F> void each(F f) const {
    for(int i = 0; i < n / 64; ++i)
      for(auto x = bits[i]; x; x &= x - 1)
        f(64 * i + std::countr_zero(x));
  }
  int size() const {
    int total = 0;
    for(auto x : bits)
      total += std::popcount(x);
    return total;
  }
  void include(const Set& other) {
    for(int i = 0; i < n / 64; ++i)
      bits[i] |= other.bits[i];
  }
  void restrict_to(const Set& other) {
    for(int i = 0; i < n / 64; ++i)
      bits[i] &= other.bits[i];
  }
  bool intersects(const Set& other) const {
    Word keep = 0;
    for(int i = 0; i < n / 64; ++i)
      keep |= bits[i] & other.bits[i];
    return keep;
  }
  bool operator==(const Set&) const = default;
};

// Each bit position counts the eight neighbors of one cell. The
// upper and lower rows give three inputs each. The row in the middle
// gives just its two neighbors. Avoid indexing any CA rule table.
struct Life {
  const Edge edge;

  unsigned padded(unsigned x) const {
    const unsigned neighbor = edge == odd ? (x >> 1) & 1U : edge == even ? x & 1U : 0;
    return (x << 1) | neighbor;
  }
  static unsigned majority(unsigned a, unsigned b, unsigned c) {
    return (a & b) | ((a ^ b) & c);
  }
  // raw includes both exterior cells. On a reflection axis the left
  // exterior bit is untested, so clear it before comparing results.
  unsigned raw(int a, int b, int c) const {
    const auto x = padded(a), y = padded(b), z = padded(c);
    const auto ax = (x << 1) ^ x ^ (x >> 1);
    const auto by = (y << 1) ^ (y >> 1);
    const auto cz = (z << 1) ^ z ^ (z >> 1);
    const auto low = ax ^ by ^ cz;
    // The count is 2 or 3 precisely when one of these four carries
    // occurs. Two or more carries mean at least four neighbors.
    const auto u = majority(x << 1, x, x >> 1);
    const auto v = (y << 1) & (y >> 1);
    const auto w = majority(z << 1, z, z >> 1);
    const auto r = majority(ax, by, cz);
    const auto one = ((u ^ v) & ~(w | r)) | ((w ^ r) & ~(u | v));
    const auto valid = (4U * n - 1) ^ (edge != background);
    unsigned result = one & (low | y);
    if constexpr(b36s245) {
      // Two carries mean four or five neighbors. With one carry
      // the result is live for birth at three or survival at two.
      const auto two = ((u ^ v) & (w ^ r)) | (u & v & ~(w | r)) | (w & r & ~(u | v));
      result = (one & (low ^ y)) | (two & y);
    }
    // Birth with six neighbors requires exactly three carries.
    if constexpr(highlife || b36s245) {
      const auto three = ((u ^ v) & w & r) | ((w ^ r) & u & v);
      result |= three & ~(low | y);
    }
    return result & valid;
  }
  int next(int a, int b, int c) const {
    const unsigned out = raw(a, b, c);
    return out & (2 * n + 1) ? -1 : int(out >> 1);
  }

  unsigned scalar(int a, int b, int c) const {
    auto cell = [&](int row, int x) -> int {
      if(x < 0 && edge != background)
        x = edge == odd ? -x : -x - 1;
      return x >= 0 && x < width && ((row >> x) & 1);
    };
    unsigned result = 0;
    for(int i = edge == background ? -1 : 0; i <= width; ++i) {
      int neighbors = 0;
      for(int j = i - 1; j <= i + 1; ++j)
        neighbors += cell(a, j) + cell(c, j) + (i == j ? 0 : cell(b, j));
      const bool alive = cell(b, i);
      const bool birth = neighbors == 3 || ((highlife || b36s245) && neighbors == 6);
      const bool survival = neighbors == 2 || (b36s245 ? neighbors == 4 || neighbors == 5 : neighbors == 3);
      if(alive ? survival : birth)
        result |= 1U << (i + 1);
    }
    return result;
  }
};

// A preimage has to satisfy the literal output in three disjoint
// bands. For each band only the nearby bits of a, b can matter. Each
// mask names entire c rows, so intersection enforces joint agreement.
template <int start, int stop> class Band {
  static constexpr int low = std::max(start - 1, 0);
  static constexpr int m = 1 << (std::min(width, stop + 1) - low);
  static constexpr int t = 1 << (stop - start);
  std::vector<Set> data;
  static int extract(int x) { return (x >> low) & (m - 1); }
public:
  explicit Band(const Life& life) : data(m * m * t) {
    const unsigned exterior = (start == 0 ? 1 : 0) | (stop == width ? 2 * n : 0);
    for(int a = 0; a < m; ++a) {
      for(int b = 0; b < m; ++b) {
        auto* masks = data.data() + (m * a + b) * t;
        for(int c = 0; c < n; ++c) {
          const auto y = life.raw(a << low, b << low, c);
          if(!(y & exterior))
            masks[(y >> (start + 1)) & (t - 1)].put(c);
        }
      }
    }
  }
  const Set& get(int a, int b, int y) const {
    return data[(m * extract(a) + extract(b)) * t + ((y >> start) & (t - 1))];
  }
};

struct Tables {
  const Life life;
  static constexpr int lo = (width + 2) / 3, hi = width - lo;
  const Band<0, lo> left;
  const Band<lo, hi> middle;
  const Band<hi, width> right;
  std::unique_ptr<Set[]> out;
  explicit Tables(Edge e) : life{e}, left(life), middle(life), right(life), out(new Set[n * n]) {
#pragma omp parallel for schedule(static)
    for(int a = 0; a < n; ++a) {
      for(int b = 0; b < n; ++b) {
        Set values{};
        for(int c = 0; c < n; ++c) {
          int y = life.next(a, b, c);
          if(y >= 0)
            values.put(y);
        }
        out[a * n + b] = values;
      }
    }
  }
  const Set& image(int a, int b) const { return out[n * a + b]; }
  Set preimage(int a, int b, int y) const {
    auto values = left.get(a, b, y);
    values.restrict_to(middle.get(a, b, y));
    values.restrict_to(right.get(a, b, y));
    return values;
  }

  void verify() const {
    // Match the bit planes against literal 3-by-3 neighbor counts.
    // For each sampled upper pair also check one complete inverse,
    // including every lower row producing the selected result.
    std::mt19937 rng(937142);
    auto row = [&]() { return int(rng() % n); };
    for(int i = 0; i < 1024; ++i) {
      const int a = row(), b = row();
      int y = life.next(a, b, row());
      if(y < 0 || i % 2 == 0)
        y = row();
      const auto inverse = preimage(a, b, y);
      for(int c = 0; c < n; ++c) {
        const auto out_row = life.scalar(a, b, c);
        const int value = (out_row & (2 * n + 1)) ? -1 : int(out_row >> 1);
        if(out_row != life.raw(a, b, c) || (value == y) != inverse.has(c) ||
           (value >= 0 && !image(a, b).has(value)))
          throw std::logic_error("physical row mismatch");
      }
    }
  }
};

// Row i obeys F(row[i-2p],row[i-p],row[i]) = row[i-p+k]. At an
// unrolled cut h the first p-k rows have known targets. Keep a set
// for each of the next p rows and remove unsupported values.
using Ring = std::array<const Set*, period>;
struct Layer {
  std::array<Set, period> masks;
};

// Split after three choices into disjoint parallel jobs. Store literal
// rows and the first untried value of the next row. Rebuild all sets
// independently when starting a job.
constexpr int split_at = start + 3;
struct Prefix {
  std::vector<std::uint16_t> rows;
  int first;
};
struct Level {
  Word choices = 0, kept = 0;
};
struct Check {
  const Tables& tb;
  int limit;
  std::atomic<bool>& survivor;
  std::vector<Layer> stack;
  std::vector<int> path;
  std::vector<Level> profile;
  std::vector<Prefix> pending;
  int remaining = 0;
  const bool require_first;
  Check(const Tables& rules, int stop, std::atomic<bool>& flag, const std::array<int, start>& rows, bool window)
    : tb(rules), limit(stop), survivor(flag), stack(stop + 1), path(stop + 1), profile(stop + 1),
      require_first(!window) {
    std::copy(rows.begin(), rows.end(), path.begin());
  }

  bool extend(int h, const Ring& state, Ring& child, int x) {
    // The chosen x must evolve to one of the rows k places
    // ahead. The row p-k places ahead must be able to generate x.
    if(!tb.image(path[h - period], x).intersects(*state[jump]))
      return false;
    path[h] = x;
    auto& scratch = stack[h].masks;
    for(int j = 0; j < period - 1; ++j)
      child[j] = state[j + 1];
    auto& incoming = scratch[known - 1];
    incoming = tb.preimage(path[h - period - jump], path[h - jump], x);
    incoming.restrict_to(*state[known]);
    if(!incoming.any())
      return false;
    child[known - 1] = &incoming;

    const int t = h + 1;
    int j = known - 1;
    for(int step = 0;; ++step) {
      const int k = (j + jump) % period;
      const Set& input = *child[j];
      const auto b = path[t + j - period];
      const Set* old = step == 0 ? nullptr : child[k];
      Set y{};
      if(j < known) {
        // Lower-neighbor row unknown, allow any choice independently.
        input.each([&](int r) { y.include(tb.image(b, r)); });
        if(old)
          y.restrict_to(*old);
      } else {
        // The two upper rows are assigned. Either directly evolve
        // each remaining input, or test each candidate output.
        const auto a = path[t + j - 2 * period];
        if(input.size() <= 3 * old->size()) {
          input.each([&](int r) {
            const auto v = tb.life.next(a, b, r);
            if(v >= 0 && old->has(v))
              y.put(v);
          });
        } else {
          old->each([&](int v) {
            if(tb.preimage(a, b, v).intersects(input))
              y.put(v);
          });
        }
      }
      if(!y.any())
        return false;
      // Once the updated links have passed the new information to
      // an unchanged set, further removals are optional.
      if(old && *old == y && (h > start || step >= period - 1))
        return true;
      scratch[k] = y;
      child[k] = &scratch[k];
      j = k;
    }
  }

  template <bool split>
  void run(int h, const Ring& ring, int first = 0) {
    if constexpr(split) {
      if(h == split_at) {
        pending.push_back({{path.begin() + start, path.begin() + h}, 0});
        return;
      }
    }
    if(h == limit) {
      survivor = true;
      return;
    }
    bool saved = false;
    ring[0]->each([&](int x) {
      if(x < first || (!x && h == start && require_first) || survivor.load(std::memory_order_relaxed))
        return;
      if constexpr(!split) {
        // A handful of top-level prefixes can dominate the entire
        // search. On reaching the budget, save one disjoint remainder
        // per level as we unwind. Values are visited in ascending order.
        if(!remaining) {
          if(!saved)
            pending.push_back({{path.begin() + start, path.begin() + h}, x});
          saved = true;
          return;
        }
        --remaining;
      }
      ++profile[h + 1].choices;
      Ring child;
      if(extend(h, ring, child, x)) {
        ++profile[h + 1].kept;
        run<split>(h + 1, child);
      }
    });
  }
  void resume(Ring ring, const Prefix& seed) {
    int h = start;
    for(int x : seed.rows) {
      Ring child;
      if(!ring[0]->has(x) || !extend(h, ring, child, x))
        std::abort();
      ++h;
      ring = child;
    }
    if(!ring[0]->has(seed.first) && seed.first)
      std::abort();
    remaining = 1 << 20;
    run<false>(h, ring, seed.first);
  }
};
} // namespace

int main(int argc, char** argv) {
  const bool window = argc == 5 + start && std::string(argv[4]) == "--window";
  if(argc != 4 && !window) {
    std::cerr << "usage: verify_strip bg|odd|even THREADS CUTOFF [--window " << start << " decimal rows]\n";
    return 2;
  }
  const std::string edge = argv[1];
  const int threads = std::stoi(argv[2]), limit = std::stoi(argv[3]);
  if((edge != "odd" && edge != "even" && edge != "bg") || threads < 1 || limit <= split_at || limit > 2048)
    return 2;
  std::array<int, start> rows{};
  if(window) {
    for(int i = 0; i < start; ++i) {
      const std::string token(argv[5+i]);
      const auto end = token.data()+token.size();
      const auto parsed = std::from_chars(token.data(), end, rows[i]);
      if(parsed.ec != std::errc{} || parsed.ptr != end || rows[i] < 0 || rows[i] >= n)
        return 2;
    }
  }
  omp_set_num_threads(threads);
  const auto begin = omp_get_wtime();
  const Tables tb(edge == "odd" ? odd : edge == "even" ? even : background);
  tb.verify();
  // Reconstruct from the physical rows alone. The first p-k
  // unknowns each have an output inside the supplied window.
  std::array<Set, known> allowed;
  for(int i = 0; i < known; ++i)
    allowed[i] = tb.preimage(rows[i], rows[i+period], rows[i+period+jump]);
  const int first_rows = allowed[0].size() - int(!window);
  Set all{};
  all.bits.fill(~Word{0});
  Ring ring;
  for(int i = 0; i < period; ++i)
    ring[i] = i < known ? &allowed[i] : &all;
  std::atomic<bool> survivor{false};
  std::cout << "width " << width << " edge " << edge << " cutoff " << limit << " threads " << threads
            << " rule " << (b36s245 ? "B36/S245" : highlife ? "B36/S23" : "B3/S23")
            << " speed " << jump << "c/" << period << '\n';
  std::cout << "table time " << omp_get_wtime() - begin << " s, first rows " << first_rows << '\n' << std::flush;
  Check front(tb, limit, survivor, rows, window);
  front.run<true>(start, ring);
  auto& seeds = front.pending;
  std::vector<Prefix> next;
  const auto initial = seeds.size();
  Word done = 0, total = 0;
  auto& profile = front.profile;
  std::cout << "split into " << seeds.size() << " prefixes in " << omp_get_wtime() - begin << " s\n" << std::flush;
#pragma omp parallel
  {
    Check check(tb, limit, survivor, rows, window);
    while(!seeds.empty()) {
      Word local = 0;
#pragma omp for schedule(dynamic, 1)
      for(std::size_t i = 0; i < seeds.size(); ++i) {
        check.resume(ring, seeds[i]);
        ++local;
      }
#pragma omp critical
      {
        done += local;
        next.insert(next.end(), std::make_move_iterator(check.pending.begin()),
                    std::make_move_iterator(check.pending.end()));
        check.pending.clear();
      }
#pragma omp barrier
#pragma omp single
      {
        if(done != seeds.size())
          std::abort();
        total += done;
        done = 0;
        std::cout << "checked " << total << " prefixes " << omp_get_wtime() - begin << " s\n" << std::flush;
        seeds.swap(next);
        next.clear();
      }
    }
#pragma omp critical
    {
      for(int h = split_at + 1; h <= limit; ++h) {
        profile[h].choices += check.profile[h].choices;
        profile[h].kept += check.profile[h].kept;
      }
    }
  }
  Word choices = 0, kept = 0;
  int deepest = start;
  for(int h = start + 1; h <= limit; ++h) {
    if(profile[h].choices) {
      std::cout << "depth " << h << " choices " << profile[h].choices << " kept " << profile[h].kept << '\n';
      choices += profile[h].choices;
      kept += profile[h].kept;
    }
    if(profile[h].kept)
      deepest = h;
  }
  if(!survivor && (profile[start + 1].choices != Word(first_rows) || profile[split_at].kept != initial))
    throw std::logic_error("incomplete top levels");
  if(window)
    std::cout << "window ";
  std::cout << (survivor ? "inconclusive" : "empty") << " " << edge << " " << width << " choices " << choices
            << " kept " << kept << " deepest " << deepest << " wall " << omp_get_wtime() - begin << " s\n";
  return survivor ? 1 : 0;
}
