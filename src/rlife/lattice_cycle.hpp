#pragma once

#include "diagonal_row.hpp"
#include "row_ending.hpp"

#include <type_traits>

namespace rlife::llsss::rows {

// One variable for the next unknown physical row in each time phase.
// A directed link X -> Y follows one time step. The link existentially
// quantifies any lower rows in X's phase needed to produce Y. Every
// completion supplies witnesses for all these independent projections.
template <unsigned Words, bool Diagonal> class LatticeCycle {
  using Set = Mask<Words>;
  using Ring = std::array<Set, LatticeOrder::max_period>;
  using Relation = std::conditional_t<Diagonal, DiagonalRow, Table<Words>>;
  static constexpr int span = Diagonal ? 2 : 1;
  // Up to 8 encoded bits the shared-lower-row test pays for itself.
  static constexpr unsigned joint_words = 4;

  const LatticeOrder& order_;
  const int p_;
  const unsigned ghost_;
  const Relation table_;
  std::array<Set, 2> full_;
  std::array<unsigned, 2> active_;
  std::array<std::array<Word, 256>, 2> companion_{};

  static Relation make_table(const LatticeOrder& order, const RuleTable& rule) {
    if constexpr(Diagonal)
      return DiagonalRow(order, rule);
    else
      return Table<Words>(rule, order.edge, order.bits);
  }

  unsigned side(int slot, int h, int j) const {
    if constexpr(!Diagonal)
      return 0;
    return order_.parity[slot] ^ static_cast<unsigned>(h + j >= p_ && h + j < 2 * p_);
  }

  // The ghost is not part of an evolution target. Both values remain
  // possible until matched to the neighbor supplied by the other phase.
  Set image(Row y) const {
    Set set{};
    if(y != invalid) {
      set.set(y);
      set.set(y | ghost_);
    }
    return set;
  }

  Set outputs(DiagonalRow::Function f, bool forced) const {
    if(f.base == invalid)
      return {};
    const unsigned change = forced ? 0 : f.change;
    return box<Words>(f.base & ~change, change | ghost_);
  }

  Set inverse(DiagonalRow::Function f, unsigned s, Row y) const {
    const auto ones = (y & ~ghost_) ^ f.base;
    if(ones & ~f.change)
      return {};
    return box<Words>(ones, active_[s] & ~f.change);
  }

  // If the target of this last-input equation is behind the cut, it
  // is a unary constraint. Otherwise it belongs to the outgoing link.
  Set initial(const Row* t, int s, int j, int jump, std::size_t free) const {
    const int target = j + jump - span * p_;
    auto values = full_[s];
    if(target < 0) {
      if constexpr(Diagonal) {
        values = inverse(table_(s, t[j - 4 * p_], t[j - 3 * p_], t[j - 2 * p_], t[j - p_]), s, t[target]);
      } else {
        values = table_.inverse(t[j - 2 * p_], t[j - p_], t[target] & ~ghost_);
      }
    }
    if(static_cast<unsigned>(j) >= free)
      values &= Set{{1}};
    return values;
  }

  // If Y is generated from the unknown row U below X, the same U
  // contributes to Z directly below Y. A known output in the following
  // generation restricts Z by inverse lookup. Require a common U
  // witnessing both Y and some such Z. V below U is still existential.
  Set joint_outputs(const Row* t, int s, int j, int y, int target, std::size_t free, Row x,
                    DiagonalRow::Function f, const Set& candidates) const {
    const Row c = t[j - 2 * p_], d = t[j - p_];
    const Row b1 = t[y - 3 * p_], c1 = t[y - 2 * p_], d1 = t[y - p_];
    const bool last = static_cast<unsigned>(j + 2 * p_) >= free;
    Set keep{};
    candidates.each([&](Row value) {
      auto zs = inverse(table_(s, b1, c1, d1, value), s, t[target]);
      if(static_cast<unsigned>(y + p_) >= free)
        zs &= Set{{1}};
      if(!zs.empty() && inverse(f, 1 - s, value).each([&](Row u) {
           return !(zs & outputs(table_(s, c, d, x, u), last)).empty();
         }))
        keep.set(value);
      return false;
    });
    return keep;
  }

  // Output offsets are j + jump - span*p, then successively p
  // higher. The first nonnegative one is in [0,p) and names Y.
  // On a diagonal, if we need TWO future rows U,V, the intervening
  // known target constrains U independently at each transverse cell.
  Set successors(const Row* t, int s, int j, int slot, std::size_t free, Row x, const Set& domain) const {
    const int r = j + order_.jump[slot];
    const bool blank = static_cast<unsigned>(j + p_) >= free;
    if constexpr(!Diagonal) {
      if(r >= p_)
        return image(table_.evolve(t[j - 2 * p_], t[j - p_], x));
      if(blank)
        return image(table_.evolve(t[j - p_], x, 0));
      auto ys = table_.out(t[j - p_], x);
      for(auto& v : ys.bits)
        v |= v << 1;
      return ys;
    } else {
      const Row b = t[j - 3 * p_], c = t[j - 2 * p_], d = t[j - p_];
      if(r >= 2 * p_)
        return image(table_(s, t[j - 4 * p_], b, c, d)(x));
      const auto f = table_(1 - s, b, c, d, x);
      if(r >= p_) {
        const auto ys = outputs(f, blank);
        if constexpr(Words <= joint_words) {
          const int y = r - p_;
          const int target = y + order_.jump[order_.next[slot]] - p_;
          if(!blank && target < 0)
            return joint_outputs(t, s, j, y, target, free, x, f, ys & domain);
        }
        return ys;
      }
      Set us = inverse(f, 1 - s, t[r - p_]);
      if(blank)
        us &= Set{{1}};
      Set ys{};
      const bool last = static_cast<unsigned>(j + 2 * p_) >= free;
      us.each([&](Row u) {
        ys |= outputs(table_(s, c, d, x, u), last);
        return (ys & domain) == domain;
      });
      return ys;
    }
  }

  // Support both ends of a diagonal link. A pair needs a test only if it
  // can add a value to keep or to reached, so once X and Y both have a
  // witness their own pair is skipped. The result equals testing every
  // pair with successors().
  void support(const Row* t, int s, int j, int slot, std::size_t free, const Set& xs, const Set& ys,
               Set& keep, Set& reached) const requires (Diagonal) {
    const int r = j + order_.jump[slot];
    const bool blank = static_cast<unsigned>(j + p_) >= free;
    const bool last = static_cast<unsigned>(j + 2 * p_) >= free;
    const Row b = t[j - 3 * p_], c = t[j - 2 * p_], d = t[j - p_];
    auto minus = [](Set a, const Set& rhs) {
      for(unsigned i = 0; i < Words; ++i)
        a.bits[i] &= ~rhs.bits[i];
      return a;
    };
    if(r >= 2 * p_) {
      const auto f = table_.bind(s, t[j - 4 * p_], b, c);
      const auto g = f(d);
      xs.each([&](Row x) {
        const auto good = image(g(x)) & ys;
        if(!good.empty()) {
          keep.set(x);
          reached |= good;
        }
        return false;
      });
      return;
    }
    const auto first = table_.bind(1 - s, b, c, d);
    if(r < p_) {
      xs.each([&](Row x) {
        Set us = inverse(first(x), 1 - s, t[r - p_]);
        if(blank)
          us &= Set{{1}};
        if(us.empty())
          return false;
        const auto second = table_.bind(s, c, d, x);
        const auto want = minus(ys, reached);
        Set good{};
        us.each([&](Row u) {
          good |= outputs(second(u), last) & ys;
          return !good.empty() && (good & want) == want;
        });
        if(!good.empty()) {
          keep.set(x);
          reached |= good;
        }
        return false;
      });
      return;
    }
    const int y = r - p_;
    const int target = y + order_.jump[order_.next[slot]] - p_;
    const bool joint = Words <= joint_words && !blank && target < 0;
    if(!joint) {
      xs.each([&](Row x) {
        const auto good = outputs(first(x), blank) & ys;
        if(!good.empty()) {
          keep.set(x);
          reached |= good;
        }
        return false;
      });
      return;
    }
    if constexpr(Words <= joint_words) {
      // See joint_outputs. The Z set belongs to Y alone.
      const auto below = table_.bind(s, t[y - 3 * p_], t[y - 2 * p_], t[y - p_]);
      const bool end = static_cast<unsigned>(y + p_) >= free;
      std::array<Set, 64 * Words> zs;
      Set known{};
      xs.each([&](Row x) {
        const auto f = first(x);
        const auto candidates = outputs(f, false) & ys;
        if(candidates.empty())
          return false;
        const auto second = table_.bind(s, c, d, x);
        std::array<Set, 64 * Words> images;
        Set evaluated{};
        auto test = [&](Row value) {
          if(!known.contains(value)) {
            known.set(value);
            zs[value] = inverse(below(value), s, t[target]);
            if(end)
              zs[value] &= Set{{1}};
          }
          const auto& allowed = zs[value];
          return !allowed.empty() && inverse(f, 1 - s, value).each([&](Row u) {
            if(!evaluated.contains(u)) {
              evaluated.set(u);
              images[u] = outputs(second(u), last);
            }
            return !(allowed & images[u]).empty();
          });
        };
        bool hit = false;
        minus(candidates, reached).each([&](Row value) {
          if(test(value)) {
            hit = true;
            reached.set(value);
          }
          return false;
        });
        if(hit || (candidates & reached).each(test))
          keep.set(x);
        return false;
      });
    }
  }

  // Fold a domain by the low three bits. For each subset of these
  // eight patterns, tabulate the entire set of allowed mate patterns.
  // This test costs the same for a one-bit or a three-bit overlap.
  Word mates(unsigned side, const Set& xs) const {
    Word rows = 0;
    for(auto word : xs.bits)
      rows |= word;
    rows |= rows >> 32;
    rows |= rows >> 16;
    rows |= rows >> 8;
    return companion_[side][rows & 255];
  }

  static Set restrict_edge(Set set, Word pattern) {
    for(auto& word : set.bits)
      word &= pattern;
    return set;
  }

  // Restrict both ends of a link, scheduling only arcs whose inputs
  // may have changed. The two affected time links are incident on the
  // phase just advanced. The additional glide links carry at most
  // three bits, regardless of width.
  bool propagate(const Row* t, int h, int root, std::size_t free, Ring& ring, unsigned dirty, int slot) const {
    for(;;) {
      dirty &= ~(1U << slot);
      const int j = slot >= root ? slot - root : slot + p_ - root;
      const auto s = side(slot, h, j);
      auto& xs = ring[slot];
      const int next = order_.next[slot];
      auto& ys = ring[next];
      Set keep{}, reached{};
      const auto forward = [&] {
        xs.each([&](Row x) {
          const auto good = successors(t, s, j, slot, free, x, ys) & ys;
          if(!good.empty()) {
            keep.set(x);
            reached |= good;
          }
          return false;
        });
      };
      if constexpr(Diagonal) {
#if defined(RLIFE_SUPPORT_CHECK)
        forward();
        Set keep2{}, reached2{};
        support(t, s, j, slot, free, xs, ys, keep2, reached2);
        if(keep != keep2 || reached != reached2)
          std::abort();
#else
        // Through five bits every transfer is a single table lookup and
        // testing all pairs is faster.
        if(order_.bits <= 5)
          forward();
        else
          support(t, s, j, slot, free, xs, ys, keep, reached);
#endif
      } else {
        // The deterministic orthogonal link can also be traversed
        // in reverse. Both ghosts represent the same output. Look up
        // its preimage only once and keep the allowed ghost values.
        if(j + order_.jump[slot] >= p_ && xs.count() > ys.count()) {
          auto even = ys;
          for(auto& v : even.bits)
            v = (v | (v >> 1)) & 0x5555555555555555ULL;
          even.each([&](Row y) {
            const auto good = table_.inverse(t[j - 2 * p_], t[j - p_], y) & xs;
            if(!good.empty()) {
              reached |= image(y);
              keep |= good;
            }
            return false;
          });
          reached &= ys;
        } else {
          forward();
        }
      }
      if(keep.empty())
        return false;
      if(keep != xs) {
        xs = keep;
        dirty |= 1U << order_.previous[slot];
      }
      if(reached != ys) {
        ys = reached;
        dirty |= 1U << next;
      }
      if(ghost_ && (!(root & 1) || (j > 0 && j + 1 < p_))) {
        const int mate = slot ^ 1;
        auto& other = ring[mate];
        const auto supported = restrict_edge(other, mates(s, keep));
        if(supported.empty())
          return false;
        if(supported != other) {
          other = supported;
          dirty |= (1U << mate) | (1U << order_.previous[mate]);
        }
      }
      if(!dirty)
        return true;
      slot = std::countr_zero(dirty);
    }
  }

  Row evolve(const Row* t, int h, int j) const {
    if constexpr(Diagonal) {
      return table_(order_.side(h + j), t[j - 4 * p_], t[j - 3 * p_], t[j - 2 * p_], t[j - p_])(t[j]);
    } else {
      return table_.evolve(t[j - 2 * p_], t[j - p_], t[j]);
    }
  }

  // The seed phase and all its trailing zeros are given. Its lower
  // rows determine the missing rows in its successor, then the next
  // phase, until we come back to the seed. For glides advance the two
  // half-period partners together and reconstruct each other's ghost.
  bool trial(Row* t, int h, int free, int first, const Ring& domains) const {
    const int step = 1 + ghost_;
    int j = first;
    for(int phase = 0; phase < p_; phase += step) {
      const int slot = (h + j) % p_;
      const int shift = order_.jump[slot] - span * p_;
      const int to = order_.next[slot];
      const int orientation = (to & 1) ? -1 : 1;
      auto assign = [&](int r, int target, Row y) {
        if(r < 0 || r >= free || phase + step == p_)
          return t[r] == y;
        if(r < p_ && !domains[target].contains(y))
          return false;
        t[r] = y;
        return true;
      };
      for(int i = j; i < free + 2 * span * p_; i += p_) {
        const int r = i + shift;
        auto y = evolve(t, h, i);
        if(y == invalid)
          return false;
        if(ghost_) {
          auto z = evolve(t, h, i + 1);
          if(z == invalid)
            return false;
          const bool axis = order_.odd && !order_.side(h + i);
          if(axis && ((y ^ z) & 2))
            return false;
          y |= (z >> (1 + axis)) & 1;
          z |= (y >> (1 + axis)) & 1;
          if(!assign(r + orientation, to ^ 1, z))
            return false;
        }
        if(!assign(r, to, y))
          return false;
      }
      j = ((to & ~static_cast<int>(ghost_)) + p_ - h % p_) % p_;
    }
    return true;
  }

  // Confirm the last free choice by checking every remaining equation
  // through the final blank window. The bound is tile-aligned, so no
  // glide pair straddles the cut.
  bool closes(const Row* t, int h, int root) const {
    const int length = 2 * span * p_;
    std::array<Row, 4 * span * LatticeOrder::max_period> scratch{};
    std::copy_n(t - length, length, scratch.begin());
    const auto* x = scratch.data() + length;
    for(int j = 0; j < length; ++j) {
      const auto y = x[j + order_.jump[root] - span * p_] & ~ghost_;
      if(evolve(x, h, j) != y)
        return false;
      if(++root == p_)
        root = 0;
    }
    return true;
  }

public:
  static constexpr unsigned words = Words;
  struct State {
    static constexpr int offset = 0;
    Ring ring;
    int h;
  };
  struct Payload {
    Ring ring;
  };

  LatticeCycle(const LatticeOrder& order, const RuleTable& rule, EdgeMode, unsigned, bool)
      : order_(order), p_(order.p), ghost_(order.paired), table_(make_table(order, rule)) {
    for(unsigned s = 0; s < 2; ++s) {
      active_[s] = (1U << (order.live_bits[s] + ghost_)) - 1;
      full_[s] = box<Words>(0, active_[s]);
      if(ghost_) {
        for(unsigned x = 0; x < 8; ++x) {
          const auto key = LatticeOrder::partner(order.signature(x, s));
          for(unsigned y = 0; y < 8; ++y)
            if(order.signature(y, s) == key)
              companion_[s][1U << x] |= 0x0101010101010101ULL << y;
        }
        for(unsigned i = 1; i < 256; ++i)
          companion_[s][i] = companion_[s][i & -i] | companion_[s][i & (i - 1)];
      }
    }
  }

  void prioritize(State& state, int, std::size_t h, std::size_t, int) const {
    state.h = h % (2 * p_);
  }

  static Row take(State& state, int root) { return state.ring[root].take(); }
  static bool pending(const State& state, int root) { return !state.ring[root].empty(); }
  static Payload release(State& at, int root) {
    Payload out{at.ring};
    at.ring[root] = {};
    return out;
  }
  static void load(State& at, const Payload& data) { at.ring = data.ring; }

  // On a shallow strip an entire physical phase can have fewer
  // possibilities than the first few interleaved rows. A phase with
  // no activity cannot generate a ship. For a glide, two simultaneous
  // half-strips encode one physical phase, with a shared axis if odd.
  void initial_ending(int free, int first, unsigned begin, unsigned end,
                      std::vector<Row>& path, std::uint64_t& trials) const {
    constexpr int length = 2 * span * LatticeOrder::max_period;
    constexpr int extra = (LatticeOrder::seed_rows + 1) * LatticeOrder::max_period;
    std::array<Row, 2 * length + extra> scratch{};
    auto* x = scratch.data() + length;
    Ring domains;
    for(int j = 0; j < p_; ++j)
      domains[j] = initial(x, order_.side(j), j, order_.jump[j], free);
    for(unsigned bits = begin; bits < end; ++bits) {
      ++trials;
      auto data = bits;
      for(int i = first; i < free; i += p_) {
        const auto s = order_.side(i);
        const unsigned n = order_.live_bits[s], mask = (1U << n) - 1;
        const unsigned a = data & mask;
        data >>= n;
        if(ghost_) {
          const bool axis = order_.odd && !s;
          const unsigned b = ((data << axis) | (axis && (a & 1))) & mask;
          data >>= n - axis;
          x[i] = (a << 1) | ((b >> axis) & 1);
          x[i + 1] = (b << 1) | ((a >> axis) & 1);
        } else {
          x[i] = a;
        }
      }
      if(trial(x, 0, free, first, domains) && std::any_of(x, x + order_.tile, [](Row y) { return y != 0; })) {
        path.resize(2 * span * p_);
        path.insert(path.end(), x, x + free);
        break;
      }
    }
  }

  // A late cut has a phase with at most one missing row. Try the
  // cheapest such seed. A large domain just defers to chronological DFS.
  Answer finish(const Row* t, std::size_t height, int free, const State& state, Row* result) const {
    if(ghost_ && (height & 1))
      return Answer::Defer;
    const int h = height % (2 * p_);
    const auto& domains = state.ring;
    int first = free;
    if(free >= p_) {
      unsigned best = 17;
      for(int j = free - p_; j < p_; j += 1 + ghost_) {
        const int b = (h + j) % p_;
        unsigned cost = domains[b].count();
        if(ghost_)
          cost *= domains[b + 1].count();
        if(cost < best) {
          best = cost;
          first = j;
          if(best == 1)
            break;
        }
      }
      if(first == free)
        return Answer::Defer;
    }
    constexpr int length = 2 * span * LatticeOrder::max_period;
    std::array<Row, 2 * length + 2 * LatticeOrder::max_period> scratch{};
    auto* x = scratch.data() + length;
    std::copy_n(t - 2 * span * p_, 2 * span * p_, x - 2 * span * p_);
    const int seed = (h + first) % p_;
    // trial overwrites the other phases before reading them.
    if(!domains[seed].each([&](Row a) {
      x[first] = a;
      if(!ghost_)
        return trial(x, h, free, first, domains);
      const auto key = companion_[order_.side(h + first)][1U << (a & 7U)];
      return restrict_edge(domains[seed + 1], key).each([&](Row b) {
        x[first + 1] = b;
        return trial(x, h, free, first, domains);
      });
    }))
      return Answer::No;
    std::copy_n(x, free, result);
    return Answer::Yes;
  }

  bool begin(const Row* t, Payload& data, std::size_t free) const {
    if(free < static_cast<unsigned>(p_)) // a whole phase would be blank
      return false;
    for(int j = 0; j < p_; ++j)
      data.ring[j] = initial(t, side(j, 0, j), j, order_.jump[j], free);
    return propagate(t, 0, 0, free, data.ring, (1U << p_) - 1, 0);
  }

  bool extend(Row* t, int slot, std::size_t free, const State& at, State& child, Row x) const {
    *t++ = x;
    const auto root = slot + 1 == p_ ? 0 : slot + 1;
    int h = at.h + 1;
    if(h == 2 * p_)
      h = 0;
    if(--free == 0)
      return closes(t, h, root);
    auto& ring = child.ring;
    ring = at.ring;
    const auto before = order_.previous[slot];
    const int j = before >= root ? before - root : before + p_ - root;
    const auto jump = order_.jump[before];
    unsigned dirty = 1U << slot;
    if(j + jump == span * p_ - 1) {
      const auto supported = ring[before] & initial(t, side(before, h, j), j, jump, free);
      if(supported.empty())
        return false;
      if(supported != ring[before]) {
        dirty |= 1U << order_.previous[before];
        ring[before] = supported;
      }
    }
    ring[slot] = initial(t, side(slot, h, p_ - 1), p_ - 1, order_.jump[slot], free);
    if(ring[slot].empty())
      return false;
    if(ghost_ && (slot & 1)) {
      ring[slot] = restrict_edge(ring[slot], mates(side(slot, h, p_ - 1), ring[slot - 1]));
      if(ring[slot].empty())
        return false;
    }
    if(ghost_ && !(slot & 1)) {
      const auto key = companion_[side(slot, at.h, 0)][1U << (x & 7U)];
      const auto supported = restrict_edge(ring[root], key);
      if(supported.empty())
        return false;
      if(supported != ring[root]) {
        ring[root] = supported;
        dirty |= (1U << root) | (1U << order_.previous[root]);
      }
    }
    // Process the incoming link first to reduce the fresh domain.
    return propagate(t, h, root, free, ring, dirty, before);
  }
};

} // namespace rlife::llsss::rows
