#include "row_search.hpp"
#include "frontier_band.hpp"
#include "frontier_order.hpp"
#include "frontier_pairs.hpp"
#include "frontier_pass.hpp"
#ifdef RLIFE_FRONTIER_TRIALS
#include "trial_log.hpp"
#endif
#ifdef RLIFE_FRONTIER_FAULTS
#include "frontier_faults.hpp"
#else
#define RLIFE_FRONTIER_INTERRUPT(point) ((void)0)
#endif
#if defined(RLIFE_VALLEY) || defined(RLIFE_FRONTIER_WINDOWS)
#include "lineage.hpp"
#include "window_stats.hpp"
#endif

#include <cstring>

namespace rlife::llsss::rows {
namespace {

using Clock = std::chrono::steady_clock;
using Block = std::vector<Word>;
using Queue = std::vector<Block>;
constexpr unsigned handoff_batch = 32, handoff_backlog = 128, idle_batches = 8;
constexpr unsigned block_limit = 256;
constexpr Word handoff_interval = 65536;
template <class Row> using Lists = std::array<std::vector<Row>, Order::max_period>;
template <class Row> using Views = std::array<const std::vector<Row>*, Order::max_period>;

// The unit of scheduling, checkpointing and disk partitioning is an
// independent group of prefixes at one depth. Store the first path in
// full. Later records replace only the suffix that differs from the
// preceding path. The p-k live domains follow, in chronological order.
// An optional lexicographic lower bound on continuations follows the
// suffix. It excludes only siblings fully refuted during a probe.
// Fit whole rows into words, with at least one byte per entry.
// Header bit 63 distinguishes packed records from the 16-bit layout.
// A resumed round can contain both layouts until it has drained.
template <unsigned Words>
constexpr unsigned row_bits = Words <= 4 ? 8 : Words <= 16 ? 6 + std::countr_zero(Words) :
                              Words <= 64 ? 12 : Words <= 512 ? 16 : 21;

// In a wide record even a full domain needs only 20 bits for size-1.
// Use the spare bit to leave a large domain implicit in the window.
constexpr unsigned implicit_list = 1U << 20;
constexpr unsigned list_limit = 1024;
// In a dense wide domain a single trial can take milliseconds.
// Limit consecutive trials on one worker before giving up siblings.
template <unsigned Words> constexpr unsigned wide_trials = (1U << 22) / Words;

// When several rows have the same physical W, the time jump depends
// on the phase. At cut h the known image of X_j lies at j-p+jump.
// Exactly p-k offsets have that image before the cut. They need not
// be the first p-k offsets if h lies inside a tile.
struct QueueLayout {
  const int p, count, tile;
  std::array<std::array<unsigned char, Order::max_period>, Order::max_period> slots{};
  explicit QueueLayout(const Order& order) : p(order.p), count(p-order.k), tile(order.tile) {
    for(int root = 0; root < p; ++root) {
      int n = 0;
      for(int j = 0; j < p; ++j) {
        const int slot = (root+j)%p;
        if(j+order.jump[slot] < p)
          slots[root][n++] = slot;
      }
      if(n != count)
        throw std::logic_error("inconsistent number of explicit phases");
    }
  }
};

template <class Row> struct Bound {
  std::array<Row, FrontierOptions::max_probe> rows{};
  unsigned length = 0;
};

template <class Row> struct Output {
  Queue blocks;
  std::vector<Row> previous;
  std::uint64_t count = 0;

  // A worker appends to just one block at a time. Rewinding the
  // cursor discards every output from an interrupted input block.
  struct Cursor {
    std::size_t blocks, words;
    Word last_count, count;
  };
  Cursor mark() const {
    if(blocks.empty())
      return {};
    return {blocks.size(), blocks.back().size(), blocks.back()[1], count};
  }
  void rewind(Cursor at) {
    blocks.resize(at.blocks);
    previous.clear();
    count = at.count;
    if(at.blocks) {
      blocks.back().resize(at.words);
      blocks.back()[1] = at.last_count;
    }
  }

  template <unsigned Bits, bool final_cut = false>
  void append(const Row* path, std::size_t h, const Views<Row>& lists, const QueueLayout& layout, unsigned group,
              unsigned bound = 0, const Row* hint = nullptr) {
    if(blocks.empty() || blocks.back()[1] >= group)
      blocks.push_back({h, 0});
    auto& block = blocks.back();
    std::size_t common = 0;
    if(group > 1) {
      // Consecutive results often share most of their history even
      // when the inputs belonged to different blocks or workers. The
      // actual rows also handle a gap closed in an arbitrary order.
      if(block[1] && previous.size() == h) {
        while(common+32 < h && !std::memcmp(path+common, previous.data()+common, 32*sizeof(Row)))
          common += 32;
        while(common+1 < h && path[common] == previous[common])
          ++common;
      }
      previous.resize(h);
      std::copy(path+common, path+h, previous.begin()+common);
    }
    ++block[1];
    ++count;
    constexpr unsigned per = 64 / Bits;
    block.push_back(common | (Word{bound} << 56) | (Word{Bits != 16} << 63));
    std::size_t entries = h - common + bound + layout.count;
    const auto& slots = layout.slots[h % layout.p];
    // A large list already forces a full support pass on reload. At
    // the round goal there are no untried range restrictions left.
    // Rebuild the other domains from the same window in that pass.
    bool all_implicit = false;
    if constexpr(Bits == 21 && final_cut)
      for(int j = 0; j < layout.count; ++j)
        all_implicit |= lists[slots[j]]->size() > list_limit;
    auto omit = [&](int j, std::size_t n) {
      // Seed ranges and donated first lists never exceed list_limit.
      // Such restrictions cannot be inferred from the physical rows.
      return Bits == 21 && (h == static_cast<unsigned>(2*layout.p) ? j != 0 : all_implicit || n > list_limit);
    };
    for(int j = 0; j < layout.count; ++j) {
      const auto n = lists[slots[j]]->size();
      if(!omit(j, n))
        entries += n;
    }
    const auto pos = block.size();
    block.resize(pos + (entries + per-1) / per);
    Word* dst = block.data() + pos;
    std::size_t n = 0;
    auto write = [&](const Row* src, std::size_t size) {
      if constexpr(Bits == 16 && std::endian::native == std::endian::little) {
        std::memcpy(reinterpret_cast<unsigned char*>(dst) + n * sizeof(Row), src, size * sizeof(Row));
        n += size;
      } else {
        for(std::size_t i = 0; i < size; ++i, ++n)
          dst[n / per] |= Word{src[i]} << (Bits * (n % per));
      }
    };
    write(path + common, h - common);
    if(bound)
      write(hint ? hint : path+h, bound);
    for(int j = 0; j < layout.count; ++j) {
      const auto& v = *lists[slots[j]];
      const bool implicit = omit(j, v.size());
      const Row len = implicit ? implicit_list : v.size() - (Bits != 16);
      write(&len, 1);
      if(!implicit)
        write(v.data(), v.size());
    }
  }
};

struct Input {
  const Block& block;
  std::size_t pos = 2;

  static void check(bool ok) {
    if(!ok)
      throw std::runtime_error("invalid breadth-first queue block");
  }

  template <unsigned Bits, class Row>
  std::size_t read(Row* path, std::size_t h, Lists<Row>& data, Bound<Row>& bound, const QueueLayout& layout,
                   unsigned values, bool validate) {
    check(pos < block.size());
    if constexpr(Bits < 16)
      if(!(block[pos] >> 63))
        return read<16>(path, h, data, bound, layout, values, validate);
    constexpr unsigned per = 64 / Bits;
    const auto header = block[pos++];
    check((header >> 63) == (Bits != 16));
    const auto shared = header & ((Word{1}<<56)-1);
    bound.length = (header >> 56) & 127;
    check(bound.length <= bound.rows.size());
    check(shared < h && (pos != 3 || !shared));
    const auto* src = block.data() + pos;
    std::size_t n = 0;
    auto copy = [&](Row* dst, std::size_t size) {
      check(n + size <= per * (block.size() - pos));
      if constexpr(Bits == 16 && std::endian::native == std::endian::little) {
        std::memcpy(dst, reinterpret_cast<const unsigned char*>(src) + n * sizeof(Row), size * sizeof(Row));
        n += size;
      } else {
        for(std::size_t i = 0; i < size; ++i, ++n)
          dst[i] = (src[n / per] >> (Bits * (n % per))) & ((1U << Bits) - 1);
      }
    };
    copy(path + shared, h - shared);
    if(bound.length)
      copy(bound.rows.data(), bound.length);
    const int p = layout.p;
    if(validate) {
      check(std::all_of(path, path + 2*p, [](Row x) { return !x; }));
      check(h < static_cast<unsigned>(2*p+layout.tile) ||
            std::any_of(path+2*p, path+2*p+layout.tile, [](Row x) { return x != 0; }));
      check(std::all_of(bound.rows.begin(), bound.rows.begin()+bound.length, [&](Row x) { return x < values; }));
      check(std::all_of(path + shared, path + h, [&](Row x) { return x < values; }));
    }
    for(auto& list : data)
      list.clear();
    const auto& slots = layout.slots[h % p];
    for(int j = 0; j < layout.count; ++j) {
      auto& list = data[slots[j]];
      Row len;
      copy(&len, 1);
      if constexpr(Bits == 21)
        if(len == implicit_list) {
          check(j || h > static_cast<unsigned>(2*p));
          continue;
        }
      len += Bits != 16;
      check(len && len <= values);
      list.resize(len);
      copy(list.data(), len);
      if(validate)
        check(list.back() < values &&
              std::adjacent_find(list.begin(), list.end(), std::greater_equal<>()) == list.end());
    }
    pos += (n + per-1) / per;
    return shared;
  }
};

// A cache miss, eviction or lock collision costs work only. An accepted
// hit compares every row under the lock. All insertions in one round
// have equal depth. Older rounds have at least as much remaining height.
// For coprime orthogonal motion the jump is constant at every cut.
template <class Row> class Windows {
  struct Slot {
    std::atomic_flag busy{};
    unsigned char phase = 0;
    Row rows[2 * Order::max_period]{};
  };
  unsigned size_;
  std::unique_ptr<Slot[]> slots_;

public:
  explicit Windows(unsigned size) : size_(std::bit_floor(size)), slots_(std::make_unique<Slot[]>(size_)) {}

  bool seen(const Row* begin, int n, unsigned phase) {
    if(!size_)
      return false;
    Word key = phase;
    for(int i = 0; i < n; ++i)
      key = (key ^ begin[i]) * 0x9e3779b97f4a7c15ULL;
    auto& slot = slots_[(key >> 32) & (size_-1)];
    if(slot.busy.test_and_set(std::memory_order_acquire))
      return false;
    const bool hit = phase == slot.phase && std::equal(begin, begin+n, slot.rows);
    if(!hit) {
      std::copy_n(begin, n, slot.rows);
      slot.phase = phase;
    }
    slot.busy.clear(std::memory_order_release);
    return hit;
  }
};

struct Totals {
  Counts stats;
  PassCounts priority;
  JoinCounts decisions;
  Word postponed = 0, ranges = 0, forwarded = 0;
  Word rebuilt = 0, refuted = 0, removed = 0, rebuild_ns = 0;
  Word bands = 0, overflows = 0, empty = 0, paths = 0;
  std::uint64_t probes = 0, rejected = 0, capped = 0, duplicates = 0, generated = 0, reused = 0, skipped = 0;
};

template <class Row> struct alignas(64) Worker : Totals {
  std::vector<Row> path;
  Bound<Row> bound;
  Lists<Row> data;
  Output<Row> out, donated;
};

template <class Row> struct Round {
  const Options& options;
  const Order& order;
  const std::size_t end;
  const FrontierRecord& record;
  const SeedPlans plans;
  const QueueLayout layout;
  const CutOrders cuts;
  Windows<Row> cache;
  Lists<Row> blank;
  std::vector<Row> mirror;
  std::mutex lock;
  std::vector<Row> solution;
  std::atomic<bool> stopped{false};
  std::atomic<bool> crowded{false};
  std::atomic<bool> idle{false};
  std::size_t record_depth, height = 0, cut = 0, horizon = 0;
  unsigned group = 1;
  unsigned values;
  bool validate = false;
  std::size_t rebuild_through = 0;

  Round(const Options& o, const Order& ord, unsigned bits, std::size_t last, const FrontierRecord& cb)
      : options(o), order(ord), end(last), record(cb), plans(ord, last), layout(ord), cuts(ord),
        cache(o.max_rss_bytes ? std::min<Word>(o.frontier.cache, o.max_rss_bytes / 256) : o.frontier.cache),
        record_depth(2 * ord.p), values(1U << bits) {
    if(options.left_edge == EdgeMode::Background) {
      mirror.resize(values);
      for(unsigned x = 1; x < values; ++x)
        mirror[x] = (mirror[x >> 1] >> 1) | ((x & 1U) << (bits - 1));
    }
  }

  void note(Worker<Row>& w, std::size_t h) {
    if(h <= w.stats.deepest)
      return;
    w.stats.deepest = h;
    if(record) {
      std::lock_guard guard(lock);
      if(h > record_depth) {
        record({w.path.begin(), w.path.begin()+h});
        record_depth = h;
      }
    }
  }

  void complete(const Worker<Row>& w, std::size_t h) {
    std::lock_guard guard(lock);
    if(solution.empty())
      solution.assign(w.path.begin(), w.path.begin() + h);
    stopped.store(true, std::memory_order_relaxed);
  }

  bool pause() {
    if(record.poll)
      record.poll();
    if(stopped.load(std::memory_order_relaxed))
      return true;
    if(!checkpoint_interrupt_requested() && (!options.max_rss_bytes || getMaxRSS() < options.max_rss_bytes))
      return false;
    stopped.store(true, std::memory_order_relaxed);
    return true;
  }

  // Reject this particular loop even with no shared window cache.
  // Every queue entry has only necessary domain restrictions. Deleting
  // a cycle after the initial activity gives a shorter valid witness.
  bool redundant(Worker<Row>& w) {
    const int n = 2 * order.p;
    if(cut < static_cast<unsigned>(3 * order.p))
      return false;
    const auto* begin = w.path.data() + cut - n;
    if(cache.seen(begin, n, order.tile == 1 ? 0 : cut % order.p)) {
      ++w.duplicates;
      return true;
    }
    if(end == SIZE_MAX) {
      for(auto* q = w.path.data() + order.p + cut % order.p; q < begin; q += order.p) {
        if(*q == *begin && std::equal(begin + 1, begin + n, q + 1)) {
          ++w.stats.loops;
          return true;
        }
      }
    }
    return false;
  }
};

template <unsigned Words> class Expansion {
  using Row = ProjectedRow<Words>;
  static constexpr Row invalid = std::numeric_limits<Row>::max();
  using Cycle = ProjectedCycle<Words>;
  using State = typename Cycle::State;
  Round<Row>& r;
  const Cycle& cycle;
  Worker<Row>& w;
  const int p, k;
  std::deque<State> stack;
  std::array<WideSupport, (Words > 512 ? Order::max_period : 0)> support;
  std::vector<LowerRowsFor<Row>> links;
  Word budget = 0, split_at = 0;
  bool release_ranges = false;
  std::size_t origin = 0;
  unsigned proof = 0;
  PriorityPass pass;
  FrontierStorage codec;
  Block restored;
#ifdef RLIFE_FRONTIER_TRIALS
  TrialLog log;
#endif

  bool unprobed_cut(std::size_t h) const {
    return h+1 == r.cut && r.cut == r.horizon && r.end-h > 5U*p;
  }

  bool extend(Row* t, std::size_t h, State& state, State& child, Row x) {
    if(links.empty()) {
      if constexpr(Words > 512)
        return cycle.extend(t, h % p, r.end - h, state, child, x, nullptr,
                            unprobed_cut(h) ? list_limit : 0, support.data(), &w.decisions);
      return cycle.extend(t, h % p, r.end - h, state, child, x, nullptr, 0, nullptr, &w.decisions);
    }
    const auto depth = h - origin;
    const auto* incoming = depth >= static_cast<unsigned>(k) ? &links[depth-k] : nullptr;
    auto& out = links[depth];
    out.complete = false;
    const auto limit = h + k < r.horizon ? r.options.frontier.pairs : 0U;
    PairTransferFor<Row> transfer{incoming, out, limit, w.reused};
    return cycle.extend(t, h % p, r.end - h, state, child, x, &transfer);
  }

  // A short bounded search can resolve an entire physical phase
  // before the next chronological cut. At zero free rows this is an
  // exact check of the forced blank tail and may never be deferred.
  Answer close(std::size_t h, const State& state) {
    const auto free = r.end - h;
    const auto domains = cycle.domains(state);
    Ending<Cycle> ending(r.order, cycle.table, domains, h % p, free, 96, r.plans);
    const auto verdict = ending.solve(w.path.data() + h);
    if(verdict == Answer::Yes) {
      std::copy_n(ending.result(), free, w.path.data() + h);
      r.complete(w, r.end);
    } else if(verdict == Answer::No) {
      ++w.stats.joins;
    } else {
      if(!free)
        throw std::logic_error("forced blank tail was deferred");
      ++w.stats.deferred;
    }
    return verdict;
  }

  // At success or a budget stop, earlier siblings on the current
  // branch are exhausted. Save an inclusive lower bound, stopping
  // at the first out-of-order choice. Never inspect stale probe frames.
  void remember(std::size_t until) {
    if(r.options.frontier.order == FrontierOrder::Irregular || r.options.frontier.order == FrontierOrder::Cycle)
      return;
    for(auto h = r.cut; h < until; ++h) {
      const auto& state = stack[h-origin];
      if(state.offset)
        break;
      if(state.position > 1)
        proof = h+1-r.cut;
    }
  }

  // The same generator and ending tests run in both traversals. Stop
  // the turn at the first untried edge, even after a successful probe.
  // Keep this receipt local until the chronological traversal catches
  // up. A block rewind cancels receipts, outputs and donations together.
  bool endpoint(std::size_t h, int blank, bool matching) requires (Words <= 512) {
    const auto* first = w.path.data()+origin;
    auto tail = [&](bool equal) {
      return h == r.cut ? trial(h, blank, equal) : walk<false>(h, blank, equal);
    };
    if(pass.selecting) {
      ++w.priority.turns;
      pass.begin(first, w.stats.choices + r.options.frontier.turn);
#ifdef RLIFE_FRONTIER_TRIALS
      log.write(w, origin, TrialEvent::Begin, true, 0);
#endif
#ifdef RLIFE_FRONTIER_FAULTS
      const auto previous_hits = w.priority.hits;
#endif
      tail(matching);
      pass.limit = 0;
      if(pass.handled.back().length)
        ++w.priority.cursors;
#ifdef RLIFE_FRONTIER_FAULTS
      if(w.priority.hits != previous_hits && pass.handled.back().length) {
        RLIFE_FRONTIER_INTERRUPT("cursor");
        if(r.pause())
          return true;
      }
#endif
      return r.stopped.load(std::memory_order_relaxed);
    }
    const auto* receipt = pass.match(first);
    if(!receipt)
      return tail(matching);
    if(!receipt->length)
      return false;
    // The original bound can extend through this trial into its probe.
    // A shorter matching cursor must not undo any part of that proof.
    auto& bound = w.bound;
    if(matching && bound.length >= receipt->length &&
       std::equal(receipt->rows.begin(), receipt->rows.begin()+receipt->length, bound.rows.begin()))
      return tail(true);
    const auto saved = bound;
    bound.length = receipt->length;
    std::copy_n(receipt->rows.begin(), bound.length, bound.rows.begin());
    const bool stop = tail(true);
    bound = saved;
    return stop;
  }

  // At a contiguous cut a single row can have thousands of expensive
  // candidates. Hand off disjoint ranges of the untried
  // first list. The range stays explicit until the row is chosen.
  // No window is entered into the cache until the entire round has
  // advanced past this cut. A gap or a probe must finish locally.
  void give_siblings(std::size_t h, const State& state, bool matching) {
    const int root = h % p;
    const auto& list = *state.lists[root];
    auto views = state.lists;
    std::vector<Row> range;
    views[root] = &range;
    const auto used = h-origin;
    const unsigned left = matching ? w.bound.length-used : 0;
    // Narrow jobs can encode the entire remaining first list explicitly.
    constexpr unsigned group = Words <= 512 ? (1U << 15) : std::min(list_limit, wide_trials<Words>);
    for(auto pos = state.position; pos < list.size(); pos += group) {
      range.assign(list.begin()+pos, list.begin()+std::min(pos+group, list.size()));
      w.donated.template append<row_bits<Words>>(w.path.data(), h, views, r.layout, 1, left,
                          left ? w.bound.rows.data()+used : nullptr);
    }
  }

  bool can_donate(std::size_t next, bool matching) const {
    if constexpr(Words <= 512) {
      if(next+4 > r.cut)
        return false;
      if(!pass.handled.empty()) {
        const auto level = next-origin;
        if(level < PriorityPass::depth)
          return !pass.overlaps(w.path.data()+origin, level);
        // A temporary turn cursor must be consumed locally. An ordinary
        // donated block may ignore a saved proof after a change of order.
        return !matching || level >= w.bound.length;
      }
    }
    return true;
  }

  template <bool probe>
  bool advance(std::size_t next, int blank, bool matching) {
    if constexpr(!probe && Words <= 512) {
      if(next-origin == PriorityPass::depth) {
#ifdef RLIFE_FRONTIER_TRIALS
        const bool stop = endpoint(next, blank, matching);
        log.write(w, origin, TrialEvent::Prefix, pass.selecting, 0);
        return stop;
#else
        if(pass.selecting || !pass.handled.empty())
          return endpoint(next, blank, matching);
#endif
      }
    }
    if(next < (probe ? r.horizon : r.cut)) {
      if constexpr(!probe) {
        // A slow subtree can monopolize a worker for the rest of a
        // round. Return its remaining disjoint branches to the queue
        // as soon as they have a clean cut. Keep the original goal.
        const bool batched = r.options.frontier.pass != FrontierPass::Off;
        if(w.stats.choices >= split_at && batched) {
          // Keep a private limit until workers start to go idle. Then
          // close this record using whole untried ranges on the way up.
#ifndef RLIFE_FRONTIER_FIXED_BATCH
          release_ranges = release_ranges || r.idle.load(std::memory_order_relaxed);
#endif
          if(w.donated.count >= (release_ranges ? idle_batches : 1U)*handoff_batch*r.group ||
             r.crowded.load(std::memory_order_relaxed)) {
            ++w.postponed;
            release_ranges = false;
            split_at = w.stats.choices + handoff_interval;
          }
        }
        if(w.stats.choices >= split_at && can_donate(next, matching)) {
          const auto used = next-origin;
          const unsigned left = matching && used < w.bound.length ? w.bound.length-used : 0;
          w.donated.template append<row_bits<Words>>(w.path.data(), next, stack[used].lists, r.layout, 1, left,
                           left ? w.bound.rows.data()+used : nullptr);
          // A pass can expose a very wide set of unrelated small tails.
          // After one batch, do more local work before opening another.
          if(batched && !release_ranges && w.donated.count%handoff_batch == 0)
            split_at = w.stats.choices + handoff_interval;
          return false;
        }
      }
      return walk<probe>(next, blank, matching);
    }
    if constexpr(probe) {
      remember(r.horizon);
      return true;
    } else {
      return trial(next, blank, matching);
    }
  }

  bool trial(std::size_t next, int blank, bool matching) {
    ++w.generated;
    budget = 8192;
    proof = 0;
    const auto capped = w.capped;
#ifdef RLIFE_FRONTIER_TRIALS
    const auto before = w.probes;
#endif
    const bool rejected = r.horizon > r.cut && !walk<true>(next, blank, matching);
#ifdef RLIFE_FRONTIER_TRIALS
    log.write(w, origin, rejected ? TrialEvent::Rejected :
              pass.limit && pass.handled.back().length ? TrialEvent::Retry :
              w.capped != capped ? TrialEvent::Capped : TrialEvent::Confirmed, pass.selecting, w.probes-before);
#endif
    if(rejected) {
      ++w.rejected;
    } else if(r.stopped.load(std::memory_order_relaxed)) {
      return true;
    } else {
      if(pass.limit) {
        if(pass.handled.back().length) {
          // An interrupted probe has no verdict. Reassign the trial
          // including its original probe budget to the exact drain.
          ++w.priority.retries;
          return true;
        }
        if(r.horizon > r.cut && capped == w.capped) {
          ++w.priority.hits;
          pass.limit = w.stats.choices;
        }
      }
      if(r.redundant(w))
        return false;
      // With probing, most generated paths are already dead. Only
      // compare windows that might actually consume a queue entry.
      const auto& child = stack[next-origin];
      w.out.template append<row_bits<Words>, true>(w.path.data(), next, child.lists, r.layout, r.group, proof);
    }
    return false;
  }

  // A complete period can be chosen by a closed path in a small
  // relation. Failure to construct it is an ordering decision only.
  // The next boundary is contiguous, so all scheduling stays unchanged.
  template <bool probe>
  std::optional<bool> period(std::size_t h, const State& state) {
    auto* t = w.path.data() + h;
    const int root = h % p;
    BandCycleFor<Row> graph;
    ++w.bands;
    if(!graph.build(cycle.table, t, state.lists, root, p, k)) {
      ++w.overflows;
      return std::nullopt;
    }
    if(graph.empty()) {
      ++w.empty;
      return false;
    }
    const auto next = h+p;
    auto& child = stack[next-origin];
    if(!links.empty())
      for(auto d = h-origin; d < next-origin; ++d)
        links[d].complete = false;
    auto& partial = stack[h+1-origin];
    using Step = typename BandCycleFor<Row>::Step;
    auto step = [&](int j, bool first) {
      if constexpr(probe) {
        if(!budget--) {
          ++w.capped;
          return Step::Stop;
        }
        ++w.probes;
      }
      // The initial wide domains can take milliseconds per choice.
      if((++w.stats.choices & (Words > 512 ? 15U : 4095U)) == 0 && r.pause())
        return Step::Stop;
      if(!cycle.period_edge(t, root, j, first, partial))
        return Step::Skip;
      ++w.stats.kept;
      return Step::Continue;
    };
    return graph.each(t, step, [&](int last) {
      ++w.paths;
      if(!cycle.finish_period(t, root, last, partial, child))
        return false;
      r.note(w, next);
      // Fewer than p preceding blanks at entry. No completion is
      // possible inside this period or at its last row.
      int blank = 0;
      while(!t[p-1-blank])
        ++blank;
      return advance<probe>(next, blank, false);
    });
  }

  template <bool probe>
  bool walk(std::size_t h, int zeros, bool matching, unsigned mask = 0) {
    auto* t = w.path.data() + h;
    auto& state = stack[h - origin];
    auto& child = stack[h + 1 - origin];
    const int root = h % p;
    const auto goal = probe ? r.horizon : r.cut;
    const auto policy = r.options.frontier.order;
    if(policy == FrontierOrder::Cycle && h + p <= goal && h >= static_cast<unsigned>(3*p) &&
       zeros < p && r.end - h > static_cast<unsigned>(5*p)) {
      if(auto done = period<probe>(h, state))
        return *done;
    }
    if(policy == FrontierOrder::Projected && !state.offset && h + 1 < goal)
      cycle.prioritize(state, root, h, r.end - h, zeros);
    const auto base = h - std::popcount(mask);
    int pick = 0;
    if(mask || (policy == FrontierOrder::Irregular && k > 1 && h + 1 < goal &&
                h >= static_cast<unsigned>(3*p) && zeros < p && r.end - h > static_cast<unsigned>(5*p))) {
      const int length = std::min<std::size_t>(p, goal - base);
      pick = r.cuts.choose(state, base % p, length, mask);
    }
    const auto* pending = (mask || pick) ? state.lists[(base + pick) % p] : nullptr;
    const auto assigned = mask | (1U << pick);
    matching = matching && !pending && !state.offset && h-origin < w.bound.length;
    const Row lower = matching ? w.bound.rows[h-origin] : 0;
    if(lower) {
      const auto& list = *state.lists[root];
      while(state.position < list.size() && list[state.position] < lower)
        ++state.position;
      w.skipped += state.position;
    }
    const auto level = h-origin;
    if constexpr(!probe && Words <= 512)
      if(pass.selecting && level < PriorityPass::depth &&
         !pass.prepare(level, cycle.table, t, p, k, root, state, r.options.frontier, w.priority,
                       [&] { return r.pause(); }))
        return true;
    for(;;) {
      if constexpr(!probe && Words <= 512)
        if(pass.selecting && level < PriorityPass::depth && !pass.select(level, state.position))
          return false;
      if constexpr(Words > 512 && !probe) {
        if(w.stats.choices >= split_at && !pending && !state.offset) {
          give_siblings(h, state, matching);
          return false;
        }
      } else if constexpr(!probe) {
        // Do not re-admit the same root to the priority pass. No
        // pending receipt or temporary cursor may cross the handoff.
        if(release_ranges && level && !pending && !state.offset &&
           w.donated.count < idle_batches*handoff_batch*r.group && can_donate(h, matching)) {
          if(state.position < state.lists[root]->size()) {
            give_siblings(h, state, matching);
            ++w.ranges;
          }
          return false;
        }
      }
      const auto x = pending ? (state.position == pending->size() ? invalid : (*pending)[state.position++])
                             : cycle.take(state, root);
      if(x == invalid)
        return false;
      if(h < static_cast<unsigned>(3*p)) {
        if(!x && h+1 == static_cast<unsigned>(2*p+r.order.tile) && zeros+1 == r.order.tile)
          continue;
        if(!r.mirror.empty() && r.mirror[x] < x &&
           std::all_of(w.path.data() + 2*p, t, [&](Row v) { return r.mirror[v] == v; }))
          continue;
      }
      if constexpr(probe) {
        if(!budget--) {
          ++w.capped;
          // take() has advanced position, but extend() has not written
          // this row yet. The next search must still try x itself.
          if(!pending && !state.offset)
            *t = x;
          remember(h+1);
          return true;
        }
      }
      if constexpr(Words <= 512) {
        if(pass.limit && w.stats.choices >= pass.limit) {
          if constexpr(probe) {
            pass.defer(w.path.data()+origin, r.cut-origin);
          } else {
            *t = x;
            pass.defer(w.path.data()+origin, level+1);
          }
          return true;
        }
      }
      if constexpr(probe)
        ++w.probes;
      if((++w.stats.choices & (Words > 512 ? 15U : 4095U)) == 0 && r.pause())
        return true;
      if(pending && !links.empty())
        links[h - origin].complete = false;
      if(pending ? !r.cuts.extend(cycle.table, w.path.data() + base, base % p, mask, pick, x, state, child)
                 : !extend(t, h, state, child, x))
        continue;
      ++w.stats.kept;
      if(pending && (assigned & (assigned+1))) {
        ++w.stats.reordered;
        if(walk<probe>(h + 1, zeros, false, assigned))
          return true;
        continue;
      }
      if(child.offset < 0) {
        ++w.stats.reordered;
        if(walk<probe>(h + 1, zeros, false))
          return true;
        continue;
      }
      const auto next = h + 1;
      r.note(w, next);
      int blank = state.offset < 0 ? (*t ? 0 : x ? 1 : zeros + 2) : (x ? 0 : zeros + 1);
      if(pending) {
        blank = 0;
        while(blank < 2*p && !t[-blank])
          ++blank;
      }
      if(blank == 2*p) {
        r.complete(w, next);
        return true;
      }
      if(r.end - next < static_cast<unsigned>(SeedPlans::layers * p) &&
         next >= static_cast<unsigned>(2*p+r.order.tile)) {
        switch(close(next, child)) {
          case Answer::No: continue;
          case Answer::Yes: return true;
          case Answer::Defer: break;
        }
      }
      if(advance<probe>(next, blank, matching && x == lower))
        return true;
    }
  }

public:
  Expansion(Round<Row>& round, const Cycle& c, Worker<Row>& worker)
      : r(round), cycle(c), w(worker), p(r.order.p), k(r.order.k) {
    if(r.options.frontier.explicit_limit())
      links.resize(FrontierOptions::max_step + FrontierOptions::max_probe);
  }

  // A block can retire as soon as all its paths have been expanded.
  // Other workers can continue on expensive branches independently.
  void run(Block& block) {
    if(r.stopped.load(std::memory_order_relaxed))
      return;
    const auto mark = w.out.mark(), pending = w.donated.mark();
    const Totals saved = w;
    if(FrontierStorage::packed(block)) {
      FrontierStorage::unpack(block, restored);
      process(restored);
    } else {
      process(block);
    }
    if(r.stopped.load(std::memory_order_relaxed)) {
      std::lock_guard guard(r.lock);
      if(r.solution.empty()) {
        w.out.rewind(mark);
        w.donated.rewind(pending);
        static_cast<Totals&>(w) = saved;
        return;
      }
    }
    if(r.options.frontier.compressed) {
      // Only seal blocks after the input committed. Until then rewind()
      // may still need the former literal tail of the previous block.
      auto i = mark.blocks - (mark.blocks && mark.last_count < r.group);
      for(; i < w.out.blocks.size(); ++i)
        if(w.out.blocks[i][1] >= r.group)
          codec.pack(w.out.blocks[i]);
      for(auto& b : w.donated.blocks)
        codec.pack(b);
    }
    Block{}.swap(block);
  }

private:
  // At h-d all d explicit rows are known today. Start with *all* of
  // those singletons, then replay the ordinary necessary tests. The
  // result is a filter, never an ownership claim. Keep the old lists
  // and the lexical cursor as independent restrictions.
  bool rebuild(std::size_t h) requires (Words <= 512) {
    const int d = p-k;
    auto& start = stack[0].storage;
    for(auto& list : start)
      list.clear();
    for(int i = 0; i < d; ++i)
      start[(h-d+i)%p].push_back(w.path[h-d+i]);
    cycle.load(stack[0], start);
    for(int i = 0; i < d; ++i) {
      auto* t = w.path.data()+h-d+i;
      if(i == d/2)
        RLIFE_FRONTIER_INTERRUPT("replay");
      ++w.stats.replays;
      if(!cycle.extend(t, (h-d+i)%p, SIZE_MAX, stack[i], stack[i+1], *t))
        return false;
    }
    auto& kept = stack[0].temp;
    for(int i = 0; i < d; ++i) {
      const auto slot = (h+i)%p;
      auto& old = w.data[slot];
      const auto& fresh = *stack[d].lists[slot];
      kept.clear();
      std::set_intersection(old.begin(), old.end(), fresh.begin(), fresh.end(), std::back_inserter(kept));
      w.removed += old.size()-kept.size();
      if(kept.empty())
        return false;
      old.swap(kept);
    }
    return true;
  }

  bool prioritize(const State& state) const {
    const auto& f = r.options.frontier;
    if(f.pass == FrontierPass::Off || f.pass == FrontierPass::Control || origin != r.height ||
       origin < 3U*p || r.cut-origin < PriorityPass::depth)
      return false;
    Word product = 1;
    for(int j = 0; j < p-k; ++j) {
      product *= state.lists[(origin+j)%p]->size();
      if(product >= f.min_product)
        return true;
    }
    return false;
  }

  void process(const Block& block) {
    if(r.pause())
      return;
    const auto h = origin = block[0];
    w.path.resize(r.horizon + SeedPlans::layers * p);
    const bool reconstruct = h <= r.rebuild_through && h >= 3U*p;
    const auto frames = std::max<std::size_t>(r.horizon-h, reconstruct ? p-k : 0);
    if(stack.size() <= frames)
      stack.resize(frames + 1);
    auto& state = stack[0];
    Input in{block};
    ++w.stats.jobs;
    for(Word i = 0; i < block[1]; ++i) {
      if(r.stopped.load(std::memory_order_relaxed))
        return;
      [[maybe_unused]] const auto shared = in.read<row_bits<Words>>(w.path.data(), h, w.data, w.bound, r.layout, r.values, r.validate);
#ifndef NDEBUG
      for(auto i = std::max<std::size_t>(2*p, shared); i < h; ++i) {
        auto* t = w.path.data() + i;
        if(cycle.table.evolve(t[-2*p], t[-p], t[0]) != t[r.order.jump[i%p]-p])
          throw std::logic_error("frontier prefix violates an evolution equation");
      }
#endif
      if constexpr(Words <= 512) {
#if !defined(RLIFE_FRONTIER_FIXED_BATCH) && !defined(RLIFE_FRONTIER_KEEP_BLOCKS)
        // The whole block commits at once. After a costly record, let
        // the next worker start on its unopened neighbors immediately.
        // Decode each delta before handing off the full prefix, lists
        // and bound. These owners have had no replay or priority pass
        // yet. A singleton can never forward itself.
        if(i && w.donated.count >= handoff_batch && block[1]-i <= block_limit &&
           r.options.frontier.pass != FrontierPass::Off) {
          cycle.load(state, w.data);
          w.donated.template append<row_bits<Words>>(w.path.data(), h, state.lists, r.layout, 1,
                                                     w.bound.length, w.bound.rows.data());
          ++w.forwarded;
          continue;
        }
#endif
        if(reconstruct) {
          RLIFE_FRONTIER_INTERRUPT("before");
          if(checkpoint_interrupt_requested() && r.pause())
            return;
          ++w.rebuilt;
          const auto begin = Clock::now();
          const bool live = rebuild(h);
          w.rebuild_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-begin).count();
          RLIFE_FRONTIER_INTERRUPT("after");
          if(checkpoint_interrupt_requested() && r.pause())
            return;
          if(!live) {
            ++w.refuted;
            continue;
          }
        }
      }
      cycle.load(state, w.data);
      if constexpr(Words > 512) {
        if(h == static_cast<unsigned>(2*p)) {
          for(int j = 1; j < r.layout.count; ++j) {
            const auto slot = r.layout.slots[0][j];
            if(!state.lists[slot])
              state.lists[slot] = &r.blank[slot];
          }
        } else if(!cycle.restore(w.path.data()+h, h%p, r.end-h, state)) {
          continue;
        }
      }
      int zeros = 0;
      if(h > static_cast<unsigned>(2*p)) {
        while(zeros < 2*p && h > static_cast<unsigned>(2*p+zeros) && !w.path[h-1-zeros])
          ++zeros;
        Input::check(zeros != 2*p);
      }
      r.note(w, h);
      split_at = ~Word{0};
      release_ranges = false;
      if constexpr(Words <= 512) {
        if(prioritize(state)) {
          pass.selecting = true;
          ++w.priority.jobs;
          const auto first = w.stats.choices, probes = w.probes, trials = w.generated;
          const auto begin = Clock::now();
          const bool stop = walk<false>(h, zeros, w.bound.length != 0);
          w.priority.elapsed_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now()-begin).count();
          w.priority.choices += w.stats.choices-first;
          w.priority.probes += w.probes-probes;
          w.priority.trials += w.generated-trials;
          if(stop)
            return;
          pass.selecting = false;
          state.reset();
        }
      }
      if(r.options.frontier.can_share()) {
        if constexpr(Words > 512) {
          // Reuse the parent's image for cheap sibling trials.
          split_at = w.stats.choices + (unprobed_cut(h) && links.empty() ? 4096 : wide_trials<Words>);
        } else if(r.cut-h >= 8 && r.options.worker_count > 1) {
          split_at = w.stats.choices + handoff_interval;
        }
      }
      if(walk<false>(h, zeros, w.bound.length != 0))
        return;
      if(pass.consumed != pass.handled.size())
        throw std::logic_error("priority endpoint missing from chronological remainder");
      pass.handled.clear();
      pass.consumed = 0;
    }
    Input::check(in.pos == block.size());
  }
};

// The normal indexed executor is enough for short strides. For longer
// ones share disjoint subtrees while a round is running. A waiting worker
// wakes as soon as another finishes a block with siblings to distribute.
// The only shared mutable state here is the work list and its counters.
// No queue lock is held while extending paths or reporting progress.
struct BlockPool {
  std::deque<Block> pending;
  std::mutex lock;
  std::condition_variable ready;
  std::size_t next = 0, busy = 0, waiting = 0, peak = 0;
  bool closing = false;
  bool prefer_input = true;
  std::atomic<Word> donated = 0;

  template <class Row, class Execute>
  void worker(std::size_t tid, Queue& input, std::size_t blocks, Worker<Row>& w, Round<Row>& round,
              Clock::time_point deadline, Execute& execute) {
    std::unique_lock guard(lock);
    try {
      for(;;) {
        if(closing || round.stopped.load(std::memory_order_relaxed) ||
           (deadline != Clock::time_point::max() && Clock::now() >= deadline))
          break;
        if(pending.empty() && next == blocks) {
          if(!busy)
            break;
          if(++waiting == 1)
            round.idle.store(true, std::memory_order_relaxed);
          ready.wait(guard);
          if(--waiting == 0)
            round.idle.store(false, std::memory_order_relaxed);
          continue;
        }
        // Priority passes alternate old input and donated work in age
        // order, favoring the latter while there is a large backlog.
        // The ordinary schedule retains its depth-first handoff.
        Block item;
        const bool fair = round.options.frontier.pass != FrontierPass::Off;
        const auto high = handoff_backlog*round.options.worker_count;
        const bool borrowed = !pending.empty() &&
            (!fair || next == blocks || !prefer_input || pending.size() >= high);
        prefer_input = borrowed;
        if(borrowed) {
          if(fair) {
            item = std::move(pending.front());
            pending.pop_front();
            if(pending.size() == high/2)
              round.crowded.store(false, std::memory_order_relaxed);
          } else {
            item = std::move(pending.back());
            pending.pop_back();
          }
        }
        auto& block = borrowed ? item : input[next++];
        ++busy;
        guard.unlock();
        execute(block, tid);
        guard.lock();
        --busy;
        if(borrowed && !item.empty())
          pending.push_back(std::move(item));
        if(!w.donated.blocks.empty()) {
          donated.fetch_add(w.donated.count, std::memory_order_relaxed);
          for(auto& b : w.donated.blocks)
            pending.push_back(std::move(b));
          peak = std::max(peak, pending.size());
          if(fair && pending.size() >= high)
            round.crowded.store(true, std::memory_order_relaxed);
          w.donated.blocks.clear();
          w.donated.count = 0;
          RLIFE_FRONTIER_INTERRUPT("donation");
          if(waiting)
            ready.notify_all();
        }
      }
    } catch(...) {
      if(!guard.owns_lock())
        guard.lock();
      closing = true;
      ready.notify_all();
      throw;
    }
    closing = true;
    ready.notify_all();
  }
};

// Each block owns all its continuations. Earlier work can have
// reached the round goal already or yielded independent intermediate
// prefixes. A partition is allowed to contain any subset of the depths.
std::size_t population(const Queue& queue, std::size_t height, std::size_t end) {
  std::size_t total = 0;
  for(const auto& b : queue) {
    const auto words = FrontierStorage::words(b);
    Input::check(words >= 3 && b[0] >= height && b[0] < end && b[0]-height <= FrontierOptions::max_step &&
                 b[1] && b[1] <= words-2 && b[0] <= 8 * (words-2));
    total += b[1];
  }
  Input::check(std::is_sorted(queue.begin(), queue.end(), [](const Block& a, const Block& b) {
    return a[0] < b[0];
  }));
  return total;
}

template <unsigned Words, class Row>
std::vector<Row> search(Round<Row>& round, const RuleTable& rule, unsigned bits, Counts& total, Queue& queue, FrontierProgress& progress,
                        const std::function<void(const Counts&)>& checkpoint) {
  const auto& options = round.options;
  const auto& f = options.frontier;
  auto& extra = progress.probe;
  const auto& order = round.order;
  const auto start = 2U * order.p;
  const auto workers = options.worker_count;
#ifdef RLIFE_FRONTIER_TRIALS
  if(!(queue.empty() && f.until == start) &&
     (workers != 1 || queue.size() != 1 || queue.front().size() < 3 || queue.front()[0] != 1898 ||
     queue.front()[1] != 1 || f.until != 1922 || f.step != 24 || f.lookahead != 40 ||
     f.order != FrontierOrder::Chronological || progress.goal))
    throw std::runtime_error("trial log requires a single 1898..1922+40 job");
#endif
  const auto began = Clock::now();
  auto saved = began;
  auto join = LowerJoin::Standard;
  if(f.pairs == FrontierOptions::selective_pairs)
    join = LowerJoin::Selective;
  else if(f.pairs == FrontierOptions::delayed_pairs)
    join = LowerJoin::Delayed;
  else if(f.pairs == FrontierOptions::scaled_pairs ||
          (f.pairs == FrontierOptions::automatic && order.p == 8 && order.k == 3 && bits >= 9 && bits <= 10))
    join = LowerJoin::Scaled;
  ProjectedCycle<Words> cycle(order, rule, rows_edge(options), bits, options.return_by != 0, join);
  std::vector<Worker<Row>> work(workers);
  std::deque<Expansion<Words>> tasks;
  for(auto& w : work)
    tasks.emplace_back(round, cycle, w);
  // A loaded checkpoint can include the output of the current round.
  // Validate that part on its first use as well.
  const auto validate_until = queue.empty() || queue.back().empty() ? 0 : queue.back()[0];
  if(f.rebuild)
    round.rebuild_through = validate_until;
  if(queue.empty() || (Words > 512 && !queue.front().empty() && queue.front()[0] == start)) {
    std::vector<Row> path(start);
    if(!cycle.begin(path.data()+start, round.blank, round.end-start))
      return {};
    if(queue.empty()) {
      typename ProjectedCycle<Words>::State root;
      cycle.load(root, round.blank);
      Output<Row> seed;
      if constexpr(Words > 512) {
        // Keep the large common domains once. Small ranges of the
        // first variable can be assigned to different workers, paused
        // independently and split by the disk manager even at the root.
        const auto& xs = round.blank[0];
        std::vector<Row> range;
        root.lists[0] = &range;
        for(std::size_t pos = 0; pos < xs.size(); pos += 8) {
          range.assign(xs.begin()+pos, xs.begin()+std::min(pos+8, xs.size()));
          seed.template append<row_bits<Words>>(path.data(), start, root.lists, round.layout, 1);
        }
      } else {
        seed.template append<row_bits<Words>>(path.data(), start, root.lists, round.layout, 1);
      }
      queue.swap(seed.blocks);
      if(f.compressed) {
        FrontierStorage codec;
        for(auto& b : queue)
          codec.pack(b);
      }
    }
  }
  Input::check(!queue.front().empty());
  round.height = queue.front()[0];
  Input::check(round.height >= start && round.height < round.end);
  total.deepest = std::max(total.deepest, round.height);
  auto size = population(queue, round.height, round.end);
#if defined(RLIFE_VALLEY) || defined(RLIFE_FRONTIER_WINDOWS)
  if(std::getenv("RLIFE_FRONTIER_WINDOWS") || std::getenv("RLIFE_FRONTIER_LINEAGE")) {
    const bool histories = std::getenv("RLIFE_FRONTIER_LINEAGE");
    Lineage<Row> tree(order.p, order.tile);
    WindowStats<Row> stats(order.p, bits);
    Lists<Row> lists;
    Bound<Row> bound;
    std::vector<Row> path;
    Block restored;
    for(const auto& stored : queue) {
      if(FrontierStorage::packed(stored))
        FrontierStorage::unpack(stored, restored);
      const auto& block = FrontierStorage::packed(stored) ? restored : stored;
      Input in{block};
      path.resize(block[0]);
      for(Word i = 0; i < block[1]; ++i) {
        in.read<row_bits<Words>>(path.data(), path.size(), lists, bound, round.layout, round.values, true);
        if(histories)
          tree.observe(path.data(), path.size());
        else
          stats.observe(path.data(), path.size());
      }
      Input::check(in.pos == block.size());
    }
    if(histories)
      tree.report();
    else
      stats.report();
  }
#endif
  std::uint64_t max_size = size, max_bytes = 0, probes = 0, duplicates = 0, rejected = 0, capped = 0;
  std::size_t rounds = 0;
  for(const auto& block : queue)
    max_bytes += block.size() * sizeof(Word);
  auto payload = max_bytes;
  // A materialized child may contain only final output blocks. Older
  // checkpoints have at most two depths and imply the goal by the last.
  if(progress.goal == round.height)
    progress.goal = 0;
  if(!progress.goal && queue.back()[0] != round.height)
    progress.goal = queue.back()[0];
  if(progress.goal)
    Input::check(progress.goal > round.height && progress.goal <= round.end &&
                 progress.goal - round.height <= FrontierOptions::max_step && progress.goal >= queue.back()[0]);
  const auto base = total.choices;
  Word donations = 0;
  std::size_t pending_peak = 0;
  while(size && (!f.until || round.height < f.until) && !round.pause()) {
    const auto before = Clock::now();
    const auto h = round.height;
    round.validate = h <= validate_until;
    const bool partial = progress.goal != 0;
    std::size_t blocks = queue.size();
    std::uint64_t kept = 0, bytes = 0;
    if(partial) {
      while(blocks && queue[blocks-1][0] == progress.goal) {
        const auto& b = queue[--blocks];
        kept += b[1];
        bytes += b.size() * sizeof(Word);
      }
    }
    // Very early large jumps concentrate most work on a handful of
    // roots. Distribute their descendants before taking wider steps.
    unsigned step = h < start+2 ? 1U : h < start+order.p ? std::min(f.step, 4U) : f.step;
    // Clip the next new round. A partially expanded round already has
    // outputs at its saved goal and must converge at that same depth.
    if(f.until)
      step = std::min(step, static_cast<unsigned>(f.until - h));
    // Use the observed bytes per path to leave room for both queues,
    // worker buffers and allocation overhead under a soft memory cap.
    Word target = f.target;
    if(options.max_rss_bytes && payload) {
      const auto average = (payload+size-1) / size;
      target = std::clamp<Word>(options.max_rss_bytes / average / 6, 1, target);
    }
    if(f.lookahead != FrontierOptions::automatic) {
      extra = f.lookahead;
    } else if(!partial) {
      if(size > target)
        extra = std::min(FrontierOptions::max_probe, extra + (size > 4*target ? 8U : 4U));
      else if(size < target / 8)
        extra -= std::min(extra, 4U);
    }
    // A large early family on a single thread can cost most of a round.
    // Use short blocks until the work is well spread. Later, bound the
    // number of adjacent, potentially correlated paths sent to one worker.
    // The first path in each group is stored in full. As it grows,
    // amortize that cost across more descendants. Only increase the
    // block size for deep rounds with work sharing, where a costly
    // branch can be redistributed before the next round.
    const bool can_share = (Words > 512 || workers > 1) && f.can_share();
    const auto group_limit = step >= 8 && can_share && h >= 512 ? (h >= 1024 ? block_limit : 128U) :
                             step >= 8 || extra >= 12 ? 64U : block_limit;
    if constexpr(Words > 512)
      round.group = h == start ? 1 : 8;
    else
      round.group = h < start+2 ? 1 : std::clamp<std::size_t>((size-kept) / (32ULL * workers), 8, group_limit);
    round.cut = partial ? progress.goal : std::min(round.end, h + step);
    progress.goal = round.cut;
    round.horizon = std::min(round.end, round.cut + extra);
    const auto first = total.choices;
    std::uint64_t generated = 0, tried = 0, hits = 0;
    const auto input = size - kept;
    std::atomic<std::size_t> finished = 0;
    std::atomic<unsigned> report = 5;
    auto initial_blocks = blocks;
    const auto donated_before = donations;
    while(blocks) {
      const auto deadline = options.checkpoint_seconds ? saved + std::chrono::seconds(options.checkpoint_seconds)
                                                       : Clock::time_point::max();
      BlockPool pool;
      round.crowded.store(false, std::memory_order_relaxed);
      auto execute = [&](Block& block, std::size_t tid) {
        tasks[tid].run(block);
        if(options.phase_progress && block.empty()) {
          const auto done = finished.fetch_add(1, std::memory_order_relaxed) + 1;
          const auto seconds = std::chrono::duration<double>(Clock::now()-before).count();
          auto target = report.load(std::memory_order_relaxed);
          if(seconds >= target && report.compare_exchange_strong(target, static_cast<unsigned>(seconds)+5)) {
            std::lock_guard guard(round.lock);
            std::cout << "frontier processing depth=" << h << " to=" << round.cut << " blocks=" << done
                      << "/" << initial_blocks+pool.donated.load(std::memory_order_relaxed) << " seconds=" << seconds << " rss=" << getMaxRSS() << '\n' << std::flush;
          }
        }
      };
      const bool share = can_share && (Words > 512 || round.cut-h >= 8);
      auto run = [&](std::size_t i, std::size_t tid) {
        if(share)
          pool.worker(tid, queue, blocks, work[tid], round, deadline, execute);
        else if(!options.checkpoint_seconds || Clock::now() < deadline)
          execute(queue[i], tid);
      };
      if(workers == 1 && share) {
        run(0, 0);
      } else if(workers == 1 || (blocks == 1 && !share)) {
        for(std::size_t i = 0; i < blocks && !round.stopped; ++i)
          run(i, 0);
      } else {
        execute_indexed_tasks(share ? workers : blocks, workers, &run, [](void* ctx, std::size_t i, std::size_t tid) {
          (*static_cast<decltype(run)*>(ctx))(i, tid);
        });
      }
      const auto retired = std::erase_if(queue, [](const Block& b) { return b.empty(); });
      blocks -= retired;
      auto& pending = pool.pending;
      pending_peak = std::max(pending_peak, pool.peak);
      donations += pool.donated.load();
      initial_blocks += pool.donated.load();
      FrontierStorage codec;
      for(auto& w : work) {
        total.add(w.stats);
        w.stats = {};
        generated += w.generated;
        kept += w.out.count;
        tried += w.probes;
        hits += w.duplicates;
        rejected += w.rejected;
        capped += w.capped;
        w.generated = w.duplicates = w.probes = w.rejected = w.capped = 0;
        if(f.compressed && !w.out.blocks.empty() && w.out.blocks.back()[1] < round.group)
          codec.pack(w.out.blocks.back());
        for(auto& b : w.out.blocks) {
          bytes += b.size() * sizeof(Word);
          queue.push_back(std::move(b));
        }
        w.out.blocks.clear();
        w.out.count = 0;
        Input::check(w.donated.blocks.empty());
      }
      if(!pending.empty()) {
        queue.insert(queue.begin()+blocks, std::make_move_iterator(pending.begin()), std::make_move_iterator(pending.end()));
        blocks += pending.size();
        std::sort(queue.begin(), queue.begin()+blocks, [](const auto& a, const auto& b) { return a[0] < b[0]; });
      }
      if(!round.solution.empty())
        queue.clear();
      if(round.stopped)
        break;
      if(blocks && Clock::now() >= deadline) {
        checkpoint(total);
        saved = Clock::now();
      }
    }
    probes += tried;
    duplicates += hits;
    if(round.stopped)
      break;
    round.height = round.cut;
    progress.goal = 0;
    max_size = std::max(max_size, kept);
    max_bytes = std::max(max_bytes, bytes);
    payload = bytes;
    ++rounds;
    const auto now = Clock::now();
    if(options.phase_progress) {
      std::cout << "frontier depth=" << round.cut << " in=" << input << " generated=" << generated << " out=" << kept
                << " lookahead=" << extra << " probes=" << tried << " duplicates=" << hits << " choices=" << total.choices-first
                << " total=" << total.choices << " donated=" << donations-donated_before << " bytes=" << bytes << " rss=" << getMaxRSS()
                << " seconds=" << std::chrono::duration<double>(now-before).count()
                << " elapsed=" << std::chrono::duration<double>(now-began).count() << '\n' << std::flush;
    }
    size = kept;
    if(size && options.checkpoint_seconds && now - saved >= std::chrono::seconds(options.checkpoint_seconds) &&
       !round.pause()) {
      checkpoint(total);
      saved = Clock::now();
    }
  }
  if(!queue.empty() && options.max_rss_bytes && getMaxRSS() >= options.max_rss_bytes)
    total.stopped_rss = getMaxRSS();
  if(options.phase_timings) {
    Word reused = 0, skipped = 0, bands = 0, overflows = 0, empty = 0, paths = 0;
    Word rebuilt = 0, refuted = 0, removed = 0, rebuild_ns = 0, postponed = 0, ranges = 0, forwarded = 0;
    PassCounts priority;
    JoinCounts decisions;
    for(const auto& w : work) {
      decisions.immediate += w.decisions.immediate;
      decisions.delayed += w.decisions.delayed;
      decisions.skipped += w.decisions.skipped;
      priority.add(w.priority);
      postponed += w.postponed;
      ranges += w.ranges;
      forwarded += w.forwarded;
      rebuilt += w.rebuilt;
      refuted += w.refuted;
      removed += w.removed;
      rebuild_ns += w.rebuild_ns;
      reused += w.reused;
      skipped += w.skipped;
      bands += w.bands;
      overflows += w.overflows;
      empty += w.empty;
      paths += w.paths;
    }
    if(f.pairs == FrontierOptions::selective_pairs)
      std::cout << "frontier selector immediate=" << decisions.immediate << " delayed=" << decisions.delayed
                << " skipped=" << decisions.skipped << '\n';
    if(f.rebuild)
      std::cout << "frontier rebuild jobs=" << rebuilt << " refuted=" << refuted << " removed=" << removed
                << " rebuild_ns=" << rebuild_ns << '\n';
    if(f.pass != FrontierPass::Off)
      std::cout << "frontier priority jobs=" << priority.jobs << " priced=" << priority.priced
                << " scoring_ns=" << priority.scoring_ns << " elapsed_ns=" << priority.elapsed_ns
                << " turns=" << priority.turns
                << " choices=" << priority.choices << " probes=" << priority.probes
                << " trials=" << priority.trials << " hits=" << priority.hits
                << " cursors=" << priority.cursors << " retries=" << priority.retries << '\n';
    if(bands)
      std::cout << "frontier bands=" << bands << " overflow=" << overflows << " empty=" << empty
                << " paths=" << paths << '\n';
    const double seconds = std::chrono::duration<double>(Clock::now()-began).count();
    std::cout << "frontier rounds=" << rounds << " peak=" << max_size << " peak_bytes=" << max_bytes
              << " probes=" << probes << " rejected=" << rejected << " capped=" << capped
              << " duplicates=" << duplicates << " donated=" << donations << " pending_peak=" << pending_peak
              << " postponed=" << postponed << " ranges=" << ranges << " forwarded=" << forwarded << " reused=" << reused
              << " proved=" << skipped << " seconds=" << seconds
              << " Mchoices/s=" << (total.choices-base)*1e-6 / std::max(1e-9, seconds) << '\n';
  }
  return std::move(round.solution);
}
} // namespace

std::vector<WideRow> search_frontier(const Options& options, const Order& order, const RuleTable& rule, unsigned bits,
                                 std::size_t end, Counts& counts, Queue& queue, FrontierProgress& progress,
                                 const std::function<void(const Counts&)>& checkpoint, const FrontierRecord& record) {
  auto run = [&]<unsigned Words>() -> std::vector<WideRow> {
    Round<ProjectedRow<Words>> round(options, order, bits, end, record);
    auto path = search<Words>(round, rule, bits, counts, queue, progress, checkpoint);
    return {path.begin(), path.end()};
  };
  switch(bits) {
#define RLIFE_FRONTIER(B) case B: return run.template operator()<1U << (B-6)>()
    RLIFE_FRONTIER(7);
    RLIFE_FRONTIER(8);
    RLIFE_FRONTIER(9);
    RLIFE_FRONTIER(10);
    RLIFE_FRONTIER(11);
    RLIFE_FRONTIER(12);
    RLIFE_FRONTIER(13);
    RLIFE_FRONTIER(14);
    RLIFE_FRONTIER(15);
    RLIFE_FRONTIER(16);
    RLIFE_FRONTIER(17);
    RLIFE_FRONTIER(18);
    RLIFE_FRONTIER(19);
    RLIFE_FRONTIER(20);
#undef RLIFE_FRONTIER
    default: return run.template operator()<1>();
  }
}
} // namespace rlife::llsss::rows
