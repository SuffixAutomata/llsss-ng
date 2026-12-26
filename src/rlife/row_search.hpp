#pragma once

#include "deepest_prefix.hpp"
#include "row_support.hpp"
#include "wide_support.hpp"
#include "solver.hpp"

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <deque>
#include <mutex>
#include <type_traits>
#ifdef RLIFE_VALLEY
#include "valley.hpp"
#endif

namespace rlife::llsss::rows {

struct alignas(64) Counts {
#ifdef RLIFE_VALLEY
  Valley valley;
#endif
  std::size_t deepest = 0;
  std::uint64_t jobs = 0, choices = 0, kept = 0, loops = 0, joins = 0, deferred = 0;
  std::uint64_t reordered = 0, phase_trials = 0;
  std::uint64_t skipped = 0, samples = 0, replays = 0;
  std::uint64_t stopped_rss = 0;
  void add(const Counts& other) {
    deepest = std::max(deepest, other.deepest);
    jobs += other.jobs;
    choices += other.choices;
    kept += other.kept;
    reordered += other.reordered;
    phase_trials += other.phase_trials;
    loops += other.loops;
    joins += other.joins;
    deferred += other.deferred;
    skipped += other.skipped;
    samples += other.samples;
    replays += other.replays;
    stopped_rss = std::max(stopped_rss, other.stopped_rss);
  }
};

inline EdgeMode rows_edge(const Options& options) {
  return options.gutter ? gutter_edge : options.left_edge;
}

// found receives each new deepest prefix and is serialized. Workers call
// the optional poll at their periodic stop checks, without a lock.
template <class... Args> struct RecordHook {
  std::function<void(Args...)> found;
  std::function<void()> poll;
  explicit operator bool() const { return static_cast<bool>(found); }
  void operator()(Args... args) const { found(args...); }
};
using RecordCallback = RecordHook<const Row*, std::size_t>;
using FrontierRecord = RecordHook<const std::vector<WideRow>&>;

std::vector<WideRow> search_frontier(const Options& options, const Order& order, const RuleTable& rule, unsigned bits,
                                 std::size_t end, Counts& counts, std::vector<std::vector<Word>>& queue, FrontierProgress& progress,
                                 const std::function<void(const Counts&)>& checkpoint, const FrontierRecord& record);

struct LatticeOrder;
std::vector<Row> search_lattice(const Options& options, const LatticeOrder& order, const RuleTable& rule, std::size_t end,
                                Counts& counts, std::vector<std::vector<Word>>* queue, const std::function<void(const Counts&)>& checkpoint,
                                const RecordCallback& record);

// How much chronological expansion does an attempt to close the strip
// actually save? Time occasional trials on the same subtree. If a trial
// proves absence, expand that subtree for at most 64 choices to estimate
// the work it saved. A deferred trial saves nothing. Each worker learns
// separately, without synchronizing or reading a clock on the hot path.
class EndingSchedule {
  using Clock = std::chrono::steady_clock;
  using Tick = Clock::time_point;
  struct Bin {
    std::uint64_t spent = 0, saved = 0;
    unsigned pause = 0, stride = 12, samples = 0;
    bool use = false;
  };
  std::array<Bin, Order::max_period * SeedPlans::layers> bins_{};
  Bin* sample_ = nullptr;
  Tick start_;
  std::uint64_t cost_ = 0, first_ = 0;
  std::size_t replay_ = 0;

  static std::uint64_t elapsed(Tick a, Tick b) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(b - a).count();
  }

  void record(std::uint64_t expansion) {
    auto& b = *sample_;
    b.spent += cost_;
    // Limit the influence of an exceptionally deep subtree or preemption.
    b.saved += std::min(expansion, 40 * cost_);
    if(++b.samples % 16 == 0) {
      b.use = b.spent * 10 < b.saved * (b.use ? 11 : 9);
      b.stride = std::min(2048U, 2 * b.stride);
      if(b.samples % 128 == 0) {
        b.spent /= 2;
        b.saved /= 2;
      }
    }
    sample_ = nullptr;
    replay_ = 0;
  }

public:
  explicit EndingSchedule(int p) {
    for(int free = 0; free < 2 * p; ++free)
      bins_[free].use = true;
  }

  bool try_join(unsigned free, unsigned period, Counts& counts) {
    // At less than one period the closing phase is completely known.
    // In particular, the zero-gap check is mandatory.
    if(free < period)
      return true;
    auto& b = bins_[free];
    if(!sample_) {
      if(!b.pause) {
        b.pause = b.stride;
        sample_ = &b;
        ++counts.samples;
        start_ = Clock::now();
        return true;
      }
      --b.pause;
    }
    if(!b.use)
      ++counts.skipped;
    return b.use;
  }

  Answer measured(Answer answer, std::size_t h, Counts& counts) {
    if(!sample_ || replay_)
      return answer;
    const auto now = Clock::now();
    cost_ = elapsed(start_, now);
    if(answer != Answer::No) {
      record(0);
      return answer;
    }
    start_ = now;
    replay_ = h;
    first_ = counts.choices;
    ++counts.replays;
    return Answer::Defer;
  }

  std::size_t replay_root() const { return replay_; }
  bool replaying() const { return replay_ != 0; }
  bool stop_replay(std::uint64_t choices) const { return replay_ && choices - first_ >= 64; }
  void leave(std::size_t h) {
    if(replay_ == h)
      record(elapsed(start_, Clock::now()));
  }
};

// Only the live DFS path and donated subtrees need to be stored. Remainders
// at the root of a donated subtree are disjoint from the donor's work.
template <class Cycle, class Layout = Order> class Search {
  static constexpr bool classic = std::is_same_v<Layout, Order>;
  // Above 15 bits rows need 32 bits and a choice can cost far more. Poll
  // and share work more often, and leave long lists out of stored jobs.
  static constexpr bool wide = Cycle::words > 512;
  static constexpr std::uint64_t poll_every = wide ? 256 : 16384, report_every = wide ? 1U << 16 : 1U << 20;
  static constexpr std::size_t stored_list = 1024;
  using Row = ProjectedRow<Cycle::words>;
  static constexpr Row invalid = std::numeric_limits<Row>::max();
  using RecordCallback = RecordHook<const Row*, std::size_t>;
  struct NoSeeds {
    NoSeeds(const Layout&, std::size_t) {}
  };

  struct Frame {
    typename Cycle::State state;
    int zeros;
    std::size_t bucket, previous;
  };
  struct Job {
    std::vector<Row> prefix;
    typename Cycle::Payload data;
    int zeros;
    int offset = 2; // 2 chooses a fresh order, -1 fills a gap
    Row later = 0;
  };

  const Layout& order_;
  const Options& options_;
  const Cycle cycle_;
  const std::conditional_t<classic, SeedPlans, NoSeeds> plans_;
  const int p_, workers_;
  // A diagonal separator spans four physical rows and can be cut
  // only at equal parity. Orthogonal separators span two rows.
  int stride() const {
    if constexpr(classic)
      return p_;
    else
      return order_.stride;
  }
  // The caller already knows h is a multiple of p.
  bool same_parity(std::size_t h) const { return classic || h % stride() == 0; }
  const std::size_t end_; // first forced blank, or SIZE_MAX
  std::vector<Row> mirror_;

  std::mutex mutex_;
  std::condition_variable changed_;
  std::vector<Job> pending_;
  std::size_t busy_ = 0;
  std::atomic<bool> stop_ = false, need_work_ = false;
  std::vector<Counts> counts_;
  std::vector<Row> solution_;
  using Clock = std::chrono::steady_clock;
  const Clock::time_point started_ = Clock::now();
  Clock::time_point last_report_ = started_;
  std::uint64_t reported_choices_ = 0, last_choices_ = 0;
  std::size_t reported_deepest_ = 0;
  Clock::time_point reported_deepest_at_ = started_;
  RecordCallback record_;
  std::size_t record_depth_ = 0;

  void note_depth(Counts& counts, const Row* path, std::size_t depth) {
    if(depth <= counts.deepest)
      return;
    counts.deepest = depth;
    if(!record_)
      return;
    // Only worker-local records contend with progress reporting. Serialize
    // the rare writes so each RLE stays together, including on stdout.
    std::lock_guard lock(mutex_);
    if(depth > record_depth_) {
      record_depth_ = depth;
      record_(path, depth);
    }
  }

  // The durable queue contains value data only. Rebuild pointers, memo
  // tables and cycle detection from the job on the receiving worker.
  using Packed = std::vector<Word>;
  std::vector<Packed>* saved_ = nullptr;
  std::atomic<bool> pausing_ = false;
  std::chrono::steady_clock::time_point deadline_;
  const unsigned values_;
  static constexpr bool projected = requires(typename Cycle::State s) { s.position; };
  static constexpr Word format = classic ? projected : 2;

  Packed pack(const Job& job) const {
    Packed out{Cycle::words, format, static_cast<Word>(job.offset + 1), job.later,
               static_cast<Word>(job.zeros), job.prefix.size()};
    if constexpr(classic) {
      out.insert(out.end(), job.prefix.begin(), job.prefix.end());
    } else {
      // A deep branch can leave thousands of prefixes at a pause.
      // Format 2 stores whole row codes packed into each 64-bit word.
      const auto per = 64U / order_.bits;
      out.reserve(out.size() + (job.prefix.size() + per - 1) / per + p_ * Cycle::words);
      for(std::size_t i = 0; i < job.prefix.size(); i += per) {
        Word group = 0;
        for(unsigned j = 0; j < per && i + j < job.prefix.size(); ++j)
          group |= Word{job.prefix[i + j]} << (j * order_.bits);
        out.push_back(group);
      }
    }
    for(int i = 0; i < p_; ++i) {
      if constexpr(projected) {
        const auto& list = job.data[i];
        out.push_back(list.size());
        out.insert(out.end(), list.begin(), list.end());
      } else {
        for(auto v : job.data.ring[i].bits)
          out.push_back(v);
        if constexpr(classic) {
          out.push_back(job.data.incoming[i].size());
          for(const auto& pair : job.data.incoming[i]) {
            out.push_back(pair.row);
            for(auto v : pair.below.bits)
              out.push_back(v);
          }
        }
      }
    }
    return out;
  }

  Job unpack(const Packed& in) const {
    std::size_t pos = 0;
    auto check = [](bool ok) {
      if(!ok)
        throw std::runtime_error("invalid or incompatible row checkpoint job");
    };
    auto read = [&]() {
      check(pos < in.size());
      return in[pos++];
    };
    auto row = [&]() {
      const auto value = read();
      check(value < values_);
      return static_cast<Row>(value);
    };
    Job job{};
    check(read() == Cycle::words && read() == format);
    const auto order = read();
    check(order <= 3 && (projected || order == 1 || order == 3));
    job.offset = static_cast<int>(order) - 1;
    job.later = row();
    const auto zeros = read(), h = read();
    check(zeros < 2U * stride() && h >= 2U * stride() && h < end_);
    check(job.offset != -1 || h % p_ != 0);
    job.zeros = static_cast<int>(zeros);
    if constexpr(classic) {
      check(h <= in.size() - pos);
      job.prefix.resize(h);
      for(auto& v : job.prefix)
        v = row();
    } else {
      const auto per = 64U / order_.bits;
      check(1 + (h - 1) / per + p_ * Cycle::words == in.size() - pos);
      job.prefix.resize(h);
      for(std::size_t i = 0; i < h; i += per) {
        auto group = read();
        for(unsigned j = 0; j < per && i + j < h; ++j) {
          job.prefix[i + j] = group & (values_ - 1);
          group >>= order_.bits;
        }
        check(!group);
      }
    }
    for(int i = 0; i < p_; ++i) {
      if constexpr(projected) {
        const auto n = read();
        check(n <= values_);
        job.data[i].resize(n);
        for(auto& v : job.data[i])
          v = row();
      } else {
        for(auto& v : job.data.ring[i].bits)
          v = read();
        if constexpr(classic) {
          const auto n = read();
          check(n <= values_);
          job.data.incoming[i].resize(n);
          for(auto& pair : job.data.incoming[i]) {
            pair.row = row();
            for(auto& v : pair.below.bits)
              v = read();
          }
        } else {
          const auto j = (i + p_ - h % p_) % p_;
          const auto side = order_.side(h + j);
          unsigned limit = 1U << (order_.live_bits[side] + order_.paired);
          for(auto word : job.data.ring[i].bits) {
            if(limit < 64)
              check(!(word >> limit));
            limit = limit < 64 ? 0 : limit - 64;
          }
        }
      }
    }
    check(pos == in.size());
    return job;
  }

  std::size_t queued() const { return pending_.size() + (saved_ ? saved_->size() : 0); }

  void progress(std::size_t h, std::size_t deepest) {
    std::lock_guard lock(mutex_);
    reported_choices_ += report_every;
    const auto now = Clock::now();
    if(deepest > reported_deepest_) {
      reported_deepest_ = deepest;
      reported_deepest_at_ = now;
    }
    if(now - last_report_ >= std::chrono::seconds(10)) {
      const auto seconds = std::chrono::duration<double>(now - last_report_).count();
      const auto elapsed = std::chrono::duration<double>(now - started_).count();
      const auto deepest_at = std::chrono::duration<double>(reported_deepest_at_ - started_).count();
      // Each worker reports in batches. Only the final counters include
      // the last incomplete batch on every worker.
      const auto rate = (reported_choices_ - last_choices_) / (seconds * 1e6);
      std::cout << "row cycles: at least " << reported_choices_ << " choices, " << queued()
                << " queued subtrees, current worker at prefix " << h
                << ", deepest reported " << reported_deepest_ << " (at " << hms(deepest_at) << "), " << rate
                << " M choices/s, elapsed " << hms(elapsed) << '\n' << std::flush;
      last_report_ = now;
      last_choices_ = reported_choices_;
    }
  }

  void stop(const Row* prefix = nullptr, std::size_t h = 0) {
    std::lock_guard lock(mutex_);
    if(!stop_ && prefix)
      solution_.assign(prefix, prefix + h);
    stop_ = true;
    changed_.notify_all();
  }

  bool take(Job& job, bool finished) {
    std::unique_lock lock(mutex_);
    if(finished)
      --busy_;
    changed_.wait(lock, [&] { return stop_ || pausing_ || queued() || !busy_; });
    if(stop_ || pausing_ || !queued()) {
      changed_.notify_all();
      return false;
    }
    ++busy_;
    if(!pending_.empty()) {
      job = std::move(pending_.back());
      pending_.pop_back();
    } else {
      job = unpack(saved_->back());
      saved_->pop_back();
    }
    need_work_.store(workers_ > 1 && queued() < static_cast<unsigned>(workers_), std::memory_order_relaxed);
    return true;
  }

  // The receiver rebuilds omitted lists from the last 2p rows. The list of
  // untried values always stays. At the initial cut every list does.
  typename Cycle::Payload release(typename Cycle::State& state, std::size_t h) const {
    auto data = cycle_.release(state, h % p_);
    if constexpr(wide)
      if(state.offset >= 0 && h > static_cast<unsigned>(2 * p_))
        for(int i = 0; i < p_; ++i)
          if(data[i].size() > stored_list && i != static_cast<int>(h % p_) + state.offset)
            typename Cycle::Payload::value_type{}.swap(data[i]);
    return data;
  }

  void donate(const Row* path, std::size_t h, Frame& frame) {
    std::lock_guard lock(mutex_);
    if(stop_ || !need_work_)
      return;
    pending_.push_back({{path, path + h}, release(frame.state, h), frame.zeros});
    need_work_.store(queued() < static_cast<unsigned>(2 * workers_), std::memory_order_relaxed);
    changed_.notify_one();
  }

  struct Stack {
    std::vector<Row> path;
    // Both cycles can refer to lists owned by a live ancestor.
    std::deque<Frame> frames;
    std::array<std::size_t, 512> heads{};
    std::array<WideSupport, (wide ? Order::max_period : 0)> support;

    void ensure(std::size_t h) {
      if(h >= frames.size()) {
        frames.resize(std::max<std::size_t>(256, h * 2));
        path.resize(frames.size());
      }
    }

    // Test at aligned cuts only. Deleting a repeated two-stride
    // separator preserves every crossing equation, the first active
    // tile, and any upper bound on length. Hash matches alone never cut.
    bool enter(std::size_t h, int stride) {
      std::uint64_t hash = 0;
      const auto* start = path.data() + h - 2 * stride;
      for(int i = 0; i < 2 * stride; ++i)
        hash = (hash ^ start[i]) * 0x9e3779b97f4a7c15ULL;
      const auto key = hash >> 55;
      auto& head = heads[key];
      for(auto k = head; k; k = frames[k].previous)
        if(std::equal(start, start + 2 * stride, path.data() + k - 2 * stride))
          return false;
      frames[h].bucket = key;
      frames[h].previous = head;
      head = h;
      return true;
    }

    void leave(std::size_t h) { heads[frames[h].bucket] = frames[h].previous; }
  };

  void suspend(Stack& stack, std::size_t initial, std::size_t h, Row x, std::size_t replay) {
    pausing_ = true;
    changed_.notify_all();
    // take() consumed x, but we have not explored it. A sampled replay
    // is already proved empty, so only its ancestors still own work.
    if constexpr(projected)
      --stack.frames[h].state.position;
    else
      stack.frames[h].state.ring[h % p_].set(x);
    for(auto k = initial; k < (replay ? replay : h + 1); ++k) {
      auto& frame = stack.frames[k];
      if(!cycle_.pending(frame.state, k % p_))
        continue;
      Job job{{stack.path.begin(), stack.path.begin() + k}, release(frame.state, k),
              frame.zeros, frame.state.offset};
      // At an inverted pair the prefix has a hole at k-1 and the
      // already selected value at k must survive backtracking.
      if(job.offset < 0) {
        job.prefix.back() = 0;
        job.later = stack.path[k];
      }
      auto data = pack(job);
      std::lock_guard lock(mutex_);
      saved_->push_back(std::move(data));
    }
  }

  void explore(Stack& stack, const Job& job, Counts& counts, EndingSchedule& schedule) {
    ++counts.jobs;
    const auto initial = job.prefix.size();
    stack.ensure(initial + 1);
    auto& path = stack.path;
    auto& frames = stack.frames;
    std::copy(job.prefix.begin(), job.prefix.end(), path.begin());
    stack.heads.fill(0);
    for(std::size_t h = 3 * stride(); h <= initial; h += stride())
      if(!stack.enter(h, stride()))
        throw std::logic_error("job contains a redundant separator");
    cycle_.load(frames[initial].state, job.data);
    if constexpr(wide)
      if(job.offset >= 0 && initial > static_cast<unsigned>(2 * p_) &&
         !cycle_.restore(path.data() + initial, initial % p_, end_ - initial, frames[initial].state))
        return;
    frames[initial].zeros = job.zeros;
    if(!classic || job.offset == 2)
      cycle_.prioritize(frames[initial].state, initial % p_, initial, end_ - initial, job.zeros);
    else if constexpr(projected) {
      frames[initial].state.offset = job.offset;
      if(job.offset < 0)
        path[initial] = job.later;
    }
    // A resumed inverted pair has an unassigned row at initial - 1.
    note_depth(counts, path.data(), initial - (job.offset < 0));
    std::size_t h = initial;
    unsigned until_split = 1;
    while(!stop_.load(std::memory_order_relaxed)) {
      stack.ensure(h + 1);
      auto& here = frames[h];
      const int root = h % p_;
      // A capped replay can unwind only the subtree already proved
      // empty. Its root was selected and removed from its parent's list.
      const Row x = schedule.stop_replay(counts.choices) ? invalid : cycle_.take(here.state, root);
      if(x == invalid) {
        if(h == initial)
          return;
        if(!root && same_parity(h))
          stack.leave(h);
        schedule.leave(h);
        --h;
        continue;
      }
      if(!x && h + 1 == static_cast<std::size_t>(2 * stride() + order_.tile) && here.zeros + 1 == order_.tile)
        continue;
      // With two background edges, whole-strip reflection preserves
      // the rule, the first activity and the return condition. Choose
      // one orientation at the first asymmetric row in the first p
      // rows. A tied prefix may continue in either orientation.
      if(classic && h < static_cast<unsigned>(3 * p_) && !mirror_.empty() && mirror_[x] < x &&
         std::all_of(path.begin() + 2 * p_, path.begin() + h, [&](Row v) { return v == mirror_[v]; }))
        continue;
      if constexpr(!classic) {
        if(h < static_cast<unsigned>(3 * stride())) {
          path[h] = x;
          if(!order_.canonical(path.data() + 2 * stride(), h + 1 - 2 * stride()))
            continue;
        }
      }
      if((++counts.choices & (poll_every - 1)) == 1) {
        const auto peak = options_.max_rss_bytes ? getMaxRSS() : 0;
        if(pausing_ || checkpoint_interrupt_requested() || (peak && peak >= options_.max_rss_bytes) ||
           (options_.checkpoint_seconds && Clock::now() >= deadline_)) {
          if(peak && peak >= options_.max_rss_bytes)
            counts.stopped_rss = peak;
          if(saved_) {
            --counts.choices;
            suspend(stack, initial, h, x, schedule.replay_root());
          } else {
            stop();
          }
          return;
        }
        if constexpr(requires { cycle_.pause_requested(); }) {
          // Optional for unbounded chronological runs. The current
          // choice has been taken but not tried. Each ancestor owns
          // just its untried suffix, unless donated to another job.
          // Drain queued jobs in the same way until no worker is busy.
          if((counts.choices - 1) % (1U << 18) == 0 && cycle_.pause_requested()) {
            --counts.choices;
            for(auto k = initial; k < h; ++k)
              if(cycle_.pending(frames[k].state, k % p_))
                cycle_.save(path.data(), k, cycle_.take(frames[k].state, k % p_));
            cycle_.save(path.data(), h, x);
            return;
          }
        }
        if(options_.phase_progress && counts.choices > 1 && (counts.choices - 1) % report_every == 0)
          progress(h, counts.deepest);
        if(record_.poll)
          record_.poll();
      }

      if(workers_ > 1 && !--until_split) {
        // Prefer large subtrees near the root. A donation contains
        // only the as yet untried siblings of the selected branch.
        const bool hungry = need_work_.load(std::memory_order_relaxed);
        until_split = wide ? (hungry ? 1 : 16) : (hungry ? 64 : 1024);
        if(hungry && !schedule.replaying()) {
          for(auto k = initial; k <= h; ++k) {
            // A job needs a contiguous prefix. During a swap we can
            // still donate siblings of the pair or of an earlier row.
            if(frames[k].state.offset >= 0 && cycle_.pending(frames[k].state, k % p_)) {
              donate(path.data(), k, frames[k]);
              break;
            }
          }
        }
      }

      auto& child = frames[h + 1];
#ifdef RLIFE_VALLEY
      const auto depth = h+1-2*p_;
      counts.valley.attempt(depth);
#endif
      if constexpr(wide) {
        if(!cycle_.extend(path.data() + h, root, end_ - h, here.state, child.state, x, nullptr, 0, stack.support.data()))
          continue;
      } else if(!cycle_.extend(path.data() + h, root, end_ - h, here.state, child.state, x)) {
        continue;
      }
      ++counts.kept;
#ifdef RLIFE_VALLEY
      ++counts.valley.levels[depth].kept;
      counts.valley.levels[depth].gap += child.state.offset < 0;
#endif
      if(child.state.offset < 0) {
        // The later row was written at h+1. Only after filling h
        // can we check for a return or enter a repeated window.
        ++counts.reordered;
        child.zeros = here.zeros;
        ++h;
        continue;
      }
      note_depth(counts, path.data(), h + 1);
      if(here.state.offset < 0)
        child.zeros = path[h] ? 0 : (x ? 1 : here.zeros + 2);
      else
        child.zeros = x ? 0 : here.zeros + 1;
      if(child.zeros == 2 * stride()) {
        stop(path.data(), h + 1);
        return;
      }

      const auto free = end_ - (h + 1);
      if constexpr(!classic) {
        // The lattice cycle verifies the complete forced blank tail
        // on the last free choice.
        if(free == 0) {
          stop(path.data(), h + 1);
          return;
        }
        if(free < static_cast<unsigned>(2 * p_) && h + 1 >= static_cast<unsigned>(2 * stride() + order_.tile)) {
          std::array<Row, 2 * Layout::max_period> tail;
          const auto outcome = cycle_.finish(path.data() + h + 1, h + 1, free, child.state, tail.data());
          if(outcome == Answer::Yes) {
            stack.ensure(end_);
            std::copy_n(tail.data(), free, path.data() + h + 1);
            stop(path.data(), end_);
            return;
          }
          if(outcome == Answer::No) {
            ++counts.joins;
            continue;
          }
          ++counts.deferred;
        }
      } else if(free < static_cast<unsigned>(SeedPlans::layers * p_) && h + 1 >= static_cast<unsigned>(2 * p_ + order_.tile) &&
         schedule.try_join(static_cast<unsigned>(free), p_, counts)) {
        const auto& domains = cycle_.domains(child.state);
        Ending<Cycle> end(order_, cycle_.table, domains, (root + 1) % p_, static_cast<int>(free), 96, plans_);
        const auto verdict = end.solve(path.data() + h + 1);
        counts.joins += verdict == Answer::No;
        counts.deferred += verdict == Answer::Defer;
        switch(schedule.measured(verdict, h + 1, counts)) {
          case Answer::Yes:
            stack.ensure(end_);
            std::copy_n(end.result(), free, path.data() + h + 1);
            stop(path.data(), end_);
            return;
          case Answer::No:
            continue;
          case Answer::Defer:
            break;
        }
      }

      if(root + 1 == p_ && same_parity(h + 1) && !stack.enter(h + 1, stride())) {
        schedule.leave(h + 1);
        ++counts.loops;
        continue;
      }
      ++h;
#ifdef RLIFE_VALLEY
      if constexpr(classic && projected)
        counts.valley.observe(depth, path.data()+h, p_, child.state);
#endif
      cycle_.prioritize(child.state, h % p_, h, free, child.zeros);
    }
  }

  void worker(std::size_t index) {
    try {
      Job job;
      Stack stack;
      EndingSchedule schedule(p_);
      bool finished = false;
      while(take(job, finished)) {
        explore(stack, job, counts_[index], schedule);
        finished = true;
      }
    } catch(...) {
      stop();
      throw;
    }
  }

  // A short bounded lattice can be decided by trying one complete
  // physical phase. Disjoint batches share the read-only transfer
  // tables. Assignment zero is the permanently empty background.
  bool try_phase(Counts& counts) {
    const auto free = end_ - 2 * stride();
    const auto plan = order_.seed(free);
    if(!plan)
      return false;
    counts.deepest = 2 * stride();
    const unsigned size = 1U << plan->cells;
    constexpr unsigned batch = 4096;
    if(workers_ == 1 || size <= batch) {
      cycle_.initial_ending(free, plan->offset, 1, size, solution_, counts.phase_trials);
    } else {
      auto run = [&](unsigned task, std::size_t worker) {
        if(stop_.load(std::memory_order_relaxed))
          return;
        std::vector<Row> path;
        cycle_.initial_ending(free, plan->offset, std::max(1U, task * batch), (task + 1) * batch,
                              path, counts_[worker].phase_trials);
        if(!path.empty())
          stop(path.data(), path.size());
      };
      const auto tasks = size / batch;
      execute_indexed_tasks(tasks, std::min<int>(workers_, tasks), &run,
                            [](void* ctx, std::size_t task, std::size_t worker) {
                              (*static_cast<decltype(run)*>(ctx))(task, worker);
                            });
      for(const auto& c : counts_)
        counts.phase_trials += c.phase_trials;
    }
    return true;
  }

public:
  template <class... CycleArgs>
  Search(const Options& options, const Layout& order, const RuleTable& rule, unsigned bits, std::size_t end, CycleArgs... args)
    : order_(order), options_(options), cycle_(order, rule, rows_edge(options), bits, options.return_by != 0, args...),
      plans_(order, end), p_(order.p),
      workers_(options.worker_count), end_(end), counts_(workers_), values_(1U << bits) {
    if(classic && options.left_edge == EdgeMode::Background) {
      mirror_.resize(1U << bits);
      for(unsigned x = 1; x < mirror_.size(); ++x)
        mirror_[x] = (mirror_[x >> 1] >> 1) | ((x & 1U) << (bits - 1));
    }
  }

  std::vector<Row> run(Counts& counts, std::vector<Packed>* saved = nullptr,
                       const std::function<void(const Counts&)>& checkpoint = {}, const RecordCallback& record = {}) {
    record_ = record;
    record_depth_ = 2 * stride();
    saved_ = saved;
    reported_choices_ = last_choices_ = counts.choices;
    reported_deepest_ = counts.deepest;
    if(!queued()) {
      if constexpr(!classic)
        if(try_phase(counts))
          return std::move(solution_);
      Job first{};
      first.prefix.resize(2 * stride());
      if(!cycle_.begin(first.prefix.data() + 2 * stride(), first.data, end_ - 2 * stride()))
        return {};
      pending_.push_back(std::move(first));
      if constexpr(requires { cycle_.restore(pending_); })
        cycle_.restore(pending_);
    }
    do {
#ifdef RLIFE_VALLEY
      const auto baseline = counts.choices;
      const auto env = std::getenv("RLIFE_VALLEY_INTERVAL");
      if(!classic || !projected || options_.return_by || order_.tile != 1 || !env || !std::stoull(env))
        throw std::invalid_argument("valley build requires open coprime projected rows and RLIFE_VALLEY_INTERVAL");
      for(int i = 0; i < workers_; ++i)
        counts_[i].valley.start(baseline, i, std::stoull(env));
#endif
      deadline_ = Clock::now() + std::chrono::seconds(options_.checkpoint_seconds);
      pausing_ = false;
      if(workers_ == 1)
        worker(0);
      else
        execute_indexed_tasks(workers_, workers_, this, [](void* ctx, std::size_t, std::size_t index) {
          static_cast<Search*>(ctx)->worker(index);
        });
      for(auto& c : counts_)
        counts.add(c);
#ifdef RLIFE_VALLEY
      Valley::publish(counts_, options_.savedir, baseline, counts.choices);
#endif
      for(auto& c : counts_) {
        c = {};
      }
      if(!pausing_ || stop_)
        break;
      for(const auto& job : pending_)
        saved_->push_back(pack(job));
      pending_.clear();
      if(checkpoint_interrupt_requested() || counts.stopped_rss || !queued())
        break;
      checkpoint(counts);
      reported_choices_ = counts.choices;
      if(counts.deepest > reported_deepest_) {
        reported_deepest_ = counts.deepest;
        reported_deepest_at_ = Clock::now();
      }
    } while(queued() && !checkpoint_interrupt_requested());
    return std::move(solution_);
  }
};
} // namespace rlife::llsss::rows
