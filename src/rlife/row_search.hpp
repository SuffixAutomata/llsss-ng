#pragma once

#include "row_support.hpp"
#include "solver.hpp"

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <deque>
#include <mutex>

namespace rlife::llsss::rows {

struct alignas(64) Counts {
  std::size_t deepest = 0;
  std::uint64_t jobs = 0, choices = 0, kept = 0, loops = 0, joins = 0, deferred = 0;
  std::uint64_t reordered = 0;
  std::uint64_t skipped = 0, samples = 0, replays = 0;
  std::uint64_t stopped_rss = 0;
  void add(const Counts& other) {
    deepest = std::max(deepest, other.deepest);
    jobs += other.jobs;
    choices += other.choices;
    kept += other.kept;
    reordered += other.reordered;
    loops += other.loops;
    joins += other.joins;
    deferred += other.deferred;
    skipped += other.skipped;
    samples += other.samples;
    replays += other.replays;
    stopped_rss = std::max(stopped_rss, other.stopped_rss);
  }
};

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

  bool replaying() const { return replay_ != 0; }
  bool stop_replay(std::uint64_t choices) const { return replay_ && choices - first_ >= 64; }
  void leave(std::size_t h) {
    if(replay_ == h)
      record(elapsed(start_, Clock::now()));
  }
};

// Only the live DFS path and donated subtrees need to be stored. Remainders
// at the root of a donated subtree are disjoint from the donor's work.
template <class Cycle> class Search {
  struct Frame {
    typename Cycle::State state;
    int zeros;
    std::size_t bucket, previous;
  };
  struct Job {
    std::vector<Row> prefix;
    typename Cycle::Payload data;
    int zeros;
  };

  const Order& order_;
  const Options& options_;
  const Cycle cycle_;
  const SeedPlans plans_;
  const int p_, workers_;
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

  void progress(std::size_t h, std::size_t deepest) {
    std::lock_guard lock(mutex_);
    reported_choices_ += 1U << 20;
    reported_deepest_ = std::max(reported_deepest_, deepest);
    const auto now = Clock::now();
    if(now - last_report_ >= std::chrono::seconds(10)) {
      const auto seconds = std::chrono::duration<double>(now - last_report_).count();
      const auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(now - started_).count();
      // Each worker reports in batches. Only the final counters include
      // the last incomplete batch on every worker.
      const auto rate = (reported_choices_ - last_choices_) / (seconds * 1e6);
      std::cout << "row cycles: at least " << reported_choices_ << " choices, " << pending_.size()
                << " queued subtrees, current worker at prefix " << h
                << ", deepest reported " << reported_deepest_ << ", " << rate
                << " M choices/s, " << elapsed << " s elapsed\n" << std::flush;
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
    changed_.wait(lock, [&] { return stop_ || !pending_.empty() || !busy_; });
    if(stop_ || pending_.empty()) {
      changed_.notify_all();
      return false;
    }
    ++busy_;
    job = std::move(pending_.back());
    pending_.pop_back();
    need_work_.store(workers_ > 1 && pending_.size() < static_cast<unsigned>(workers_), std::memory_order_relaxed);
    return true;
  }

  void donate(const Row* path, std::size_t h, Frame& frame) {
    std::lock_guard lock(mutex_);
    if(stop_ || !need_work_)
      return;
    pending_.push_back({{path, path + h}, cycle_.release(frame.state, h % p_), frame.zeros});
    need_work_.store(pending_.size() < static_cast<unsigned>(2 * workers_), std::memory_order_relaxed);
    changed_.notify_one();
  }

  struct Stack {
    std::vector<Row> path;
    // Both cycles can refer to lists owned by a live ancestor.
    std::deque<Frame> frames;
    std::array<std::size_t, 512> heads{};

    void ensure(std::size_t h) {
      if(h >= frames.size()) {
        frames.resize(std::max<std::size_t>(256, h * 2));
        path.resize(frames.size());
      }
    }

    // Test at complete periods only. Deleting a repeated 2p-row
    // separator preserves every crossing equation, the first active
    // tile, and any upper bound on length. Hash matches alone never cut.
    bool enter(std::size_t h, int p) {
      std::uint64_t hash = 0;
      const auto* start = path.data() + h - 2 * p;
      for(int i = 0; i < 2 * p; ++i)
        hash = (hash ^ start[i]) * 0x9e3779b97f4a7c15ULL;
      const auto key = hash >> 55;
      auto& head = heads[key];
      for(auto k = head; k; k = frames[k].previous)
        if(std::equal(start, start + 2 * p, path.data() + k - 2 * p))
          return false;
      frames[h].bucket = key;
      frames[h].previous = head;
      head = h;
      return true;
    }

    void leave(std::size_t h) { heads[frames[h].bucket] = frames[h].previous; }
  };

  void explore(Stack& stack, const Job& job, Counts& counts, EndingSchedule& schedule) {
    ++counts.jobs;
    const auto initial = job.prefix.size();
    stack.ensure(initial + 1);
    auto& path = stack.path;
    auto& frames = stack.frames;
    std::copy(job.prefix.begin(), job.prefix.end(), path.begin());
    stack.heads.fill(0);
    for(std::size_t h = 3 * p_; h <= initial; h += p_)
      if(!stack.enter(h, p_))
        throw std::logic_error("job contains a redundant separator");
    cycle_.load(frames[initial].state, job.data);
    frames[initial].zeros = job.zeros;
    cycle_.prioritize(frames[initial].state, initial % p_, initial, end_ - initial, job.zeros);
    counts.deepest = std::max(counts.deepest, initial);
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
        if(!root)
          stack.leave(h);
        schedule.leave(h);
        --h;
        continue;
      }
      if(!x && h + 1 == static_cast<std::size_t>(2 * p_ + order_.tile) && here.zeros + 1 == order_.tile)
        continue;
      // With two background edges, whole-strip reflection preserves
      // the rule, the first activity and the return condition. Choose
      // one orientation at the first asymmetric row in the first p
      // rows. A tied prefix may continue in either orientation.
      if(h < static_cast<unsigned>(3 * p_) && !mirror_.empty() && mirror_[x] < x &&
         std::all_of(path.begin() + 2 * p_, path.begin() + h, [&](Row v) { return v == mirror_[v]; }))
        continue;
      if((++counts.choices & 16383) == 1) {
        const auto peak = options_.max_rss_bytes ? getMaxRSS() : 0;
        if(checkpoint_interrupt_requested() || (peak && peak >= options_.max_rss_bytes)) {
          counts.stopped_rss = peak;
          stop();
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
        if(options_.phase_progress && counts.choices > 1 && (counts.choices - 1) % (1U << 20) == 0)
          progress(h, counts.deepest);
      }

      if(workers_ > 1 && !--until_split) {
        // Prefer large subtrees near the root. A donation contains
        // only the as yet untried siblings of the selected branch.
        const bool hungry = need_work_.load(std::memory_order_relaxed);
        until_split = hungry ? 64 : 1024;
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
      if(!cycle_.extend(path.data() + h, root, end_ - h, here.state, child.state, x))
        continue;
      ++counts.kept;
      if(child.state.offset < 0) {
        // The later row was written at h+1. Only after filling h
        // can we check for a return or enter a repeated window.
        ++counts.reordered;
        child.zeros = here.zeros;
        ++h;
        continue;
      }
      counts.deepest = std::max(counts.deepest, h + 1);
      if(here.state.offset < 0)
        child.zeros = path[h] ? 0 : (x ? 1 : here.zeros + 2);
      else
        child.zeros = x ? 0 : here.zeros + 1;
      if(child.zeros == 2 * p_) {
        stop(path.data(), h + 1);
        return;
      }

      const auto free = end_ - (h + 1);
      if(free < static_cast<unsigned>(SeedPlans::layers * p_) && h + 1 >= static_cast<unsigned>(2 * p_ + order_.tile) &&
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

      if(root + 1 == p_ && !stack.enter(h + 1, p_)) {
        schedule.leave(h + 1);
        ++counts.loops;
        continue;
      }
      ++h;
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

public:
  Search(const Options& options, const Order& order, const RuleTable& rule, unsigned bits, std::size_t end)
    : order_(order), options_(options), cycle_(order, rule, options.left_edge, bits, options.return_by != 0),
      plans_(order, end), p_(order.p),
      workers_(options.worker_count), end_(end), counts_(workers_) {
    if(options.left_edge == EdgeMode::Background) {
      mirror_.resize(1U << bits);
      for(unsigned x = 1; x < mirror_.size(); ++x)
        mirror_[x] = (mirror_[x >> 1] >> 1) | ((x & 1U) << (bits - 1));
    }
  }

  std::vector<Row> run(Counts& counts) {
    Job first{};
    first.prefix.resize(2 * p_);
    if(cycle_.begin(first.prefix.data() + 2 * p_, first.data, end_ - 2 * p_)) {
      pending_.push_back(std::move(first));
      if constexpr(requires { cycle_.restore(pending_); })
        cycle_.restore(pending_);
      if(workers_ == 1)
        worker(0);
      else
        execute_indexed_tasks(workers_, workers_, this, [](void* ctx, std::size_t, std::size_t index) {
          static_cast<Search*>(ctx)->worker(index);
        });
      for(const auto& c : counts_)
        counts.add(c);
    }
    return std::move(solution_);
  }
};
} // namespace rlife::llsss::rows
