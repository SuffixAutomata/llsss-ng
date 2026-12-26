#pragma once

#include "row_cycle.hpp"

#include <atomic>
#include <chrono>
#include <cstdio>
#include <functional>
#include <mutex>
#include <string>

namespace rlife::llsss::rows {

inline std::string hms(double seconds) {
  const auto t = static_cast<long long>(seconds);
  char text[32];
  std::snprintf(text, sizeof text, "%lld:%02lld:%02lld", t / 3600, t / 60 % 60, t % 60);
  return text;
}

// Newest depth record for --deepest-output. Records only copy the rows.
// Rendering and writing happen in poll(), outside the search's locks and
// at most once per interval. It never influences the search.
class DeepestPrefix {
  using Clock = std::chrono::steady_clock;

public:
  // Arguments: the prefix and the seconds from the start when it was found.
  using Write = std::function<void(const std::vector<WideRow>&, double)>;

  DeepestPrefix(double every, Write write)
    : write_(std::move(write)), every_(std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(every))) {}

  template <class T> void record(const T* path, std::size_t depth) {
    std::lock_guard lock(mutex_);
    if(depth <= path_.size())
      return;
    path_.assign(path, path + depth);
    found_ = Clock::now();
    dirty_.store(true, std::memory_order_relaxed);
  }

  // Safe from any worker. Usually a single relaxed load.
  void poll() {
    if(!dirty_.load(std::memory_order_relaxed))
      return;
    std::unique_lock writing(writing_, std::try_to_lock);
    if(writing && Clock::now() >= next_)
      write();
  }

  void finish() {
    std::lock_guard writing(writing_);
    if(dirty_)
      write();
  }

private:
  const Write write_;
  const Clock::duration every_;
  const Clock::time_point started_ = Clock::now();
  std::mutex mutex_, writing_; // writing_ first when both are held
  std::vector<WideRow> path_;
  Clock::time_point found_ = started_, next_ = started_;
  std::atomic<bool> dirty_ = false;

  void write() {
    std::vector<WideRow> copy;
    double found = 0;
    {
      std::lock_guard lock(mutex_);
      copy = path_;
      found = std::chrono::duration<double>(found_ - started_).count();
      dirty_ = false;
    }
    next_ = Clock::now() + every_;
    write_(copy, found);
  }
};

} // namespace rlife::llsss::rows
