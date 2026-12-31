#pragma once

// Diagnostic build only. Use the real SIGINT handler and checkpoint
// path. Fire once per process, even with simultaneous worker calls.
#include <atomic>
#include <csignal>
#include <cstdlib>
#include <string_view>

namespace rlife::llsss::rows {

inline void inject_interrupt(std::string_view point) {
  static const auto* stage = std::getenv("RLIFE_STOP_AT");
  static const auto* nth = std::getenv("RLIFE_STOP_N");
  static const auto target = nth ? std::strtoull(nth, nullptr, 10) : 1ULL;
  static std::atomic<unsigned long long> seen = 0;
  if(stage && point == stage && seen.fetch_add(1, std::memory_order_relaxed) + 1 == target)
    std::raise(SIGINT);
}

} // namespace rlife::llsss::rows

#define RLIFE_FRONTIER_INTERRUPT(point) inject_interrupt(point)
