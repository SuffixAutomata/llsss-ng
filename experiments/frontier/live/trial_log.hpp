#pragma once

// Compile only for the two isolated, single-worker 24+40 runs. This
// diagnostic observes work, including abandoned probes. It is never
// read by the search or used as a checkpoint.
#include <array>
#include <fstream>

namespace rlife::llsss::rows {

enum class TrialEvent : std::uint8_t { Rejected, Confirmed, Capped, Retry, Prefix, Begin };

struct TrialLog {
  struct Record {
    Word generation, probes, priced, scoring_ns;
    std::array<Row, 24> path;
    std::uint32_t cost;
    TrialEvent event;
    std::uint8_t priority;
    std::uint16_t reserved;
  };
  static_assert(sizeof(Record) == 88);
  std::ofstream file;
  TrialLog() {
    file.exceptions(std::ios::failbit | std::ios::badbit);
    file.open("trials.bin", std::ios::binary);
  }

  template<class Worker>
  void write(const Worker& w, std::size_t origin, TrialEvent event, bool priority, Word cost) {
    Record item{w.stats.choices-w.probes, w.probes, w.priority.priced, w.priority.scoring_ns, {},
                static_cast<std::uint32_t>(cost), event,
                static_cast<std::uint8_t>(priority), 0};
    std::copy_n(w.path.data()+origin, event >= TrialEvent::Prefix ? 8 : 24, item.path.begin());
    file.write(reinterpret_cast<const char*>(&item), sizeof(item));
  }
};

} // namespace rlife::llsss::rows
