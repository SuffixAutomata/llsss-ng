#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace rlife::llsss {

// Account for work in terms of edges and generated messages so that
// scheduling doesn't depend on a particular machine's throughput. All
// estimates govern optional joins only. A limit always leaves the
// complete chronological frontier in place.
class ReturnSchedule {
public:
  struct Budget {
    std::uint64_t items = 16000000, visits = 1000000000;
  };

private:
  double last_ = 0, since_join_ = 0, growth_ = 1, work_ = 0;
  double edges_at_probe_ = 0, peak_at_probe_ = 0;
  unsigned spacing_ = 0, span_ = 0, tile_ = 1, period_ = 1;

  unsigned aligned(unsigned rows) const { return ((rows + tile_ - 1) / tile_) * tile_; }

  double credit() const {
    // Also count the next block. When the prefix is exploding we can
    // afford a more expensive attempt to close it early.
    return std::max(250000., since_join_ + last_ * growth_);
  }

public:
  void initialize(unsigned period, unsigned tile) {
    period_ = period;
    tile_ = tile;
    spacing_ = aligned(3 * period);
    span_ = (period >= 6 ? 2 : 3) * period / tile * tile;
  }

  void observe(std::uint64_t edges) {
    if(last_)
      growth_ = std::clamp(edges / last_, 0.5, 8.);
    last_ = static_cast<double>(edges);
    since_join_ += last_;
  }

  unsigned spacing() const { return spacing_; }
  unsigned span(bool pressure = false) const { return pressure ? 3 * period_ / tile_ * tile_ : span_; }
  double growth() const { return growth_; }
  double work() const { return work_; }

  // A regular probe may be too late if the next prefix block fills
  // memory. Try to establish a useful finite bound first. Require both
  // graph size and peak memory to grow substantially before repeating.
  bool reserve_probe(std::uint64_t cap, std::uint64_t resident) const {
    return cap && resident >= (std::uint64_t{64} << 20) && growth_ >= 1.1 &&
           resident >= 1.5 * peak_at_probe_ && last_ > 1.5 * edges_at_probe_ &&
           resident * growth_ >= 0.7 * cap;
  }

  // Under memory pressure shorten a limited probe at this same cut.
  // Only try down to two periods. The next block may still fit.
  unsigned retry_span(unsigned rows) const {
    if(rows <= 2 * period_)
      return 0;
    return std::max(aligned(2 * period_), rows - aligned((period_ + 1) / 2));
  }

  // How many rows of the last block should move into the ending?
  // Reserve half the memory for messages and reconstruction. Cap the
  // extrapolation since early exponential growth often levels off.
  // In a particularly steep expansion, one row of the block can
  // still be affordable when all three together would cost too much.
  unsigned move_to_ending(std::uint64_t cap, std::uint64_t resident, unsigned block) const {
    const auto allowance = cap ? cap : (std::uint64_t{8} << 30);
    if(resident < (std::uint64_t{64} << 20) || !block)
      return 0;
    if(resident * std::clamp(growth_, 1., 2.5) >= allowance / 2.)
      return block;
    if(growth_ >= 6 && resident * growth_ >= allowance * 0.375)
      return block > 1 ? block - 1 : 1;
    return 0;
  }

  Budget begin(std::uint64_t cap, std::uint64_t resident, bool speculative) {
    work_ = 0;
    if(speculative) {
      edges_at_probe_ = last_;
      peak_at_probe_ = static_cast<double>(resident);
    }
    // Allow for worker vectors, bucket sorting and retained layers. This
    // is advisory. The solver still checks its usual process RSS limit.
    const auto room = cap ? cap - std::min(cap, resident) : (std::uint64_t{8} << 30);
    auto items = std::min<std::uint64_t>(64000000, room / 128);
    if(speculative)
      items = std::min(items, static_cast<std::uint64_t>(std::min(credit() / 16, 32000000.)));
    return {items, std::min<std::uint64_t>(6000000000ULL, 128 * items)};
  }

  void layer(std::uint64_t visits, std::uint64_t excluded, std::uint64_t emitted) {
    // Mask-only rejections are cheap. Generating a message involves
    // solving a phase cycle and then sorting and storing the result.
    work_ += visits - excluded + excluded / 12. + 12. * emitted;
  }

  void feedback(bool limited) {
    const double share = work_ / credit();
    const auto delta = aligned((period_ + 1) / 2);
    if(limited || share > 0.6) {
      spacing_ = std::min(aligned(5 * period_), spacing_ + delta);
      span_ = std::max(aligned(period_), span_ - delta);
    } else if(share < 0.15) {
      spacing_ = std::max(aligned(period_), spacing_ - delta);
      span_ = std::min(3 * period_ / tile_ * tile_, span_ + delta);
    }
    since_join_ = 0;
  }
};

} // namespace rlife::llsss
