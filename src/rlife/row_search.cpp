#include "row_search.hpp"

namespace rlife::llsss {

void Solver::select_return_plan(std::size_t width) {
  const bool explicit_slices = options_.terminal_rows || options_.probe_returns || options_.explicitly_set.contains("boundary_rows") ||
                               options_.boundary_gap || options_.rolling_cover || options_.return_strip;
  const auto left = options_.left_edge;
  const bool geometry_ok = !geometry_.diagonal() && geometry_.period <= rows::Order::max_period &&
    geometry_.displacement > 0 && geometry_.displacement < geometry_.period &&
    options_.right_edge == EdgeMode::Background &&
    (left == EdgeMode::Odd || left == EdgeMode::Even || left == EdgeMode::Background) &&
    width > rows::left_padding(left) + 2;
  const auto bits = geometry_ok ? width - rows::left_padding(left) - 2 : 0;
  const bool supported = geometry_ok && (bits <= rows::Table<1>::max_bits ||
                                          (bits <= 15 && rows::projectable(rows::Order(geometry_))));
  if(options_.return_plan == ReturnPlan::Rows && (!supported || explicit_slices))
    throw std::runtime_error("--adaptive-returns=rows needs an orthogonal 0 < k < p <= 8, 1..12 free bits "
                             "(up to 15 if adjacent time jumps sum to less than p), "
                             "odd/even/background left, background right, and no slice controls");
  use_row_cycle_ = options_.return_plan != ReturnPlan::Slices && supported && !explicit_slices;
  if(use_row_cycle_ && options_.return_plan == ReturnPlan::Adaptive) {
    // Whole rows have a cost exponential in the number of free bits.
    // The slice join is especially useful for shallow, wide strips.
    const auto p = static_cast<unsigned>(geometry_.period);
    const auto k = static_cast<unsigned>(geometry_.displacement);
    const auto h = static_cast<std::size_t>(options_.return_by) * geometry_.subtile_count;
    use_row_cycle_ = p >= 7 && (!h || (h >= 12 * p && bits <= 12) || bits <= std::min(9U, 6 + k) ||
                                (h >= 10 * p && bits <= 9));
  }
}

int Solver::search_row_cycles() {
  const rows::Order order(geometry_);
  const auto pad = rows::left_padding(options_.left_edge);
  const auto bits = static_cast<unsigned>(width_ - 2 - pad);
  const auto start = geometry_.short_window();
  const auto tile = static_cast<std::size_t>(order.tile);
  if(options_.return_by && return_height_ < 2 * start + tile)
    return finish(0, "bounded");
  const auto end = options_.return_by ? return_height_ - start : no_cut;
  rows::Counts counts;
  std::cout << "row cycles: " << bits << " free bits, " << options_.worker_count << " workers\n" << std::flush;
  // At c/7 and c/8 the very next choice uses the conditional pairs.
  // In open searches their reuse still pays for a ten-bit mask. The
  // output table at that width uses the ordinary split representation.
  const bool dense_pairs = bits == 10 && order.k == 1 && order.p >= 7 && !options_.return_by;
  const bool projected = bits >= 10 && rows::projectable(order) && !dense_pairs;
  if(options_.phase_timings)
    std::cout << "row support: " << (projected ? "projected" : "dense") << '\n';
  auto update = [&](const rows::Counts& total) {
    deepest_prefix_ = total.deepest;
    row_choices_ = total.choices;
    row_kept_ = total.kept;
  };
  counts.deepest = deepest_prefix_;
  counts.choices = row_choices_;
  counts.kept = row_kept_;
  auto* queue = options_.save_mode == SaveMode::None && row_jobs_.empty() ? nullptr : &row_jobs_;
  auto checkpoint = [&](const rows::Counts& total) {
    update(total);
    last_checkpoint_height_.reset();
    save_checkpoint();
  };
  auto run = [&]<unsigned Words>() {
    if constexpr(Words >= 16)
      if(projected)
        return rows::Search<rows::ProjectedCycle<Words>>(options_, order, rule_, bits, end).run(counts, queue, checkpoint);
    if constexpr(Words <= 64)
      return rows::Search<rows::DenseCycle<Words>>(options_, order, rule_, bits, end).run(counts, queue, checkpoint);
    else
      throw std::logic_error("wide row without a projection");
  };
  std::vector<rows::Row> path;
  switch(bits) {
    case 15: path = run.template operator()<512>(); break;
    case 14: path = run.template operator()<256>(); break;
    case 13: path = run.template operator()<128>(); break;
    case 12: path = run.template operator()<64>(); break;
    case 11: path = run.template operator()<32>(); break;
    case 10: path = run.template operator()<16>(); break;
    case 9: path = run.template operator()<8>(); break;
    case 8: path = run.template operator()<4>(); break;
    case 7: path = run.template operator()<2>(); break;
    default: path = run.template operator()<1>(); break;
  }
  update(counts);
  last_checkpoint_height_.reset();
  if(options_.phase_timings)
    std::cout << "row-cycle jobs=" << counts.jobs << " choices=" << counts.choices << " kept=" << counts.kept
              << " loops=" << counts.loops << " joins=" << counts.joins << " deferred=" << counts.deferred
              << " skipped=" << counts.skipped << " samples=" << counts.samples << " replays=" << counts.replays
              << " reordered=" << counts.reordered
              << " deepest=" << counts.deepest << '\n';
  if(!path.empty()) {
    const auto aligned = ((path.size() + tile - 1) / tile) * tile;
    path.resize(aligned, 0);
    Board result(aligned, std::vector<std::uint8_t>(width_));
    for(std::size_t j = 0; j < aligned; ++j) {
      const auto row = path[(j / tile) * tile + order.source_slot(geometry_, j)];
      for(unsigned x = 0; x < bits; ++x)
        result[j][x + pad] = (row >> x) & 1U;
      if(options_.left_edge == EdgeMode::Even)
        result[j][0] = result[j][1];
    }
    finalize_terminal(result, return_height_);
    height_ = result.size();
    completion_at_current_row_ = true;
    std::cout << "completion at flattened depth " << height_ << " (w_pos " << geometry_.position_string(height_) << ")\n";
    emit_board(result, "completion");
    return finish(0, "completion");
  }
  // With checkpointing enabled, a drained queue is a complete proof
  // even when the interrupt arrived during the final timing replay.
  // An empty checkpoint would be interpreted as a fresh root on load.
  const bool unfinished = !queue || !row_jobs_.empty();
  if(unfinished && checkpoint_interrupt_requested())
    return finish_interrupted();
  if(counts.stopped_rss) {
    memory_cap_reached_ = true;
    memory_cap_observed_ = counts.stopped_rss;
  }
  monitor_memory_cap();
  if(unfinished && memory_cap_reached_)
    return finish(0, "memory_cap");
  if(options_.return_by) {
    std::cout << "no return by W position " << options_.return_by << '\n';
    return finish(0, "bounded");
  }
  exhausted_ = true;
  std::cout << "row cycles exhausted\n";
  return finish(0, "exhausted");
}
} // namespace rlife::llsss
