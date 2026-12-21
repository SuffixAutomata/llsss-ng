#include "row_search.hpp"
#include "row_lattice.hpp"

namespace rlife::llsss {

void Solver::select_return_plan(std::size_t width) {
  const bool explicit_slices = options_.terminal_rows || options_.probe_returns || options_.explicitly_set.contains("boundary_rows") ||
                               options_.boundary_gap || options_.rolling_cover || options_.return_strip;
  const auto left = options_.left_edge;
  const bool lattice = geometry_.diagonal() || rows::glide(left);
  const bool frontier = options_.return_plan == ReturnPlan::Frontier;
  const bool geometry_ok = geometry_.period <= (frontier ? rows::Order::max_period : rows::Order::row_limit) &&
    geometry_.displacement > 0 && geometry_.displacement < geometry_.period && options_.right_edge == EdgeMode::Background;
  const auto bits = lattice ? rows::LatticeOrder::width(geometry_, left, width, trim_diagonal_) :
    (width > rows::left_padding(left) + 2 ? width - rows::left_padding(left) - 2 : 0);
  const bool supported = geometry_ok && bits &&
    (bits + rows::glide(left) <= rows::Table<1>::max_bits ||
     (!lattice && bits <= (frontier ? 20 : 15) && rows::projectable(rows::Order(geometry_))));
  if(frontier) {
    if(options_.frontier.order == FrontierOrder::Cycle && !loaded_from_checkpoint_ &&
       !options_.explicitly_set.contains("--frontier-step"))
      options_.frontier.step = geometry_.period;
    options_.frontier.validate();
    if(options_.frontier.pairs != FrontierOptions::automatic && 3 * geometry_.displacement <= geometry_.period)
      throw std::runtime_error("--frontier-pairs needs 2k < p < 3k");
    if(geometry_.subtile_count != 1 && (options_.frontier.order == FrontierOrder::Irregular ||
                                       options_.frontier.order == FrontierOrder::Cycle))
      throw std::runtime_error("irregular and cycle orders require coprime speed");
    if(!supported || lattice || explicit_slices ||
       !rows::projectable(rows::Order(geometry_)))
      throw std::runtime_error("--adaptive-returns=frontier needs orthogonal 0 < 2k < p <= 9, "
                               "1..20 free bits, a background right edge and no slice controls");
  }
  if(options_.return_plan == ReturnPlan::Rows && (!supported || explicit_slices))
    throw std::runtime_error("--adaptive-returns=rows needs 0 < k < p <= 8, a background right edge, no slice controls, "
                             "and 1..12 encoded bits per row (glides include one neighbor bit, "
                             "projected orthogonal searches allow up to 15)");
  use_row_cycle_ = options_.return_plan != ReturnPlan::Slices && supported && !explicit_slices;
  if(use_row_cycle_ && options_.return_plan == ReturnPlan::Adaptive) {
    // Whole rows have a cost exponential in the number of free bits.
    // The slice join is especially useful for shallow, wide strips.
    const auto p = static_cast<unsigned>(geometry_.period);
    const auto k = static_cast<unsigned>(geometry_.displacement);
    const auto h = static_cast<std::size_t>(options_.return_by) * geometry_.subtile_count;
    if(lattice)
      use_row_cycle_ = rows::LatticeOrder(geometry_, left, width, trim_diagonal_).prefer_rows(h);
    else
      use_row_cycle_ = p >= 7 && (!h || (h >= 12 * p && bits <= 12) || bits <= std::min(9U, 6 + k) ||
                                (h >= 10 * p && bits <= 9));
  }
}

int Solver::search_row_cycles() {
  std::optional<rows::LatticeOrder> lattice;
  if(geometry_.diagonal() || rows::glide(options_.left_edge))
    lattice.emplace(geometry_, options_.left_edge, width_, trim_diagonal_);
  const auto pad = lattice ? 0U : rows::left_padding(options_.left_edge);
  const auto bits = lattice ? lattice->live_bits[0] : static_cast<unsigned>(width_ - 2 - pad);
  const auto start = geometry_.short_window();
  const auto tile = static_cast<std::size_t>(geometry_.subtile_count);
  if(options_.return_by && return_height_ < 2 * start + tile)
    return finish(0, "bounded");
  const auto end = options_.return_by ? return_height_ - start : no_cut;
  rows::Counts counts;
  std::cout << "row cycles: " << bits << " free bits, " << options_.worker_count << " workers\n" << std::flush;
  auto update = [&](const rows::Counts& total) {
    deepest_prefix_ = total.deepest;
    row_choices_ = total.choices;
    row_kept_ = total.kept;
    row_phase_trials_ = total.phase_trials;
  };
  counts.choices = row_choices_;
  counts.kept = row_kept_;
  auto* queue = options_.return_plan != ReturnPlan::Frontier &&
                options_.save_mode == SaveMode::None && row_jobs_.empty() ? nullptr : &row_jobs_;
  auto checkpoint = [&](const rows::Counts& total) {
    update(total);
    last_checkpoint_height_.reset();
    save_checkpoint();
  };
  // Round out the display tile only. Unknown rows must never be read
  // from the worker's stack or counted toward the reported depth.
  auto render = [&](const auto* prefix, std::size_t depth) {
    const auto aligned = ((depth + tile - 1) / tile) * tile;
    Board result(aligned, std::vector<std::uint8_t>(width_));
    if(lattice) {
      std::vector<rows::Row> path(prefix, prefix+depth);
      path.resize(aligned, 0);
      lattice->render(geometry_, path, result);
    } else {
      const rows::Order order(geometry_);
      for(std::size_t j = 0; j < aligned; ++j) {
        const auto index = (j / tile) * tile + order.source_slot(geometry_, j);
        const auto row = index < depth ? prefix[index] : 0;
        for(unsigned x = 0; x < bits; ++x)
          result[j][x + pad] = (row >> x) & 1U;
        if(options_.left_edge == EdgeMode::Even)
          result[j][0] = result[j][1];
      }
    }
    return result;
  };
  auto partial = [&](const auto* prefix, std::size_t depth) {
    if(depth < start + tile && std::all_of(prefix + start, prefix + depth, [](auto x) { return !x; }))
      return;
    emit_board(render(prefix, depth), "partial", depth);
  };
  rows::RecordCallback record;
  if(options_.partial_mode == PartialMode::Record)
    record = partial;
  std::vector<rows::Row> path;
  std::vector<rows::WideRow> frontier;
  if(options_.return_plan == ReturnPlan::Frontier) {
    const rows::Order order(geometry_);
    rows::FrontierRecord wide_record;
    if(record)
      wide_record = [&](const auto& rows) { partial(rows.data(), rows.size()); };
    frontier = rows::search_frontier(options_, order, rule_, bits, end, counts, row_jobs_, frontier_progress_, checkpoint, wide_record);
  } else if(lattice) {
    if(options_.phase_timings)
      std::cout << "row support: " << (geometry_.diagonal() ? "diagonal" : "orthogonal") << (lattice->paired ? " glide" : "") << '\n';
    path = rows::search_lattice(options_, *lattice, rule_, end, counts, queue, checkpoint, record);
  } else {
    const rows::Order order(geometry_);
    // At c/7 and c/8 the very next choice uses the conditional pairs.
    // In open searches their reuse still pays for a ten-bit mask. The
    // output table at that width uses the ordinary split representation.
    const bool dense_pairs = bits == 10 && order.k == 1 && order.p >= 7 && !options_.return_by;
    const bool projected = bits >= 10 && rows::projectable(order) && !dense_pairs;
    if(options_.phase_timings)
      std::cout << "row support: " << (projected ? "projected" : "dense") << '\n';
    auto run = [&]<unsigned Words>() {
      if constexpr(Words >= 16)
        if(projected)
          return rows::Search<rows::ProjectedCycle<Words>>(options_, order, rule_, bits, end).run(counts, queue, checkpoint, record);
      if constexpr(Words <= 64)
        return rows::Search<rows::DenseCycle<Words>>(options_, order, rule_, bits, end).run(counts, queue, checkpoint, record);
      else
        throw std::logic_error("wide row without a projection");
    };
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
  }
  update(counts);
  last_checkpoint_height_.reset();
  if(options_.phase_timings)
    std::cout << "row-cycle jobs=" << counts.jobs << " choices=" << counts.choices << " kept=" << counts.kept
              << " loops=" << counts.loops << " joins=" << counts.joins << " deferred=" << counts.deferred
              << " skipped=" << counts.skipped << " samples=" << counts.samples << " replays=" << counts.replays
              << " reordered=" << counts.reordered << " phase_trials=" << counts.phase_trials
              << " deepest=" << counts.deepest << '\n';
  if(!path.empty() || !frontier.empty()) {
    auto result = frontier.empty() ? render(path.data(), path.size()) : render(frontier.data(), frontier.size());
    geometry_acceptance_.build(geometry_, rule_, options_.left_edge, options_.right_edge);
    rule_.release_partial_lookup();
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
  if(options_.return_plan == ReturnPlan::Frontier && !row_jobs_.empty()) {
    if(!options_.frontier.until || row_jobs_.front()[0] < options_.frontier.until)
      throw std::logic_error("unfinished frontier without a stop condition");
    std::cout << "frontier paused at depth " << row_jobs_.front()[0] << '\n';
    return finish(0, "row_limit");
  }
  if(options_.return_by) {
    std::cout << "no return by W position " << options_.return_by << '\n';
    return finish(0, "bounded");
  }
  exhausted_ = true;
  std::cout << "row cycles exhausted\n";
  return finish(0, "exhausted");
}
} // namespace rlife::llsss
