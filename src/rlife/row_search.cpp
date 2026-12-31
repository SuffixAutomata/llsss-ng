#include "row_search.hpp"
#include "row_lattice.hpp"

#include <filesystem>
#include <fstream>
#include <sstream>

namespace rlife::llsss {

void Solver::select_return_plan(std::size_t width) {
  const bool explicit_slices = options_.terminal_rows || options_.probe_returns || options_.explicitly_set.contains("boundary_rows") ||
                               options_.boundary_gap || options_.rolling_cover || options_.return_strip;
  const auto left = options_.left_edge;
  const auto edge = rows::rows_edge(options_);
  const bool lattice = geometry_.diagonal() || rows::glide(left);
  if(options_.gutter && (left != EdgeMode::Odd || lattice))
    throw std::runtime_error("--gutter needs orthogonal motion and odd symmetry");
  const bool frontier = options_.return_plan == ReturnPlan::Frontier;
  // Projected orthogonal cycles also run at period 9.
  const bool projectable = !lattice && geometry_.period <= rows::Order::max_period && geometry_.displacement > 0 &&
    geometry_.displacement < geometry_.period && rows::projectable(rows::Order(geometry_));
  const bool geometry_ok = geometry_.period <= (projectable ? rows::Order::max_period : rows::Order::row_limit) &&
    geometry_.displacement > 0 && geometry_.displacement < geometry_.period && options_.right_edge == EdgeMode::Background;
  const auto bits = lattice ? rows::LatticeOrder::width(geometry_, left, width, trim_diagonal_) :
    (width > rows::left_padding(edge) + 2 ? width - rows::left_padding(edge) - 2 : 0);
  const bool supported = geometry_ok && bits &&
    (bits + rows::glide(left) <= rows::Table<1>::max_bits ||
     (projectable && bits <= (rows::use_neon ? 20U : 15U)));
  if(frontier && !rows::use_neon)
    throw std::runtime_error("--no-neon applies to the rows engine only");
  if(frontier) {
    if(options_.frontier.order == FrontierOrder::Cycle && !loaded_from_checkpoint_ &&
       !options_.explicitly_set.contains("--frontier-step"))
      options_.frontier.step = geometry_.period;
    options_.frontier.validate();
    if((options_.frontier.pass != FrontierPass::Off || options_.frontier.rebuild) &&
       (geometry_.subtile_count != 1 || 3 * geometry_.displacement <= geometry_.period || bits > 15))
      throw std::runtime_error("--frontier-pass and --frontier-rebuild need coprime 2k < p < 3k and at most 15 free bits");
    if(options_.frontier.pairs != FrontierOptions::automatic && 3 * geometry_.displacement <= geometry_.period)
      throw std::runtime_error("--frontier-pairs needs 2k < p < 3k");
    if(geometry_.subtile_count != 1 && (options_.frontier.order == FrontierOrder::Irregular ||
                                       options_.frontier.order == FrontierOrder::Cycle))
      throw std::runtime_error("irregular and cycle orders require coprime speed");
    if(!supported || lattice || explicit_slices ||
       !projectable)
      throw std::runtime_error("--adaptive-returns=frontier needs orthogonal 0 < 2k < p <= 9, "
                               "1..20 free bits, a background right edge and no slice controls");
  }
  if(options_.return_plan == ReturnPlan::Rows && (!supported || explicit_slices))
    throw std::runtime_error("--adaptive-returns=rows needs 0 < k < p <= 8, a background right edge, no slice controls, "
                             "and 1..12 encoded bits per row (glides include one neighbor bit). "
                             "Orthogonal 0 < 2k < p <= 9 allows up to 20 bits (15 with --no-neon)");
  use_row_cycle_ = options_.return_plan != ReturnPlan::Slices && supported && !explicit_slices;
  if(options_.gutter && !use_row_cycle_)
    throw std::runtime_error("--gutter needs the rows engine: orthogonal 0 < k < p <= 8, background right, "
                             "at most 12 bits (20 if 2k < p <= 9), no slice controls");
  if(use_row_cycle_ && options_.return_plan == ReturnPlan::Adaptive && !options_.gutter) {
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
  if(!options_.deepest_output.empty() && !use_row_cycle_ && !options_.trial_seconds)
    std::cerr << "rlife: slices write only a completion to --deepest-output\n";
}

int Solver::search_row_cycles() {
  std::optional<rows::LatticeOrder> lattice;
  if(geometry_.diagonal() || rows::glide(options_.left_edge))
    lattice.emplace(geometry_, options_.left_edge, width_, trim_diagonal_);
  const auto pad = lattice ? 0U : rows::left_padding(rows::rows_edge(options_));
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
  const bool print_records = options_.partial_mode == PartialMode::Record;
  // Rewrite --deepest-output with the deepest prefix so far, cut to whole
  // tiles and rendered like a completion but with no closing check.
  const auto started = std::chrono::steady_clock::now();
  auto write_deepest = [&](const std::vector<rows::WideRow>& prefix, double found) {
    const auto length = prefix.size() / tile * tile;
    if(!length)
      return;
    const auto image = render_phase_montage(geometry_, render(prefix.data(), length), options_.left_edge, options_.right_edge);
    std::ostringstream size;
    size << "x = " << image.front().size() << ", y = ";
    const auto depth_key = std::string("#C llsss deepest prefix flattened_depth=");
    const auto tail = ", rule = " + options_.rule;
    if(loaded_from_checkpoint_) {
      // A resumed run starts a fresh depth record. Keep a deeper prefix
      // that an earlier run of the same search left in the file.
      std::ifstream old(options_.deepest_output);
      std::string first, line;
      std::getline(old, first);
      while(std::getline(old, line) && line.starts_with('#')) {}
      if(first.starts_with(depth_key) && first.find(" geometry=" + geometry_.source + " ") != std::string::npos &&
         line.starts_with(size.str()) && line.ends_with(tail) &&
         std::strtoull(first.c_str() + depth_key.size(), nullptr, 10) >= length)
        return;
    }
    std::ostringstream text;
    text << depth_key << length << " w_pos=" << geometry_.position_string(length)
         << " geometry=" << geometry_.source << " (not a completion)\n"
         << "#C found after " << rows::hms(found) << ", written after "
         << rows::hms(std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count()) << " (h:mm:ss)\n"
         << "#C physical time phases 0.." << geometry_.period - 1 << " left-to-right; gap=16\n"
         << size.str() << image.size() << tail << '\n'
         << encode_rle(image);
    write_deepest_output(text.str());
  };
  std::optional<rows::DeepestPrefix> deepest;
  if(!options_.deepest_output.empty())
    deepest.emplace(options_.deepest_every, write_deepest);
  auto found = [&](const auto* prefix, std::size_t depth) {
    if(deepest)
      deepest->record(prefix, depth);
    if(print_records)
      partial(prefix, depth);
  };
  auto recorder = [&]<class Row>() {
    rows::RecordHook<const Row*, std::size_t> hook;
    if(deepest || print_records)
      hook.found = found;
    if(deepest)
      hook.poll = [&] { deepest->poll(); };
    return hook;
  };
  const auto record = recorder.template operator()<rows::Row>();
  std::vector<rows::Row> path;
  std::vector<rows::WideRow> frontier;
  if(options_.return_plan == ReturnPlan::Frontier) {
    const rows::Order order(geometry_);
    rows::FrontierRecord wide_record;
    if(record)
      wide_record = {[&](const auto& rows) { found(rows.data(), rows.size()); }, record.poll};
    frontier = rows::search_frontier(options_, order, rule_, bits, end, counts, row_jobs_, frontier_progress_, checkpoint, wide_record);
  } else if(lattice) {
    if(options_.phase_timings)
      std::cout << "row support: " << (geometry_.diagonal() ? "diagonal" : "orthogonal") << (lattice->paired ? " glide" : "") << '\n';
    path = rows::search_lattice(options_, *lattice, rule_, end, counts, queue, checkpoint, record);
  } else {
    const rows::Order order(geometry_);
    // At c/7 and c/8 the very next choice uses the conditional pairs.
    // In open searches their reuse still pays at 10 to 12 bits. Beyond 10
    // bits it needs the factored tables. A resumed queue keeps the domain
    // format it was saved in, 0 for dense and 1 for projected.
    const bool wide_pairs = rows::use_neon && rows::Table<32>::factored;
    const bool dense_pairs = row_jobs_.empty()
      ? bits >= 10 && bits <= (wide_pairs ? 12U : 10U) && order.k == 1 && order.p >= 7 && !options_.return_by
      : row_jobs_.front().size() > 1 && row_jobs_.front()[1] == 0;
    const bool projected = (bits >= 10 || order.p > rows::Order::row_limit) && rows::projectable(order) && !dense_pairs;
    if(options_.phase_timings)
      std::cout << "row support: " << (projected ? "projected" : "dense") << '\n';
    auto run = [&]<unsigned Words>() -> std::vector<rows::Row> {
      auto search = [&]<class Cycle>(auto... args) {
        return rows::Search<Cycle>(options_, order, rule_, bits, end, args...).run(counts, queue, checkpoint, record);
      };
      if(projected) {
        if constexpr(Words >= 16)
          if(!rows::use_neon)
            return search.template operator()<rows::ProjectedCycle<Words, rows::Projection<Words, false>>>(rows::LowerJoin::Rows);
        return search.template operator()<rows::ProjectedCycle<Words>>(rows::LowerJoin::Rows);
      }
      if constexpr(Words <= 64)
        return search.template operator()<rows::DenseCycle<Words>>();
      else
        throw std::logic_error("wide row without a projection");
    };
    // Rows of 16 bits and up are returned like a frontier completion.
    auto run_wide = [&]<unsigned Words>() {
      using Cycle = rows::ProjectedCycle<Words>;
      frontier = rows::Search<Cycle>(options_, order, rule_, bits, end, rows::LowerJoin::Rows)
        .run(counts, queue, checkpoint, recorder.template operator()<rows::WideRow>());
    };
    switch(bits) {
      case 20: run_wide.template operator()<16384>(); break;
      case 19: run_wide.template operator()<8192>(); break;
      case 18: run_wide.template operator()<4096>(); break;
      case 17: run_wide.template operator()<2048>(); break;
      case 16: run_wide.template operator()<1024>(); break;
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
  if(deepest && path.empty() && frontier.empty())
    deepest->finish();
  if(options_.return_plan != ReturnPlan::Frontier && (options_.phase_progress || options_.phase_timings))
    std::cout << "row cycles: elapsed "
              << rows::hms(std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count()) << '\n';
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
