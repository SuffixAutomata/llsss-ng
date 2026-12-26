#include "rlife/solver.hpp"

#include <algorithm>
#include <exception>
#include <iostream>
#include <string_view>

namespace {

using namespace rlife::llsss;

// Slices settle many rules within seconds, but on others outgrow memory.
// Give them a limited attempt. On failure options selects the rows engine.
bool settled_by_slices(Options& options, int& status) {
  if(!options.loadfile.empty())
    return false;
  const bool automatic = options.return_plan == ReturnPlan::Adaptive;
  if(!automatic && options.return_plan != ReturnPlan::Rows)
    throw std::runtime_error("--slices-first requires --adaptive-returns or --adaptive-returns=rows");
  auto check = options;
  check.return_plan = ReturnPlan::Rows;
  check.inspection_only = true;
  try {
    Solver{std::move(check)};
  } catch(const std::exception&) {
    if(!automatic)
      throw;
    std::cerr << "rlife: no rows engine for this search, ignoring --slices-first\n";
    return false;
  }
  options.return_plan = ReturnPlan::Rows;
  if(options.gutter)
    return false;
  auto trial = options;
  trial.return_plan = ReturnPlan::Slices;
  trial.trial_seconds = options.slices_first;
  constexpr std::uint64_t most = std::uint64_t{2} << 30;
  trial.max_rss_bytes = options.max_rss_bytes ? std::min(most, options.max_rss_bytes / 2) : most;
  trial.save_mode = SaveMode::None;
  trial.checkpoint_seconds = 0;
  trial.partial_mode = PartialMode::None;
  Solver slices(std::move(trial));
  status = slices.run();
  if(!slices.trial_abandoned())
    return true;
  std::cout << "no answer from slices, starting over with rows\n" << std::flush;
  return false;
}

} // namespace

int main(int argc, char** argv) {
  try {
    if(argc >= 2 && std::string_view(argv[1]) == "partition")
      return rlife::llsss::run_partition_command(argc, argv);
    auto options = rlife::llsss::parse_cli(argc, argv);
    if(int status = 0; options.slices_first && settled_by_slices(options, status))
      return status;
    return rlife::llsss::Solver(std::move(options)).run();
  } catch(const std::exception& error) {
    std::cerr << "rlife: " << error.what() << '\n';
    return 2;
  }
}
