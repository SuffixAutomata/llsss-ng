// One disjoint part of the unbounded odd HighLife 3c/7 experiment.
// Restrict the first row. Optionally save every untried suffix.
#include "rlife/row_search.hpp"

#include <filesystem>
#include <fstream>
#include <sstream>

namespace {
using namespace rlife::llsss;
using namespace rlife::llsss::rows;

// One process handles exactly one part. Equal-length prefixes can tie
// in either order.
unsigned width, part, parts, interval;
std::string resume, pause_file;
using Clock = std::chrono::steady_clock;
Clock::time_point deadline;
std::vector<std::vector<Row>> saved;
std::vector<Row> deepest(14);
std::mutex record;

void print(const char* label, const std::vector<Row>& rows) {
  std::cout << label;
  for(auto x : rows)
    std::cout << ' ' << x;
  std::cout << '\n';
}

template <unsigned Words> struct Split : ProjectedCycle<Words> {
  using Base = ProjectedCycle<Words>;
  using Base::Base;
  using typename Base::State;

  bool begin(const Row* t, typename Base::Payload& data, std::size_t free) const {
    if(!Base::begin(t, data, free))
      throw std::runtime_error("empty initial cycle");
    // At coprime speed the usual DFS skips zero at the first choice.
    auto& roots = data[0];
    std::erase(roots, Row{0});
    if(parts > roots.size())
      throw std::runtime_error("more parts than nonzero roots");
    print("roots", roots);
    std::vector<Row> selected;
    for(auto i = part; i < roots.size(); i += parts)
      selected.push_back(roots[i]);
    roots.swap(selected);
    print("selected", roots);
    std::cout << std::flush;
    return true;
  }

  static bool pause_requested() {
    return (interval && Clock::now() >= deadline) ||
           (!pause_file.empty() && std::filesystem::exists(pause_file));
  }

  // In this geometry each list is increasing, with no order swaps.
  // A donation passes on the entire untried suffix. The prefix and
  // its first untried value therefore identify the exact pending job.
  static void save(const Row* path, std::size_t h, Row first) {
    std::vector<Row> item{first};
    item.insert(item.end(), path + 14, path + h);
    std::lock_guard lock(record);
    saved.push_back(std::move(item));
  }

  void restore(auto& jobs) const {
    if(!resume.empty()) {
      std::ifstream input(resume);
      auto roots = std::move(jobs.front().data);
      jobs.clear();
      std::vector<State> frames;
      std::string line;
      std::size_t expected = 0;
      while(std::getline(input, line)) {
        if(line.starts_with("saved-part ")) {
          unsigned w, i, n;
          std::uint64_t choices, kept, loops, depth;
          std::istringstream footer(line.substr(11));
          if(!(footer >> w >> i >> n >> choices >> kept >> loops >> depth >> expected) ||
             w != width || i != part || n != parts || expected != jobs.size())
            throw std::runtime_error("wrong checkpoint");
          continue;
        }
        if(!line.starts_with("pending "))
          continue;
        std::istringstream in(line.substr(8));
        Row first, value;
        if(!(in >> first))
          throw std::runtime_error("invalid pending choice");
        std::vector<Row> path(14);
        while(in >> value)
          path.push_back(value);
        if(!in.eof())
          throw std::runtime_error("invalid pending prefix");
        frames.resize(path.size() + 1);
        this->load(frames[14], roots);
        int zeros = 0;
        for(std::size_t h = 14; h <= path.size(); ++h) {
          auto& at = frames[h];
          const auto& list = *at.lists[h % 7];
          const auto x = h == path.size() ? first : path[h];
          const auto it = std::lower_bound(list.begin(), list.end(), x);
          if(it == list.end() || *it != x)
            throw std::runtime_error("pending choice outside the recomputed list");
          if(h == path.size()) {
            at.position = it - list.begin();
            if(path.size() > deepest.size())
              deepest = path;
            jobs.push_back({std::move(path), this->release(at, h % 7), zeros});
            break;
          }
          // For 3c/7 the chosen list disappears on extension. Neither
          // supporting list depends on earlier siblings of this choice.
          zeros = x ? 0 : zeros + 1;
          if(zeros == 14 || !Base::extend(path.data() + h, h % 7, SIZE_MAX - h, at, frames[h + 1], x))
            throw std::runtime_error("failed to reconstruct pending prefix");
        }
      }
      if(!input.eof() || jobs.empty() || jobs.size() != expected)
        throw std::runtime_error("missing pending jobs");
    }
    deadline = Clock::now() + std::chrono::seconds(interval);
  }

  bool extend(Row* t, int root, std::size_t free, const State& at, State& child, Row x) const {
    if(!Base::extend(t, root, free, at, child, x))
      return false;
    // For this unbounded chronological search t points to path[h].
    // Save just one live prefix so we can check its physics separately.
    static thread_local std::size_t high = 14;
    const auto h = SIZE_MAX - free;
    if(h + 1 > high) {
      high = h + 1;
      std::lock_guard lock(record);
      if(high > deepest.size())
        deepest.assign(t - h, t + 1);
    }
    return true;
  }
};

template <unsigned Bits> int search(int threads) {
  Options options;
  options.left_edge = EdgeMode::Odd;
  options.worker_count = threads;
  options.phase_progress = true;
  options.max_rss_bytes = 7ULL << 30;
  const Order order(Geometry::parse("3c7-f2b"));
  const auto rule = RuleTable::parse("B36/S23");
  Counts counts;
  Search<Split<1U << (Bits - 6)>> engine(options, order, rule, Bits, SIZE_MAX);
  auto solution = engine.run(counts);
  if(!solution.empty()) {
    print("completion", solution);
    return 1;
  }
  if(counts.stopped_rss || checkpoint_interrupt_requested() || getMaxRSS() >= options.max_rss_bytes ||
     counts.deepest != deepest.size() || counts.reordered || counts.joins || !counts.jobs)
    throw std::runtime_error("incomplete or inconsistent experiment");
  for(const auto& item : saved)
    print("pending", item);
  print("prefix", deepest);
  std::cout << (saved.empty() ? "empty-part " : "saved-part ") << width << ' ' << part << ' ' << parts << ' '
            << counts.choices << ' ' << counts.kept << ' ' << counts.loops << ' ' << deepest.size();
  if(!saved.empty())
    std::cout << ' ' << saved.size();
  std::cout << '\n';
  return 0;
}

unsigned number(std::string_view s) {
  unsigned n;
  const auto last = s.data() + s.size();
  const auto result = std::from_chars(s.data(), last, n);
  if(result.ec != std::errc{} || result.ptr != last)
    throw std::invalid_argument("integer expected");
  return n;
}
} // namespace

int main(int argc, char** argv) try {
  if(argc < 5 || !(argc % 2))
    throw std::invalid_argument("usage: odd7 WIDTH PART PARTS THREADS [--interval SEC] [--pause-file FILE] [--resume TRACE]");
  for(int i = 5; i < argc; i += 2) {
    const std::string_view opt(argv[i]);
    if(opt == "--interval")
      interval = number(argv[i + 1]);
    else if(opt == "--pause-file")
      pause_file = argv[i + 1];
    else if(opt == "--resume")
      resume = argv[i + 1];
    else
      throw std::invalid_argument("unknown option");
  }
  width = number(argv[1]);
  part = number(argv[2]);
  parts = number(argv[3]);
  const auto threads = number(argv[4]);
  if(part >= parts || !threads || threads > 1024)
    throw std::invalid_argument("invalid zero-based part or worker count");
  switch(width) {
    case 19: return search<10>(threads);
    case 21: return search<11>(threads);
    case 23: return search<12>(threads);
    case 25: return search<13>(threads);
    case 27: return search<14>(threads);
    case 29: return search<15>(threads);
    default: throw std::invalid_argument("expected an odd physical width from 19 through 29");
  }
} catch(const std::exception& e) {
  std::cerr << e.what() << '\n';
  return 2;
}
