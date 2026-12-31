#pragma once

#include "row_support.hpp"
#include "solver.hpp"

namespace rlife::llsss::rows {

// A first pass only changes traversal order. A miss (even a score of
// zero) cannot remove an edge from the subsequent chronological walk.
struct PassCounts {
  Word jobs = 0, priced = 0, scoring_ns = 0, elapsed_ns = 0, choices = 0, probes = 0;
  Word turns = 0, hits = 0, cursors = 0, retries = 0, trials = 0;
  void add(const PassCounts& other) {
    jobs += other.jobs;
    priced += other.priced;
    scoring_ns += other.scoring_ns;
    elapsed_ns += other.elapsed_ns;
    choices += other.choices;
    probes += other.probes;
    turns += other.turns;
    hits += other.hits;
    cursors += other.cursors;
    retries += other.retries;
    trials += other.trials;
  }
};

class PriorityPass {
public:
  static constexpr unsigned depth = 8;
  static constexpr Word unit = Word{1} << 44, shift = 0x9e3779b97f4ULL;
  struct Interval {
    Word lo = 0, size = unit;
    bool selected(Word spacing, FrontierPass policy) const {
      return policy == FrontierPass::Grid ? ((shift - lo) & (spacing-1)) < size : size >= spacing;
    }
  };

  // Coprime 2k < p < 3k. Count the two weighted edges j -> 0 -> k,
  // j = p-2k. Each inverse counts distinct hidden lower inputs.
  // Across all x the incoming sum is <= 2^(2w): each pair of bottom
  // rows fixes z, m and x. The outgoing sum per x is <= 2^w. Thus even
  // the normalizer fits in 45 bits for the supported w <= 15.
  template<class Table, class Lists, class Pause>
  bool weights(const Table& table, const Row* t, int p, int k, int root, const Lists& lists,
               std::size_t pos, std::vector<Word>& scores, Pause pause) {
    const int d = p-k, j = d-k;
    const auto& before = *lists[(root+j)%p];
    const auto& after = *lists[(root+k)%p];
    const auto& xs = *lists[root];
    prior.resize(before.size());
    for(std::size_t i = 0; i < before.size(); ++i)
      prior[i] = table.inverse_count(t[d+j-2*p], t[d+j-p], before[i]);
    scores.clear();
    // A dense split can take much longer to price than to traverse.
    // Poll within a split even if no generator choice has been made.
    std::size_t work = before.size();
    bool stopped = false;
    auto interrupt = [&](std::size_t n) {
      work += n;
      if(work >= 16384) {
        work = 0;
        stopped = pause();
      }
      return stopped;
    };
    for(; pos < xs.size(); ++pos) {
      const Row x = xs[pos];
      Word out = 0, in = 0;
      if(interrupt(after.size()))
        return false;
      for(auto y : after)
        out += table.inverse_count(t[-p], x, y);
      if(out)
        table.materialize(t[-2*k], before, t[d-2*p], t[d-p], x, [&](Row m) {
          if(stopped || interrupt(before.size()))
            return;
          for(std::size_t i = 0; i < before.size(); ++i)
            in += prior[i] * table.inverse_count(t[-2*k], before[i], m);
        });
      if(stopped)
        return false;
      scores.push_back(in * out);
    }
    return true;
  }

  static Word portion(Word size, Word score, Word total) {
#if defined(__SIZEOF_INT128__)
    return static_cast<Word>((static_cast<__uint128_t>(size) * score) / total);
#else
    Word quotient = 0, remainder = 0;
    for(int i = 44; i >= 0; --i) {
      remainder = 2 * remainder + (((size >> i) & 1) ? score : 0);
      quotient *= 2;
      while(remainder >= total) {
        remainder -= total;
        ++quotient;
      }
    }
    return quotient;
#endif
  }

  // Only the current path has live intervals. Siblings' selected
  // indices are held at their parent until that frame unwinds.
  template<class Table, class State, class Pause>
  bool prepare(unsigned level, const Table& table, const Row* t, int p, int k, int root, const State& at,
               const FrontierOptions& f, PassCounts& stats, Pause pause) {
    auto& frame = frames[level];
    frame.index = 0;
    frame.children.clear();
    const auto pos = at.position, n = at.lists[root]->size()-pos;
    const auto parent = path[level];
    if(n <= 1) {
      if(n)
        frame.children.push_back({pos, parent});
      return true;
    }
    const auto start = std::chrono::steady_clock::now();
    if(!weights(table, t, p, k, root, at.lists, pos, scores, pause))
      return false;
    stats.priced += n;
    const Word total = std::accumulate(scores.begin(), scores.end(), Word{0});
    if(total) {
      auto next = parent.lo;
      for(std::size_t i = 0; i < n; ++i) {
        Interval child{next, portion(parent.size, scores[i], total)};
        next += child.size;
        if(child.selected(unit/f.points, f.pass))
          frame.children.push_back({pos+i, child});
      }
    }
    stats.scoring_ns += std::chrono::duration_cast<std::chrono::nanoseconds>(
        std::chrono::steady_clock::now()-start).count();
    return true;
  }

  bool select(unsigned level, std::size_t& pos) {
    auto& frame = frames[level];
    if(frame.index == frame.children.size())
      return false;
    const auto& child = frame.children[frame.index++];
    pos = child.pos;
    path[level+1] = child.interval;
    return true;
  }

  // One ordered receipt per selected eighth row. A zero length means
  // the suffix is finished. Otherwise the cursor is inclusive and may
  // name a whole trial whose probe had to stop early.
  struct Receipt {
    std::array<Row, FrontierOptions::max_step> rows;
    unsigned length;
  };
  std::vector<Receipt> handled;
  std::size_t consumed = 0;
  bool selecting = false;
  Word limit = 0;

  void begin(const Row* first, Word deadline) {
    auto& receipt = handled.emplace_back();
    std::copy_n(first, depth, receipt.rows.begin());
    limit = deadline;
  }
  void defer(const Row* first, unsigned length) {
    auto& receipt = handled.back();
    std::copy(first+depth, first+length, receipt.rows.begin()+depth);
    receipt.length = length;
  }
  const Receipt* match(const Row* first) {
    if(consumed == handled.size() ||
       !std::equal(first, first+depth, handled[consumed].rows.begin()))
      return nullptr;
    return &handled[consumed++];
  }
  // The receipt stream is lexical, so only its next key can lie
  // below this prefix. Donate entire untouched subtrees at shallow
  // cuts instead of fanning them out to depth eight before sharing.
  bool overlaps(const Row* first, unsigned length) const {
    return consumed < handled.size() &&
           std::equal(first, first+length, handled[consumed].rows.begin());
  }

private:
  struct Child { std::size_t pos; Interval interval; };
  struct Frame { std::vector<Child> children; std::size_t index; };
  std::array<Frame, depth> frames;
  std::array<Interval, depth+1> path;
  std::vector<Word> prior, scores;
};

} // namespace rlife::llsss::rows
