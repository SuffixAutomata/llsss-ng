#pragma once
// Opt-in observer for open projected searches. No references into the search
// stack survive a call to observe(). The ordinary executable omits all hooks.
#include <cstdlib>
#include <charconv>
#include <cstring>
#include <fstream>
#include <random>
#include <sstream>

namespace rlife::llsss::rows {
struct Valley {
  struct Level {
    Word attempted = 0, kept = 0, gap = 0, eligible = 0;
  };
  std::vector<Level> levels;
  std::vector<Row> samples;
  std::mt19937_64 rng;
  std::geometric_distribution<Word> skip;
  Word remaining = 0;
  // Use the same selection for every occurrence of a key, even when
  // another worker or a later checkpoint visits it. Store the actual
  // window so a hash collision never counts as a match.
  struct Observation {
    Word depth;
    int x;
    std::array<Row,16> window;
  };
  std::vector<Observation> observations;
  Word blockLimit = 0, seamLimit = 0, saltKey = 0;
  bool all = false;
  int bits = 0;
  bool overflow = false;

  static Word mix(Word a) {
    a = (a ^ (a >> 30)) * 0xbf58476d1ce4e5b9ULL;
    a = (a ^ (a >> 27)) * 0x94d049bb133111ebULL;
    return a ^ (a >> 31);
  }

  void collect(Word depth, const Row* end, int p) {
    if(overflow) return;
    auto save = [&](int x) {
      if(observations.size() >= 524288) {
        overflow = true;
        return;
      }
      Observation& o = observations.emplace_back();
      o.depth = depth;
      o.x = x;
      std::copy_n(end-2*p,2*p,o.window.begin());
    };
    Word block = 0x512ce3943d9a6fc1ULL;
    for(int j = -p; j < 0; ++j)
      block = (block ^ end[j]) * 1099511628211ULL;
    if(mix(block ^ saltKey) <= blockLimit) save(0);

    // Each 16-bit lane holds a row. Pack two selected bits from each
    // of four groups of rows into disjoint positions inside each lane.
    std::array<Word,4> rows{};
    std::memcpy(rows.data(),end-2*p,2*p*sizeof(Row));
    const Word salt = mix(depth+0xa9164c3f6107a783ULL) ^ saltKey;
    for(int x = 1; x < bits-2; ++x) {
      const Word mask = Word{0x0003000300030003} << x;
      const Word key = ((rows[0]&mask)>>x) | (((rows[1]&mask)>>x)<<2)
                     | (((rows[2]&mask)>>x)<<4) | (((rows[3]&mask)>>x)<<6);
      if(mix(key ^ salt ^ (x*0x9e3779b97f4a7c15ULL)) <= seamLimit) save(x);
    }
  }

  void start(Word epoch, unsigned worker, Word interval) {
    levels.clear();
    samples.clear();
    if(auto s = std::getenv("RLIFE_VALLEY_SEED")) saltKey = mix(std::stoull(s));
    std::seed_seq seed{unsigned(epoch), unsigned(epoch >> 32), worker, 933271u ^ unsigned(saltKey)};
    rng.seed(seed);
    all = interval == 1;
    if(!all) skip = std::geometric_distribution<Word>(1.0 / interval);
    remaining = all ? 0 : skip(rng);
    if(auto rate = std::getenv("RLIFE_VALLEY_GLOBAL"); rate && std::stoull(rate)) {
      auto width = std::getenv("RLIFE_VALLEY_BITS");
      if(!width || (bits = std::stoi(width)) < 10 || bits > 15)
        throw std::invalid_argument("invalid RLIFE_VALLEY_BITS");
      blockLimit = ~Word{0} / std::stoull(rate);
      seamLimit = blockLimit / (bits-3);
    }
  }

  void attempt(std::size_t depth) {
    if(depth >= levels.size())
      levels.resize(depth + 128);
    ++levels[depth].attempted;
  }

  template<class State>
  void observe(std::size_t depth, const Row* end, int p, const State& state) {
    ++levels[depth].eligible;
    if(blockLimit) collect(depth,end,p);
    if(remaining) {
      --remaining;
      return;
    }
    remaining = all ? 0 : skip(rng);
    // Store the depth as four 16-bit pieces followed by a complete
    // rolling rectangle and all surviving lists in chronological order.
    for(int j = 0; j < 64; j += 16)
      samples.push_back(Row(Word(depth) >> j));
    samples.insert(samples.end(), end-2*p, end);
    for(int j = 0; j < p; ++j) {
      auto list = state.lists[(depth+j)%p];
      samples.push_back(list ? list->size() : 0);
      if(list)
        samples.insert(samples.end(), list->begin(), list->end());
    }
  }

  template<class Workers>
  static void publish(const Workers& workers, const std::string& dir, Word begin, Word finish) {
    if(begin == finish) return;
    std::vector<Level> total;
    for(const auto& c : workers) {
      const auto& v = c.valley.levels;
      if(total.size() < v.size()) total.resize(v.size());
      for(std::size_t i = 0; i < v.size(); ++i) {
        total[i].attempted += v[i].attempted;
        total[i].kept += v[i].kept;
        total[i].gap += v[i].gap;
        total[i].eligible += v[i].eligible;
      }
    }
    const auto path = std::filesystem::path(dir) / ("epoch-" + std::to_string(begin) + ".dat");
    std::ofstream file;
    file.exceptions(std::ios::badbit | std::ios::failbit);
    file.open(path.string()+".tmp");
    file << "V1 " << begin << ' ' << finish << '\n';
    Word n = 0;
    for(std::size_t d = 0; d < total.size(); ++d) {
      const auto& l = total[d];
      if(!l.attempted) continue;
      n += l.attempted;
      file << "D " << d << ' ' << l.attempted << ' ' << l.kept << ' ' << l.gap << ' ' << l.eligible << '\n';
    }
    if(n != finish-begin) throw std::logic_error("inconsistent valley totals");
    // Same text format, without a formatted stream operation per cell.
    std::array<char,65536> buf;
    auto* next = buf.data();
    auto flush = [&]() {
      file.write(buf.data(), next-buf.data());
      next = buf.data();
    };
    auto number = [&](Word v) {
      if(next > buf.data()+buf.size()-24) flush();
      *next++ = ' ';
      next = std::to_chars(next,buf.data()+buf.size(),v).ptr;
    };
    if(workers.front().valley.blockLimit) {
      file << "G1 " << std::getenv("RLIFE_VALLEY_GLOBAL") << '\n';
      for(const auto& c : workers) {
        if(c.valley.overflow) file << "X overflow\n";
        for(const auto& o : c.valley.observations) {
          *next++ = 'G';
          number(o.depth);
          number(o.x);
          for(auto v : o.window) number(v);
          *next++ = '\n';
        }
        flush();
      }
    }
    for(const auto& c : workers) {
      const auto& v = c.valley.samples;
      if(v.empty()) continue;
      *next++ = 'S';
      for(auto x : v) number(x);
      *next++ = '\n';
      flush();
    }
    file.close();
    std::filesystem::rename(path.string()+".tmp",path);
  }
};
} // namespace rlife::llsss::rows
