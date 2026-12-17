// Rank rows by local counts on a sample from the actual current graph.
// Schedules never decide feasibility. Compare the total work downstream
// with chronological and small-width subset-DP orders in order_profile.py.
#include "width_engine.hpp"

#include <numeric>

namespace {

struct OrderSample {
  static constexpr std::string_view digits = "0123456789abcdefghijklmnopqrstuvwxyz";
  unsigned first, length, count, span, weight;
  std::string picked;
  using Walk = std::array<unsigned, 10>;

  OrderSample(unsigned first, unsigned end, unsigned count, unsigned span, unsigned weight)
      : first(first), length(end - first), count(count), span(span), weight(weight) {
    if(length > digits.size() || !length || !count || count > 65536 || !span || span > 8 || weight > 256 ||
       (span > 1 && weight != 0))
      throw std::runtime_error("invalid row sampling parameters");
  }

  // Stratify by arc, then take a short random walk to the right. A
  // local walk need not fit this width. It serves only to rank rows.
  std::vector<Walk> sample(const Graph& graph) const {
    const auto size = graph.out.size();
    std::vector<Walk> result(std::min<std::size_t>(size, count));
    Word seed = 0xa4093822299f31d0ULL;
    auto pick = [&](unsigned limit) {
      seed = seed * 0x9e3779b97f4a7c15ULL + 1;
      return static_cast<Id>(((seed >> 32) * limit) >> 32);
    };
    for(unsigned j = 0; j < result.size(); ++j) {
      auto& walk = result[j];
      const auto lo = size * j / result.size(), hi = size * (j + 1) / result.size();
      const auto id = static_cast<Id>(lo) + pick(hi - lo);
      auto it = std::upper_bound(graph.vertices.begin(), graph.vertices.end(), id,
                                 [](Id index, const Vertex& v) { return index < v.first; });
      walk[0] = it[-1].a;
      walk[1] = it[-1].b;
      auto next = graph.out[id].to();
      for(unsigned k = 0; k < span; ++k) {
        walk[k + 2] = graph.vertices[next].b;
        if(k + 1 == span)
          break;
        const auto begin = graph.vertices[next].first;
        const auto n = graph.end(next) - begin;
        if(!n)
          throw std::logic_error("no suffix of a sampled edge");
        next = graph.out[begin + pick(n)].to();
      }
    }
    return result;
  }

  // For each sampled walk, count extensions by one row that agree
  // on all overlapping pairs, allowing arbitrary exterior columns.
  Word local_score(Horizontal& x, const std::vector<Walk>& walks, std::vector<Byte>& masks) const {
    Word total = 0;
    for(unsigned i = 0; i < walks.size(); ++i) {
      const auto& test = walks[i];
      masks[i] = x.order.mask(test[0], test[1], test[2]);
      if(span == 1) {
        total += std::popcount(masks[i]);
        continue;
      }
      std::array<unsigned, 4> paths{1, 1, 1, 1};
      for(unsigned j = 0; j < span; ++j) {
        std::array<unsigned, 4> next{};
        auto m = j ? x.order.mask(test[j], test[j + 1], test[j + 2]) : masks[i];
        for(; m; m &= m - 1) {
          unsigned triple = std::countr_zero(m);
          next[triple & 3] += paths[triple >> 1];
        }
        paths = next;
      }
      total += std::accumulate(paths.begin(), paths.end(), 0U);
    }
    return total;
  }

  // With span = 1 we can also afford a second row. Each first
  // extension has up to eight triples of the new bits to examine.
  Word second(Horizontal& x, const std::vector<Walk>& walks, const std::vector<Byte>& masks) const {
    Word total = 0;
    for(unsigned i = 0; i < walks.size(); ++i) {
      const auto& w = walks[i];
      for(auto m = masks[i]; m; m &= m - 1) {
        const unsigned c = std::countr_zero(m);
        total += std::popcount(x.order.mask((w[0] << 1) | (c >> 2), (w[1] << 1) | ((c >> 1) & 1),
                                            (w[2] << 1) | (c & 1)));
      }
    }
    return total;
  }

  void apply(Horizontal& x) {
    auto h = x.h;
    if(h == first)
      x.order.start(x.geometry, x.left, first, length);
    const auto walks = sample(x.old);
    std::vector<Byte> masks(walks.size());
    Word best = ~Word{0};
    unsigned choice = 0;
    auto available = [&](unsigned r) { return picked.find(digits[r]) == std::string::npos; };
    for(unsigned r = 0; r < length; ++r) {
      if(!available(r))
        continue;
      x.order.push(h, first + r);
      x.order.prepare(x.rule, h);
      auto cost = local_score(x, walks, masks);
      if(weight && h + 2 < first + length) {
        Word suffix = ~Word{0};
        for(unsigned q = 0; q < length; ++q) {
          if(q == r || !available(q))
            continue;
          x.order.push(h + 1, first + q);
          x.order.prepare(x.rule, h + 1);
          suffix = std::min(suffix, second(x, walks, masks));
          x.order.pop(h + 1);
        }
        cost = cost * weight + suffix;
      }
      x.order.pop(h);
      if(cost < best) {
        best = cost;
        choice = r;
      }
    }
    x.choose(first + choice);
    picked.push_back(digits[choice]);
    std::cerr << "selected," << h << ',' << picked << ',' << best << '\n';
  }
};

} // namespace

int main(int argc, char** argv) try {
  if(argc != 10)
    throw std::invalid_argument("sample_order RULE GEOMETRY WIDTH LEFT END FIRST SAMPLES WALK WEIGHT");
  const unsigned begin = number(argv[6]), bound = number(argv[5]);
  OrderSample method(begin, bound, number(argv[7]), number(argv[8]), number(argv[9]));
  Horizontal x(argv[1], argv[2], number(argv[3]), argv[4], 40000000);
  if(begin < x.geometry.long_window())
    throw std::runtime_error("permute after the first active tile");
  Word unique = 0, positions = 0;
  while(x.h < bound) {
    x.positions = x.h + 1 >= begin;
    bool next;
    if(x.h >= begin) {
      method.apply(x);
      unique += x.old.out.size();
      positions += x.counts.second;
      next = x.step<true>();
    } else {
      next = x.step();
    }
    if(!next || x.finish())
      throw std::runtime_error("comparison requires an open graph through the end of the block");
  }
  std::cout << method.picked << ',' << unique << ',' << positions << ',' << x.old.vertices.size() << ','
            << x.old.out.size() << ',' << x.counts.first << ',' << x.counts.second << '\n';
  return 0;
} catch(const Capacity& err) {
  std::cerr << err.what() << '\n';
  return 3;
} catch(const std::exception& err) {
  std::cerr << err.what() << '\n';
  return 2;
}
