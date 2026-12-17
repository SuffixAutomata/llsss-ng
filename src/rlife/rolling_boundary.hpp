#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace rlife::llsss {

// Reduced ordered multi-valued decision diagram of complete rolling windows.
// Each layer consumes one letter. The first is a pair of columns and each
// subsequent letter is the next column, since the other one overlaps.
// A word has a fixed length for the lifetime of a search.
class RollingBoundary {
public:
  using Id = std::uint32_t;
  using Arc = std::pair<Id, Id>;
  using Node = std::vector<Arc>;
  static constexpr Id empty = 0;
  static constexpr Id terminal = 1;

  // These are work and storage estimates, independent of the RSS cap. A
  // caller catching Limit forgets the diagram and leaves the tries alone.
  struct Limit {};
  static constexpr std::size_t max_units = 8U * 1024 * 1024;
  static constexpr std::size_t max_steps = 4U * 1024 * 1024;

  RollingBoundary() = default;
  RollingBoundary(const RollingBoundary&) = delete;
  RollingBoundary& operator=(const RollingBoundary&) = delete;
  RollingBoundary(RollingBoundary&&) = default;
  RollingBoundary& operator=(RollingBoundary&&) = default;

  void start_sample() { steps_ = 0; }
  [[nodiscard]] Id root() const { return root_; }
  [[nodiscard]] std::size_t nodes() const { return nodes_.size(); }
  [[nodiscard]] std::size_t units() const { return units_; }
  [[nodiscard]] std::uint64_t count(Id id) const { return counts_.at(id); }

  Id letter(const std::vector<std::uint8_t>& path, std::size_t window, bool first) {
    std::string word(reinterpret_cast<const char*>(path.data() + path.size() - window), window);
    if(!first)
      for(auto& c : word)
        c = 4 | (c & 1);
    auto [it, added] = alphabet_.try_emplace(std::move(word), static_cast<Id>(alphabet_.size()));
    if(added) {
      units_ += 20 + (window + 3) / 4;
      charge(1);
    }
    return it->second;
  }

  [[nodiscard]] Id next(Id state, Id symbol) const {
    if(state == empty)
      return empty;
    if(state == terminal)
      throw std::logic_error("incomplete rolling word");
    const auto& arcs = *by_id_[state];
    const auto it = std::lower_bound(arcs.begin(), arcs.end(), Arc{symbol, 0});
    return it != arcs.end() && it->first == symbol ? it->second : empty;
  }

  struct Vertex {
    Id symbol = 0;
    bool witness = false;
    std::vector<Id> children;
  };

  struct Layer {
    std::vector<Vertex> vertices;
    std::vector<std::uint8_t> keep;
    std::unordered_map<std::uint64_t, Id> memo;
  };

  // Product of an old, position-dependent slice graph and the reached
  // language. Keep one witnessed path per new word. Projecting back to
  // vertex bits may also keep other paths, which is safe.
  struct Difference {
    RollingBoundary& dd;
    std::vector<Layer> graph;

    Id apply(bool seen) {
      std::vector<Id> roots(graph.front().vertices.size());
      std::iota(roots.begin(), roots.end(), 0);
      for(std::size_t i = 0; i < graph.size(); ++i) {
        const auto& table = graph[i].vertices;
        graph[i].keep.resize(table.size());
        auto order = [&](std::vector<Id>& ids) {
          std::sort(ids.begin(), ids.end(), [&](Id a, Id b) {
            if(table[a].symbol != table[b].symbol)
              return table[a].symbol < table[b].symbol;
            return a < b;
          });
        };
        if(i == 0)
          order(roots);
        else
          for(auto& v : graph[i - 1].vertices)
            order(v.children);
      }
      const auto added = select(0, roots, dd.root_, seen);
      dd.root_ = dd.unite(dd.root_, added);
      return added;
    }

  private:
    // For siblings with the same letter, subtract both earlier heights
    // and the suffix languages accepted via previous sibling choices.
    Id select(std::size_t i, const std::vector<Id>& candidates, Id old, bool seen) {
      const auto& vertices = graph[i].vertices;
      Node out;
      for(std::size_t k = 0; k < candidates.size();) {
        const auto symbol = vertices[candidates[k]].symbol;
        const auto past = dd.next(old, symbol);
        Id fresh = empty;
        do {
          const auto blocked = dd.unite(past, fresh);
          const auto extension = visit(i, candidates[k++], blocked, seen);
          fresh = dd.unite(fresh, extension);
        } while(k < candidates.size() && vertices[candidates[k]].symbol == symbol);
        if(fresh != empty)
          out.emplace_back(symbol, fresh);
      }
      return dd.intern(std::move(out));
    }

    Id visit(std::size_t i, Id v, Id old, bool seen) {
      auto& layer = graph[i];
      const auto& vertex = layer.vertices[v];
      seen |= vertex.witness;
      // The unit budget bounds all diagram IDs well below 2^31.
      const auto key = (std::uint64_t{v} << 32) | (std::uint64_t{old} << 1) | seen;
      if(const auto it = layer.memo.find(key); it != layer.memo.end())
        return it->second;
      dd.charge(10 + vertex.children.size());
      const auto answer = i + 1 == graph.size() ? (seen && old == empty ? terminal : empty)
                                                : select(i + 1, vertex.children, old, seen);
      layer.memo.emplace(key, answer);
      if(answer != empty)
        layer.keep[v] = 1;
      return answer;
    }
  };

private:
  struct Hash {
    std::size_t operator()(const Node& node) const noexcept {
      std::uint64_t h = 0x9876543210ULL;
      for(auto [v, id] : node)
        h = (h ^ ((std::uint64_t{v} << 32) | id)) * 0x9e3779b97f4a7c15ULL;
      return h ^ (h >> 32);
    }
  };

  // Pointers to unordered_map elements survive rehash. Equality compares
  // every letter and child, independently of the choice of hash function.
  std::unordered_map<std::string, Id> alphabet_;
  std::unordered_map<Node, Id, Hash> nodes_;
  std::vector<const Node*> by_id_{nullptr, nullptr};
  std::vector<std::uint64_t> counts_{0, 1};
  std::unordered_map<std::uint64_t, Id> unions_;
  Id root_ = empty;
  std::size_t units_ = 0, steps_ = 0;

  void charge(std::size_t amount) {
    steps_ += amount;
    if(steps_ > max_steps || units_ > max_units)
      throw Limit{};
  }

  Id intern(Node&& key) {
    if(key.empty())
      return empty;
    charge(key.size());
    auto [it, added] = nodes_.try_emplace(std::move(key), static_cast<Id>(by_id_.size()));
    if(added) {
      by_id_.push_back(&it->first);
      units_ += 24 + 2 * it->first.capacity();
      std::uint64_t total = 0;
      for(const auto& arc : it->first)
        total += std::min(counts_[arc.second], std::numeric_limits<std::uint64_t>::max() - total);
      counts_.push_back(total);
    }
    return it->second;
  }

  Id unite(Id a, Id b) {
    if(a == empty || a == b)
      return b;
    if(b == empty)
      return a;
    if(a == terminal || b == terminal)
      throw std::logic_error("incompatible rolling words");
    if(a > b)
      std::swap(a, b);
    const auto key = (std::uint64_t{a} << 32) | b;
    if(auto it = unions_.find(key); it != unions_.end())
      return it->second;
    const auto& x = *by_id_[a];
    const auto& y = *by_id_[b];
    charge(x.size() + y.size());
    Node result;
    result.reserve(x.size() + y.size());
    auto u = x.begin(), v = y.begin();
    while(u != x.end() || v != y.end()) {
      if(v == y.end() || (u != x.end() && u->first < v->first)) {
        result.push_back(*u++);
      } else if(u == x.end() || v->first < u->first) {
        result.push_back(*v++);
      } else {
        result.emplace_back(u->first, unite(u->second, v->second));
        ++u;
        ++v;
      }
    }
    const auto id = intern(std::move(result));
    unions_.emplace(key, id);
    units_ += 10;
    return id;
  }
};

} // namespace rlife::llsss
