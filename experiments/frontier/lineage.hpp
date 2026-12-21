#pragma once

// Instrumented build only. Reconstruct all the distinct prefixes of
// the records in a checkpoint, including prefixes between saved cuts.
#include "rlife/row_cycle.hpp"

#include <cstdlib>
#include <fstream>
#include <iostream>

namespace rlife::llsss::rows {

template <class Value> class Lineage {
  // Compact prefix tree. An incoming edge names a slice of rows_.
  // The intervals [rank,rank+visits) are assigned in a second pass.
  struct Node {
    std::size_t first = 0;
    unsigned parent = 0, depth = 0, visits = 0, tips = 0, rank = 0;
  };
  std::vector<Node> nodes_{Node{}};
  std::vector<Value> rows_;
  std::unordered_map<Word, unsigned> next_;
  const unsigned period_, phase_;
  unsigned max_depth_ = 0;

  static Word link(unsigned node, Value v) { return (Word{node} << 32) | v; }

  struct Event {
    Word hash;
    unsigned depth, node;
  };
  // Hashes only accelerate grouping. Reconstruct every matching
  // window from the tree for exact comparisons, including the phase.
  auto state(Event e) const {
    std::array<Value, 2*Order::max_period+1> window{};
    window.back() = e.depth % phase_;
    unsigned left = 2*period_;
    while(left) {
      const auto& n = nodes_[e.node];
      const unsigned start = nodes_[n.parent].depth;
      const unsigned count = std::min(left, e.depth-start);
      left -= count;
      std::copy_n(rows_.data()+n.first+(e.depth-start-count), count, window.data()+left);
      e.node = n.parent;
      e.depth = start;
    }
    return window;
  }

public:
  Lineage(int p, int tile) : period_(p), phase_(tile == 1 ? 1 : p) {}

  void observe(const Value* path, std::size_t depth) {
    constexpr auto limit = std::numeric_limits<unsigned>::max();
    if(depth >= limit || nodes_.size() >= limit-2 || nodes_[0].visits >= limit)
      throw std::length_error("lineage index overflow");
    const auto h = static_cast<unsigned>(depth);
    max_depth_ = std::max(h, max_depth_);
    unsigned at = 0;
    ++nodes_[at].visits;
    while(nodes_[at].depth < h) {
      const unsigned d = nodes_[at].depth;
      const Word k = link(at, path[d]);
      auto [it, added] = next_.try_emplace(k, nodes_.size());
      const unsigned child = it->second;
      if(added) {
        nodes_.push_back({rows_.size(), at, h, 1});
        rows_.insert(rows_.end(), path+d, path+h);
        at = child;
        break;
      }
      auto& n = nodes_[child];
      const unsigned end = std::min(h, n.depth);
      const auto* stop = std::mismatch(path+d+1, path+end, rows_.data()+n.first+1).first;
      const auto common = static_cast<unsigned>(stop-path);
      if(common < n.depth) {
        // Split even when the new record ends inside the old edge.
        Node shared{n.first, at, common, n.visits};
        n.first += common-d;
        it->second = n.parent = static_cast<unsigned>(nodes_.size());
        at = n.parent;
        next_.emplace(link(at, rows_[n.first]), child);
        nodes_.push_back(shared);
      } else {
        at = child;
      }
      ++nodes_[at].visits;
    }
    ++nodes_[at].tips;
  }

  struct Level {
    Word records = 0, descendants = 0, prefixes = 0, largest = 0;
    Word windows = 0, earlier = 0, loops = 0, tip_earlier = 0, tip_loops = 0;
  };

  // Count paths that still follow a supplied trajectory. The caller
  // never uses this for ordering, partitioning or pruning.
  std::vector<Word> matching(const std::vector<Value>& reference) const {
    std::vector<Word> match(max_depth_+1);
    unsigned i = 0, h = 0;
    while(h < reference.size()) {
      auto edge = next_.find(link(i, reference[h]));
      if(edge == next_.end())
        break;
      i = edge->second;
      const auto& n = nodes_[i];
      for(auto j = n.first; h < n.depth && h < reference.size(); ++j) {
        if(reference[h] != rows_[j])
          return match;
        match[++h] = n.visits;
      }
    }
    return match;
  }

  std::vector<Level> analyze() {
    // After the initial period an active row is guaranteed. Skip
    // comparisons against the all-blank start and its partial tile.
    const unsigned first = 3*period_;
    next_.clear();
    next_.rehash(0);
    std::vector<Level> data(max_depth_+1);
    std::vector<unsigned> head(nodes_.size()), sibling(nodes_.size());
    std::vector<Event> events;
    std::size_t count = 0;
    for(unsigned i = 1; i < nodes_.size(); ++i) {
      const auto& n = nodes_[i];
      data[n.depth].records += n.tips;
      sibling[i] = head[n.parent];
      head[n.parent] = i;
      if(n.depth >= first)
        count += n.depth - std::max(nodes_[n.parent].depth, first-1);
    }
    events.reserve(count);
    std::vector<Value> path(max_depth_);
    std::vector<unsigned> todo{0};
    unsigned rank = 0;
    while(!todo.empty()) {
      const unsigned i = todo.back();
      todo.pop_back();
      auto& n = nodes_[i];
      n.rank = rank;
      rank += n.tips;
      for(unsigned j = head[i]; j; j = sibling[j])
        todo.push_back(j);
      const auto d = nodes_[n.parent].depth;
      for(unsigned h = d+1; h <= n.depth; ++h) {
        path[h-1] = rows_[n.first+h-1-d];
        auto& row = data[h];
        row.descendants += n.visits;
        ++row.prefixes;
        row.largest = std::max(row.largest, Word{n.visits});
        if(h < first)
          continue;
        Word key = h % phase_;
        for(unsigned j = h-2*period_; j < h; ++j)
          key = key * 0x9e3779b97f4a7c15ULL + path[j];
        events.push_back({key, h, i});
      }
    }
    if(rank != nodes_[0].visits || events.size() != count)
      throw std::logic_error("incomplete prefix tree");
    // Equal windows are sorted by the first descendant in DFS order.
    // Break ties by depth to visit each ancestor before its children.
    std::sort(events.begin(), events.end(), [&](Event a, Event b) {
      if(a.hash != b.hash)
        return a.hash < b.hash;
      auto x = state(a), y = state(b);
      if(x != y)
        return x < y;
      unsigned r = nodes_[a.node].rank, s = nodes_[b.node].rank;
      return r == s ? a.depth < b.depth : r < s;
    });
    std::vector<std::size_t> last(data.size(), count);
    for(std::size_t a = 0; a < count;) {
      auto b = a+1;
      unsigned earliest = events[a].depth;
      while(b < count && events[b].hash == events[a].hash && state(events[b]) == state(events[a])) {
        earliest = std::min(earliest, events[b].depth);
        ++b;
      }
      unsigned covered = 0;
      for(auto j = a; j < b; ++j) {
        const auto h = events[j].depth;
        const auto& n = nodes_[events[j].node];
        auto& row = data[h];
        if(last[h] != a) {
          ++row.windows;
          row.earlier += h > earliest;
          last[h] = a;
        }
        // Subtrees nest or are disjoint. If rank is still covered
        // then this very path has already seen this complete window.
        const bool loop = n.rank < covered;
        row.loops += loop;
        covered = std::max(covered, n.rank+n.visits);
        if(n.depth == h) {
          if(h > earliest)
            row.tip_earlier += n.tips;
          if(loop)
            row.tip_loops += n.tips;
        }
      }
      a = b;
    }
    return data;
  }

  void report() {
    std::vector<Word> match;
    if(auto file = std::getenv("RLIFE_FRONTIER_REFERENCE")) {
      std::ifstream in(file);
      std::vector<Value> path;
      for(Value v; in >> v;)
        path.push_back(v);
      if(!in.eof() || path.size() <= 2*period_)
        throw std::runtime_error("invalid reference trajectory");
      match = matching(path);
    }
    const auto data = analyze();
    for(unsigned h = 2*period_; h < data.size(); ++h) {
      const auto& r = data[h];
      std::cout << "lineage," << h << ',' << r.records << ',' << r.descendants << ',' << r.prefixes
                << ',' << r.largest << ',' << r.windows << ',' << r.earlier << ',' << r.loops
                << ',' << r.tip_earlier << ',' << r.tip_loops;
      if(!match.empty())
        std::cout << ',' << match[h];
      std::cout << '\n';
    }
  }
};
} // namespace rlife::llsss::rows
