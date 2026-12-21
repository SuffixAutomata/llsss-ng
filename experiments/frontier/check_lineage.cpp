// Compare the compressed observer to literal sets of paths and windows.
#include "lineage.hpp"

#include <map>
#include <random>
#include <set>

using namespace rlife::llsss::rows;

template <class Value>
void check(std::mt19937& rng, unsigned p, int tile) {
  using Path = std::vector<Value>;
  using State = std::pair<unsigned, Path>;
  std::vector<Path> paths;
  auto window = [=](const Path& path, unsigned h) {
    return State{tile == 1 ? 0 : h%p, Path(path.begin()+h-2*p, path.begin()+h)};
  };
  Lineage<Value> tree(p, tile);
  auto add = [&](const Path& path) {
    tree.observe(path.data(), path.size());
    paths.push_back(path);
  };
  for(unsigned i = 0; i < 48; ++i) {
    Path path(2*p);
    if(i)
      path = paths[rng()%i];
    path.resize(2*p + rng()%(1 + path.size()-2*p));
    const auto h = 2*p + rng()%(7*p);
    while(path.size() < h)
      path.push_back(rng()%2 ? rng() : 0);
    if(i%3 == 1)
      path.resize(2*p + rng()%(1 + path.size()-2*p));
    if(i%3 == 2)
      path.insert(path.end(), 4*p, 0);
    add(path);
  }
  // Include duplicate records and a cross-depth hit on a different
  // path. The same window can have several distinct ancestors.
  Path a(2*p), b(2*p);
  a.push_back(1);
  b.push_back(2);
  b.push_back(3);
  for(unsigned j = 0; j < 2*p; ++j) {
    a.push_back(j);
    b.push_back(j);
  }
  add(a);
  add(a);
  add(b);
  const auto match = tree.matching(a);
  auto levels = tree.analyze();
  std::set<State> past;
  for(unsigned h = 2*p; h < levels.size(); ++h) {
    std::map<Path, unsigned> prefixes;
    std::set<State> keys;
    Word records = 0, active = 0, peak = 0, loops = 0, hit = 0, loop = 0, following = 0;
    for(const auto& path : paths) {
      if(path.size() < h)
        continue;
      ++active;
      following += a.size() >= h && std::equal(path.begin(), path.begin()+h, a.begin());
      records += path.size() == h;
      auto& volume = prefixes[Path(path.begin(), path.begin()+h)];
      peak = std::max(peak, Word{++volume});
      if(h < 3*p)
        continue;
      const auto key = window(path, h);
      keys.insert(key);
      bool own = false;
      for(unsigned j = 3*p; j < h; ++j)
        own |= key == window(path, j);
      loops += volume == 1 && own;
      if(path.size() == h) {
        hit += past.contains(key);
        loop += own;
      }
    }
    Word earlier = 0;
    for(const auto& key : keys)
      earlier += past.contains(key);
    past.insert(keys.begin(), keys.end());
    auto r = levels[h];
    if(match[h] != following || r.records != records || r.descendants != active || r.prefixes != prefixes.size() ||
       r.largest != peak || r.windows != keys.size() || r.earlier != earlier || r.loops != loops ||
       r.tip_earlier != hit || r.tip_loops != loop)
      throw std::logic_error("prefix or window count mismatch at depth " + std::to_string(h));
  }
}

int main() {
  std::mt19937 rng(47821);
  for(int i = 0; i < 32; ++i)
    for(unsigned p = 3; p <= 9; ++p) {
      check<Row>(rng, p, 1);
      check<WideRow>(rng, p, p == 9 ? 3 : p%2 ? 1 : 2);
    }
  std::cout << "448 mixed queues matched explicit ancestry and window sets\n";
}
