// Experimental @bg search with one graph for all horizontal positions.
// Usage: width_graph RULE GEOMETRY WIDTH LEFT FLAT_LIMIT [ARC_CAP]
// Right boundary = background. Emit physical phases of a first hit.
// Optional --positions reports appearances across individual columns.
// --order FIRST PERMUTATION reorders a block (e.g. --order 17 23405716).
// --profile FIRST measures row subsets in [FIRST, FLAT_LIMIT).
#include "width_engine.hpp"

int main(int argc, char** argv) try {
  if(argc < 6)
    throw std::runtime_error("width_graph RULE GEOMETRY WIDTH LEFT FLAT_LIMIT [ARC_CAP] "
                             "[--positions] [--order FIRST PERMUTATION | --profile FIRST]");
  unsigned cap = 40000000, begin = 0;
  const auto bound = number(argv[5]);
  std::string_view digits;
  bool profile = false, positions = false;
  for(int i = 6; i < argc; ++i) {
    const std::string_view arg = argv[i];
    if(arg == "--positions") {
      positions = true;
    } else if(arg == "--order" && i + 2 < argc && !begin) {
      begin = number(argv[++i]);
      digits = argv[++i];
      if(!begin || digits.empty() || begin > bound || digits.size() > bound - begin)
        throw std::runtime_error("the permutation must fit within the requested bound");
    } else if(arg == "--profile" && i + 1 < argc && !begin) {
      begin = number(argv[++i]);
      if(!begin || begin >= bound || bound - begin > 16)
        throw std::runtime_error("profile a block of 1..16 rows");
      profile = true;
    } else if(i == 6) {
      cap = number(arg);
    } else {
      throw std::runtime_error("invalid width_graph arguments");
    }
  }
  Horizontal x(argv[1], argv[2], number(argv[3]), argv[4], cap);
  if(begin && begin < x.geometry.long_window())
    throw std::runtime_error("profile or permute after the first active tile");
  if(!digits.empty())
    x.order.set(x.geometry, x.left, begin, digits);
  const auto t = std::chrono::steady_clock::now();
  while(x.h < bound) {
    if(profile && x.h == begin) {
      x.profile(begin, bound - begin);
      return 0;
    }
    x.positions = positions || (profile && x.h + 1 == begin);
    if(!x.step()) {
      std::cout << "exhausted " << x.h + 1 << '\n';
      return 0;
    }
    const auto elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
    std::cerr << "graph," << x.h << ',' << x.old.vertices.size() << ',' << x.old.out.size() << ',' << elapsed;
    if(positions)
      std::cerr << ',' << x.counts.first << ',' << x.counts.second;
    std::cerr << '\n';
    if(!profile && x.finish())
      return 0;
  }
  std::cout << "halt " << x.h << '\n';
  return 0;
} catch(const std::exception& e) {
  std::cerr << e.what() << '\n';
  return 2;
}
