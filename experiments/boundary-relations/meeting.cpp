// Build two independent width graphs and intersect their rolling windows.
// The backward graph admits zero padding before the ship's last activity.
#include "width_engine.hpp"

#include <unordered_set>

namespace {

struct Meet {
  Horizontal front, rear;
  const unsigned target, start, mask;
  const Id cap;

  Meet(const std::string& rule, const std::string& geometry, unsigned width, const std::string& left, unsigned bound, Id cap)
      : front(rule, geometry, width, left, cap), rear(rule, geometry, width, left, cap), target(bound),
        start(front.start), mask(static_cast<Id>((Word{1} << start) - 1)), cap(cap) {
    if(front.geometry.diagonal() || front.tile != 1 || !front.geometry.displacement ||
       front.geometry.displacement >= front.geometry.period || start > 16 || target < 2 * start + 1 ||
       target > 4096 || cap > 100000000)
      throw std::invalid_argument("need coprime orthogonal motion 0 < k < p <= 8, 4p+1 <= H <= 4096, cap <= 100M");

    // W = p*y+k*t. Reverse W and reflect y. The successor equation
    // now reads k rows earlier than its center. Time still runs forward.
    rear.geometry.displacement *= -1;
    rear.geometry.w_time *= -1;
    rear.ca.build(rear.geometry, rear.rule, rear.left, EdgeMode::Background);
    for(auto* x : {&front, &rear}) {
      x->symmetric = false; // materialize both lists for the product
      const auto& seed = x->old.vertices.front();
      x->old.out[0] = Arc(0, x->active(seed, seed, x->h));
      x->old.in = x->old.out;
    }
  }

  // Both caches put the most recently assigned cell in the low bit.
  Id reversed(Id x) const {
    Id result = 0;
    for(unsigned i = 0; i < start; ++i, x >>= 1)
      result = (result << 1) | (x & 1);
    return result;
  }

  bool build(Id additional) {
    if(additional != nil && additional > target - start - 1)
      throw std::invalid_argument("reverse extension leaves no first active row");
    while(front.h + rear.h < target + start) {
      // Always start with the first active forward row. In auto mode
      // grow the smaller graph until there are 2p overlapping rows.
      const bool back = front.h > start &&
          (additional == nil ? rear.old.out.size() < front.old.out.size() : rear.h < start + additional);
      auto& x = back ? rear : front;
      if(!(back ? x.step<false, false>() : x.step()))
        return false;
      std::cerr << (back ? "rear" : "front") << ',' << x.h << ',' << x.old.vertices.size()
                << ',' << x.old.out.size() << '\n';
    }
    return true;
  }

  struct Pair {
    Id front, rear, next;
    bool witness;
  };
  std::vector<Pair> pairs;

  // Independently recheck every full, physical rule equation.
  void check(const Board& board) const {
    const unsigned p = start / 2, step = front.geometry.displacement;
    for(unsigned h = start; h < board.size(); ++h) {
      const auto width = board[h].size();
      if(board[h][width - 1] || board[h][width - 2])
        throw std::logic_error("right boundary");
      if((front.left == EdgeMode::Background && (board[h][0] || board[h][1])) ||
         (front.left == EdgeMode::Even && board[h][0] != board[h][1]))
        throw std::logic_error("left boundary");
      for(unsigned i = 0; i < width; ++i) {
        unsigned code = board[h - p + step][i] << 9;
        for(unsigned y = 0; y < 3; ++y) {
          const auto& row = board[h - (2 - y) * p];
          for(unsigned j = 0; j < 3; ++j) {
            auto x = i + j - 1;
            if(!i && !j)
              x = front.left == EdgeMode::Odd ? 1 : front.left == EdgeMode::Even ? 2 : 0;
            if(x < width)
              code |= row[x] << (3 * y + j);
          }
        }
        if(!front.rule.accepts(code))
          throw std::logic_error("inconsistent CA equation");
      }
    }
  }

  void output(Id first) const {
    Board board(target, std::vector<Byte>(front.limit + 2));
    unsigned pos = 0;
    for(Id k = first; k != nil; k = pairs[k].next, ++pos) {
      if(pos > front.limit)
        throw std::logic_error("product exceeded requested width");
      for(bool back : {false, true}) {
        auto& x = back ? rear : front;
        Id v = back ? pairs[k].rear : pairs[k].front;
        for(unsigned h = x.h; h > 0; --h) {
          const auto code = h > start ? x.parents[h - 1 - start][v] : 0;
          const auto q = back ? target - h : h - 1;
          for(unsigned j = 0; j < 2; ++j) {
            auto& cell = board[q][pos + j];
            const auto bit = (code >> (1 - j)) & 1;
            if(((pos > 0 && !j) || (back && q < front.h)) && cell != bit)
              throw std::logic_error("inconsistent product overlap");
            cell = bit;
          }
          v = code >> 2;
        }
      }
    }
    auto blank = [](const auto& row) { return std::ranges::all_of(row, [](auto c) { return !c; }); };
    if(blank(board[start]) || !std::all_of(board.begin(), board.begin() + start, blank))
      throw std::logic_error("missing first active tile");
    while(blank(board.back()))
      board.pop_back();
    board.resize(board.size() + start, std::vector<Byte>(front.limit + 2));
    if(board.size() > target)
      throw std::logic_error("unclosed ending");
    check(board);
    const auto image = render_phase_montage(front.geometry, board, front.left, EdgeMode::Background);
    std::cout << "completion " << board.size() << '\n';
    for(const auto& row : image) {
      for(auto x : row)
        std::cout << (x ? '#' : '.');
      std::cout << '\n';
    }
  }

  bool match() {
    const auto& f = front.old;
    const auto& r = rear.old;
    std::vector<Id> head(mask + 1, nil), next;
    std::unordered_set<Word> seen;
    Word work = 0;
    auto charge = [&](Word n) {
      if((work += n) > std::max<Word>(10000000, Word{cap} * 32))
        throw Capacity("product work cap");
    };
    auto add = [&](Id a, Id b, Id origin, bool hit) {
      hit |= f.vertices[a].witness;
      const Word key = (Word{a} << 25) | (b << 1) | hit;
      if(seen.insert(key).second) {
        if(pairs.size() >= cap)
          throw Capacity("product size cap");
        pairs.push_back({a, b, origin, hit});
      }
    };
    add(0, 0, nil, false);
    Id begin = 0;
    for(unsigned d = 0; d <= front.limit && begin < pairs.size(); ++d) {
      const Id end = pairs.size();
      std::cerr << "product," << d << ',' << end << ',' << work << '\n';
      for(Id id = begin; id < end; ++id) {
        auto [a, b, child, hit] = pairs[id];
        if(hit && f.vertices[a].left && r.vertices[b].left) {
          output(id);
          return true;
        }
        if(d == front.limit)
          continue;
        // At the seed both columns are blank. Thereafter the shared
        // column already agrees. Match just the new column on the left.
        const Id lo = f.vertices[a].reverse, hi = f.end(a, true);
        const Id lo2 = r.vertices[b].reverse, hi2 = r.end(b, true);
        charge(hi - lo + hi2 - lo2);
        next.resize(hi - lo);
        for(auto j = lo; j < hi; ++j) {
          auto label = f.vertices[f.in[j].to()].a & mask;
          next[j - lo] = std::exchange(head[label], j);
        }
        for(auto k = lo2; k < hi2; ++k) {
          auto right = r.in[k].to();
          auto label = reversed(r.vertices[right].a);
          for(auto j = head[label]; j != nil; j = next[j - lo]) {
            charge(1);
            add(f.in[j].to(), right, id, hit);
          }
        }
        for(auto j = lo; j < hi; ++j)
          head[f.vertices[f.in[j].to()].a & mask] = nil;
      }
      begin = end;
    }
    return false;
  }
};

} // namespace

int main(int argc, char** argv) try {
  if(argc < 6 || argc > 8)
    throw std::invalid_argument("meeting RULE GEOMETRY WIDTH LEFT FLAT_LIMIT [auto|REVERSE_EXTRA] [CAP]");
  auto h = number(argv[5]);
  auto rows = argc < 7 || std::string_view(argv[6]) == "auto" ? nil : number(argv[6]);
  auto cap = argc == 8 ? number(argv[7]) : 4000000U;
  Meet m(argv[1], argv[2], number(argv[3]), argv[4], h, cap);
  if(!m.build(rows) || !m.match())
    std::cout << "bounded " << h << '\n';
  return 0;
} catch(const Capacity& err) {
  std::cerr << err.what() << '\n';
  return 3;
} catch(const std::exception& err) {
  std::cerr << err.what() << '\n';
  return 2;
}
