#pragma once
// Local scratch formats. A frame is a state before testing any of its
// children. Rows are ten-bit values in even-20 mirror-to-edge order.
#include "../even20_records.hpp"
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <span>
#include <limits>
#include <numeric>
#include <iomanip>

namespace repr {
using namespace even20;
using U = std::uint32_t;
using Byte = std::uint8_t;
using Rows = std::span<const Row>;
using Clock = std::chrono::steady_clock;
constexpr U none = ~U(0);

inline double seconds(Clock::time_point from) {
  return std::chrono::duration<double>(Clock::now()-from).count();
}

inline std::string code(std::string f) {
  require(f=="A" || f=="B","expected family A or B");
  return f=="A" ? "7986-54" : "7927-243";
}
inline Record seed(std::string f) {
  return read_seed("experiments/frontier/search-results/engine/late/"+code(f)+".txt");
}
inline auto trials(std::string f) {
  return read_trials("build/wave/check-"+code(f)+".trials");
}
inline std::string scratch(std::string f) {
  static const std::string dir=[](){
    const char* e=std::getenv("REPRESENTATION_DIR");
    return std::string(e && *e?e:"build/representation");
  }();
  return dir+"/"+f;
}
template<class T> void save(const std::string& path, const std::vector<T>& v) {
  std::ofstream out;
  out.exceptions(std::ios::badbit|std::ios::failbit);
  out.open(path, std::ios::binary);
  out.write(reinterpret_cast<const char*>(v.data()), sizeof(T)*v.size());
  out.close();
}
template<class T> std::vector<T> load(const std::string& path) {
  std::ifstream in(path, std::ios::binary|std::ios::ate);
  require(in && in.tellg()>0 && in.tellg()%sizeof(T)==0, "missing or truncated scratch input");
  std::vector<T> v(std::size_t(in.tellg())/sizeof(T));
  in.seekg(0);
  in.read(reinterpret_cast<char*>(v.data()), sizeof(T)*v.size());
  require(bool(in), "incomplete input");
  return v;
}
inline Word mix(Word v) {
  v ^= v >> 30; v *= 0xbf58476d1ce4e5b9ULL;
  v ^= v >> 27; v *= 0x94d049bb133111ebULL;
  return v ^ (v >> 31);
}

// Preorder, with the interval [i,next) including all descendants.
// At depth 0 parent is the original trial index. Otherwise parent
// is an earlier frame. A lower-bound suffix (bound>0) can constrain
// a frame even when the first row has no skipped values.
enum Outcome : Byte {Dead, Live, Capped};
struct Node {
  U parent, next;
  std::array<U,5> dom;
  Row row, tried, cost, skip;
  Byte depth, status, bound, reserved;
  bool failed() const {return status==Dead && !bound;}
};
static_assert(sizeof(Node)==40);
struct Pool {
  std::vector<Row> data;
  Rows operator[](U id) const {return {data.data()+id+1, data[id]};}
};
struct Tape {
  std::vector<Trial> input;
  Pool pool;
  std::vector<Node> nodes;
  explicit Tape(std::string f) : input(trials(f)), pool{load<Row>(scratch(f)+".lists")},
      nodes(load<Node>(scratch(f)+".nodes")) {
    require(nodes.front().depth==0 && nodes.size()<none, "bad node file");
  }
  std::size_t roots() const {
    U i=0;
    for(; i<nodes.size() && nodes[i].depth!=0; ++i) {}
    require(i<nodes.size(),"missing roots");
    U count=0;
    while(i<nodes.size()) {
      const auto& v=nodes[i];
      require(v.depth==0 && v.parent==count && v.next>i && v.next<=nodes.size(),"bad root");
      ++count;
      i=v.next;
    }
    return count;
  }
  template<class Fn> void children(U i, Fn callback) const {
    for(U j=i+1; j<nodes[i].next; j=nodes[j].next)
      callback(j);
  }
  // The callback can use negative offsets from the cut pointer.
  template<class Fn> void scan(Fn callback) const {
    const Trial* trial=nullptr;
    std::array<Row,24+40> rows{};
    for(U i=0; i<nodes.size(); ++i) {
      const auto& v=nodes[i];
      if(!v.depth) {
        trial=&input[v.parent];
        std::copy_n(trial->path.begin(),24,rows.begin());
      } else rows[23+v.depth]=v.row;
      callback(i, rows.data()+24+v.depth, *trial);
    }
  }
  Window window(U i) const {
    Window w;
    for(int j=15;j>=0;--j) {
      const auto& n=nodes[i];
      if(!n.depth) {
        std::copy_n(input[n.parent].path.end()-j-1,j+1,w.begin());
        break;
      }
      w[j]=n.row;
      i=n.parent;
    }
    return w;
  }
};
} // namespace repr
