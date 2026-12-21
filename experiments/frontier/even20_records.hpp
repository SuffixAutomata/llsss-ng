#pragma once

// Read the measured B36/S245 3c/8 even-20 queues without running a search.
// Only the 10-bit, explicit-domain XNRF format is accepted here.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <functional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace even20 {
using Row = std::uint16_t;
using Word = std::uint64_t;
using List = std::vector<Row>;
using Window = std::array<Row, 16>;
using Domains = std::array<List, 5>;

struct Record {
  Word block, index;
  List path, bound;
  Domains domain;
  Window window() const {
    Window w;
    std::copy_n(path.end()-16, 16, w.begin());
    return w;
  }
};

// Chronological extension of one input at 1898 to 1922, followed by a
// 40-row survival check. The probe length counts trials, not rows.
struct Trial {
  std::array<Row,24> path;
  Row probe;
  std::uint8_t alive,capped;
};
static_assert(sizeof(Trial)==52);

inline void require(bool ok, const char* message) {
  if(!ok)
    throw std::runtime_error(message);
}

inline std::vector<Trial> read_trials(const std::string& file) {
  std::ifstream in(file,std::ios::binary|std::ios::ate);
  require(in && in.tellg()>0 && in.tellg()%sizeof(Trial)==0,"invalid trial file");
  std::vector<Trial> data(in.tellg()/sizeof(Trial));
  in.seekg(0);
  in.read(reinterpret_cast<char*>(data.data()),sizeof(Trial)*data.size());
  require(bool(in),"incomplete trials");
  for(std::size_t i=0; i<data.size(); ++i) {
    const auto& t=data[i];
    if(i)
      require(data[i-1].path<t.path,"non-lexical or repeated path");
    require(t.capped<=t.alive && t.alive<=1 && t.probe<=8192 && (!t.capped || t.probe==8192),
            "invalid probe record");
    for(auto x:t.path)
      require(x<1024,"invalid row");
  }
  return data;
}

// Compact text input for a single replay. Earlier history is unused.
inline Record read_seed(const std::string& file) {
  std::ifstream in(file);
  Record r{};
  unsigned h=0;
  in>>r.block>>r.index>>h;
  require(in && h==1898,"expected an even-20 root at 1898");
  r.path.resize(16);
  auto read=[&](List& rows) {
    for(Row& x:rows) {
      unsigned v;
      require((in>>v) && v<1024,"invalid seed row");
      x=v;
    }
  };
  read(r.path);
  for(auto* rows : {&r.bound,&r.domain[0],&r.domain[1],&r.domain[2],&r.domain[3],&r.domain[4]}) {
    unsigned len;
    require((in>>len) && len<=1024,"invalid seed length");
    rows->resize(len);
    read(*rows);
    if(rows==&r.bound)
      require(len<=40,"invalid lower bound");
    else
      require(len && std::is_sorted(rows->begin(),rows->end()) &&
              std::adjacent_find(rows->begin(),rows->end())==rows->end(),"invalid row domain");
  }
  require((in>>std::ws).eof(),"trailing seed data");
  return r;
}

template<class Visit>
void read_queue(const std::string& file, Visit visit) {
  static_assert(std::endian::native == std::endian::little);
  std::ifstream in(file, std::ios::binary);
  require(bool(in), "cannot open checkpoint");
  std::string header(4096, 0);
  in.read(header.data(), header.size());
  auto p = header.find("XNRF");
  require(p != std::string::npos, "missing packed frontier");
  in.clear();
  in.seekg(p+4+8+8);
  std::array<char,9> restricted;
  in.read(restricted.data(), restricted.size());
  require(std::ranges::all_of(restricted, [](auto c){return !c;}), "expected open search");
  in.seekg(5*4+6*8, std::ios::cur);
  auto word = [&]() {
    Word w;
    in.read(reinterpret_cast<char*>(&w), sizeof(w));
    require(bool(in), "incomplete checkpoint");
    return w;
  };
  const Word blocks = word();
  Record r;
  std::vector<Word> data;
  for(Word b=1; b<=blocks; ++b) {
    const Word n = word();
    require(n >= 3 && n <= (1U<<26), "bad block size");
    data.resize(n);
    in.read(reinterpret_cast<char*>(data.data()), 8*n);
    require(bool(in), "incomplete packed block");
    const auto h = data[0], entries = data[1];
    require(h>=16 && h<=(1U<<24) && entries<=n, "bad height or count");
    r.path.resize(h);
    r.block = b;
    Word pos=2;
    for(Word i=0; i<entries; ++i) {
      r.index = i;
      const auto head = data.at(pos++);
      const auto shared = head & ((Word{1}<<56)-1);
      require((head>>63) && shared<h && (i || !shared), "expected packed paths");
      Word j = 0;
      auto next = [&]() -> Row {
        auto f = j++;
        return (data.at(pos+f/6)>>(10*(f%6))) & 1023;
      };
      std::generate(r.path.begin()+shared, r.path.end(), std::ref(next));
      r.bound.resize((head>>56)&127);
      std::ranges::generate(r.bound, std::ref(next));
      for(auto& rows : r.domain) {
        rows.resize(next()+1);
        std::ranges::generate(rows, std::ref(next));
        require(std::is_sorted(rows.begin(), rows.end()), "unsorted saved domain");
      }
      pos += (j+5)/6;
      visit(r);
    }
    require(pos==n, "wrong number of packed fields");
  }
}
} // namespace even20
