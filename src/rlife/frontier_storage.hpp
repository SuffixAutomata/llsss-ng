#pragma once

#include <bit>
#include <cstdint>
#include <stdexcept>
#include <vector>

#ifdef RLIFE_ZSTD
#if __has_include(<zstd.h>)
#include <zstd.h>
#else
// Stable one-shot C API, also usable with the Linux runtime package.
extern "C" {
unsigned ZSTD_isError(std::size_t);
std::size_t ZSTD_compressBound(std::size_t);
std::size_t ZSTD_compress(void*, std::size_t, const void*, std::size_t, int);
std::size_t ZSTD_decompress(void*, std::size_t, const void*, std::size_t);
}
#endif
#endif

namespace rlife::llsss {

// The first two words remain accessible to the controller, partition
// planner and status writer. A literal block's first record must have
// zero shared rows, so its header cannot equal the frame marker.
// Each frame codes only its own little-endian words, without a dictionary.
class FrontierStorage {
  using Word = std::uint64_t;
  using Block = std::vector<Word>;
  static constexpr Word marker = ~Word{0};
  static constexpr std::size_t max_words = 8U << 20;
  Block scratch;

public:
  static void require_codec() {
#ifdef RLIFE_ZSTD
    if constexpr(std::endian::native != std::endian::little)
      throw std::runtime_error("compressed frontier blocks require a little-endian host");
#else
    throw std::runtime_error("compressed frontier blocks require a build with RLIFE_ZSTD enabled");
#endif
  }

  static bool packed(const Block& b) {
    return b.size() >= 3 && b[2] == marker;
  }

  static std::size_t words(const Block& b) {
    if(!packed(b))
      return b.size();
    if(b.size() < 6 || b[3] <= b.size() || b[3] > max_words ||
       b[4] <= (b.size()-6)*8 || b[4] > (b.size()-5)*8)
      throw std::runtime_error("invalid compressed frontier block dimensions");
    return b[3];
  }

  // Small donations and incompressible blocks stay literal. Never keep
  // compressBound() bytes of capacity per block in the inactive queue.
  void pack(Block& b) {
#ifdef RLIFE_ZSTD
    if(b.size() < 32 || b.size() > max_words || packed(b))
      return;
    const auto bytes = 8*(b.size()-2);
    scratch.resize(5 + (ZSTD_compressBound(bytes)+7)/8);
    auto n = ZSTD_compress(scratch.data()+5, 8*(scratch.size()-5), b.data()+2, bytes, 1);
    if(ZSTD_isError(n))
      throw std::runtime_error("failed to compress frontier block");
    const auto size = 5+(n+7)/8;
    if(size >= b.size())
      return;
    scratch[0] = b[0];
    scratch[1] = b[1];
    scratch[2] = marker;
    scratch[3] = b.size();
    scratch[4] = n;
    if(n%8)
      scratch[size-1] &= (Word{1} << (8*(n%8))) - 1;
    Block(scratch.begin(), scratch.begin()+size).swap(b);
#else
    (void)b;
    require_codec();
#endif
  }

  static void unpack(const Block& b, Block& out) {
#ifdef RLIFE_ZSTD
    const auto size = words(b);
    if(!packed(b))
      throw std::logic_error("expected compressed frontier block");
    out.resize(size);
    out[0] = b[0];
    out[1] = b[1];
    const auto bytes = (size-2)*8;
    const auto n = ZSTD_decompress(out.data()+2, bytes, b.data()+5, b[4]);
    if(ZSTD_isError(n) || n != bytes || packed(out))
      throw std::runtime_error("failed to restore frontier block");
#else
    (void)b;
    (void)out;
    require_codec();
#endif
  }
};

} // namespace rlife::llsss
