#pragma once

#include "boundary_relation.hpp"
#include "indexed_executor.hpp"
#include "succinct_slice_tree.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <utility>
#include <vector>

namespace rlife::llsss {

namespace detail {

template <class Action> void boundary_tasks(std::size_t count, int workers, Action action) {
  if(workers <= 1 || count < 4) {
    for(std::size_t i = 0; i < count; ++i)
      action(i);
    return;
  }
  execute_indexed_tasks(count, workers, &action, [](void* ctx, std::size_t i, std::size_t) {
    (*static_cast<Action*>(ctx))(i);
  });
}

// During one sweep every worker only sets bits. Consumption always follows
// the barrier at the end of the adjacency walk.
template <class Word> inline void merge_states(Word& dst, Word bits) {
  if(bits == 0)
    return;
  std::atomic_ref<Word> cell(dst);
  if((cell.load(std::memory_order_relaxed) & bits) != bits)
    cell.fetch_or(bits, std::memory_order_relaxed);
}

} // namespace detail

template <unsigned K> struct BoundaryReach {
  using State = typename BoundaryRelation<K>::State;
  State normal = 0;
  State witness = 0;
  bool operator==(const BoundaryReach&) const = default;
};

// The only leaves which may need two distinct answers are those with
// no local witness in the first tile. They share the all-zero prefix and
// come first in the trie. For large states, allocate the second 64-bit
// mask only in this interval. Small messages fit in two or four bytes.
template <unsigned K> class BoundaryPlane {
  using Reach = BoundaryReach<K>;
  using State = typename Reach::State;
  std::vector<std::conditional_t<K == 3, State, Reach>> data_;
  std::unique_ptr<State[], decltype(&std::free)> witness_{nullptr, std::free};
  std::size_t plain_ = 0;

public:
  BoundaryPlane() = default;
  BoundaryPlane(std::size_t n, std::size_t plain) : data_(n), plain_(plain) {
    if(plain > n)
      throw std::logic_error("invalid local witness interval");
    if constexpr(K == 3) {
      // Many pages receive no ORs. calloc can provide zero pages lazily.
      witness_.reset(static_cast<State*>(std::calloc(plain, sizeof(State))));
      if(plain && !witness_)
        throw std::bad_alloc{};
    }
  }

  [[nodiscard]] std::size_t size() const { return data_.size(); }

  [[nodiscard]] Reach operator[](std::size_t i) const {
    if constexpr(K == 3)
      return {data_[i], i < plain_ ? witness_[i] : data_[i]};
    else
      return data_[i];
  }

  void set(std::size_t i, Reach value) {
    if constexpr(K == 3) {
      data_[i] = value.normal;
      if(i < plain_)
        witness_[i] = value.witness;
    } else {
      data_[i] = value;
    }
  }

  void merge_normal(std::size_t i, State bits) {
    if constexpr(K == 3)
      detail::merge_states(data_[i], bits);
    else
      detail::merge_states(data_[i].normal, bits);
  }

  void merge_witness(std::size_t i, State bits) {
    if constexpr(K == 3) {
      if(i < plain_)
        detail::merge_states(witness_[i], bits);
    } else {
      detail::merge_states(data_[i].witness, bits);
    }
  }

  void mark_local() {
    if constexpr(K < 3)
      for(auto k = plain_; k < size(); ++k)
        data_[k].witness = data_[k].normal;
  }
};

// During the right-to-left pass only the new plane needs random writes.
// Save each finished plane until the opposite pass visits it.
// The three-row case has many repeated pairs of 64-bit masks. Intern them
// in independent small pages, checking both masks on every hash match.
template <unsigned K> class BoundaryArchive {
  using Reach = BoundaryReach<K>;
  // Each page has at most 2^14 two-word entries. A code stores a
  // 15-bit word offset and a high bit indicating a distinct second word.
  static constexpr std::size_t block = 16384;
  BoundaryPlane<K> raw_;
  std::vector<std::uint16_t> codes_;
  std::vector<std::vector<std::uint64_t>> pages_;

  static std::size_t hash(Reach x) {
    auto h = std::rotl(std::uint64_t{x.normal}, 9) * 0x9e3779b97f4a7c15ULL;
    h = std::rotl(h ^ x.witness, 11) * 0xbf58476d1ce4e5b9ULL;
    return (h ^ (h >> 32)) & (block * 2 - 1);
  }

  void encode_page(const BoundaryPlane<K>& plane, std::size_t page) {
    std::array<std::uint16_t, block * 2> slots{};
    std::array<std::uint16_t, block> source;
    const auto first = page * block;
    auto* codes = codes_.data() + first;
    const auto count = std::min(block, plane.size() - first);
    unsigned length = 0, words = 0;
    for(unsigned i = 0; i < count; ++i) {
      const auto value = plane[first + i];
      auto slot = hash(value);
      while(slots[slot] && plane[first + source[slots[slot] - 1]] != value)
        slot = (slot + 1) & (block * 2 - 1);
      if(!slots[slot]) {
        source[length] = i;
        slots[slot] = ++length;
        const bool distinct = value.normal != value.witness;
        codes[i] = words | (distinct << 15);
        words += 1 + distinct;
      } else {
        codes[i] = codes[source[slots[slot] - 1]];
      }
    }
    auto& values = pages_[page];
    values.reserve(words);
    for(unsigned i = 0; i < length; ++i) {
      const auto value = plane[first + source[i]];
      values.push_back(value.normal);
      if(value.normal != value.witness)
        values.push_back(value.witness);
    }
  }

public:
  [[nodiscard]] std::size_t size() const { return K <= 2 ? raw_.size() : codes_.size(); }

  [[nodiscard]] Reach operator[](std::size_t i) const {
    if constexpr(K <= 2) {
      return raw_[i];
    } else {
      const auto code = codes_[i];
      const auto* values = pages_[i / block].data() + (code & 0x7fffU);
      return {values[0], values[code >> 15]};
    }
  }

  void encode(BoundaryPlane<K> data, int workers) {
    if constexpr(K <= 2) {
      raw_ = std::move(data);
    } else {
      codes_.resize(data.size());
      pages_.resize((data.size() + block - 1) / block);
      detail::boundary_tasks(pages_.size(), workers, [&](std::size_t page) { encode_page(data, page); });
    }
  }

  void release() { *this = BoundaryArchive{}; }
};

// Convert final pair states to raw child labels in chronological order.
// The two nibbles on a parent are projections of the supported prefix and
// suffix masks. Empty groups have no parent in the compacted trie.
template <unsigned K> class BoundaryTail {
  using Page = SuccinctSliceTree::ExtensionPage<K>;
  using Word = std::uint64_t;
  static constexpr std::size_t block = 8192;
  std::vector<Page> pages_;

  static unsigned fold(Word v) {
    v |= v >> 1;
    v |= v >> 2;
#if defined(__BMI2__)
    return _pext_u64(v, 0x1111111111111111ULL);
#else
    unsigned result = 0;
    for(unsigned i = 0; i < 16; ++i)
      result |= ((v >> (4 * i)) & 1U) << i;
    return result;
#endif
  }

  static void emit(Page& page, unsigned level, Word prefix, Word suffix) {
    auto& dst = page.clauses[level];
    auto live = prefix | suffix;
    while(live) {
      const auto shift = std::countr_zero(live) & ~3U;
      dst.push_back(((prefix >> shift) & 15U) | (((suffix >> shift) & 15U) << 4));
      live &= ~(Word{15} << shift);
    }
  }

public:
  // Transpose the bit index a0 a1 a2 b0 b1 b2 to a0 b0 a1 b1 a2 b2.
  static constexpr Word chronological(Word x) {
    if constexpr(K == 1) {
      return x;
    } else if constexpr(K == 2) {
      const auto swap = (x ^ (x >> 2)) & 0x0c0cU;
      return x ^ swap ^ (swap << 2);
    } else {
      auto swap = (x ^ (x >> 6)) & 0x00cc00cc00cc00ccULL;
      x ^= swap ^ (swap << 6);
      swap = (x ^ (x >> 4)) & 0x00f000f000f000f0ULL;
      x ^= swap ^ (swap << 4);
      swap = (x ^ (x >> 8)) & 0x0000ff000000ff00ULL;
      return x ^ swap ^ (swap << 8);
    }
  }

  void collect(BoundaryPlane<K>& left, const BoundaryArchive<K>& right, PackedTags& keep, Word first, int workers) {
    left.mark_local();
    // Align ranges on whole tag words so every keep bit has one writer.
    const auto offset = first & 63U;
    pages_.resize((offset + left.size() + block - 1) / block);
    detail::boundary_tasks(pages_.size(), workers, [&](std::size_t pos) {
      auto& page = pages_[pos];
      const auto lo = pos ? pos * block - offset : 0;
      const auto hi = std::min<Word>(left.size(), (pos + 1) * block - offset);
      for(auto i = lo; i < hi; ++i) {
        auto l = left[i];
        if(!l.normal)
          continue;
        const auto r = right[i];
        l.normal &= r.normal;
        l.witness &= l.normal;
        Word prefix = chronological(l.witness);
        Word suffix = chronological(r.witness & l.normal);
        if(!(prefix | suffix)) {
          left.set(i, {});
          continue;
        }
        left.set(i, l);
        keep.set(i + first);
        page.leaves += std::popcount(prefix | suffix);
        for(unsigned j = K; j > 0; --j) {
          emit(page, j - 1, prefix, suffix);
          prefix = fold(prefix);
          suffix = fold(suffix);
        }
      }
    });
  }

  void append_to(SuccinctSliceTree& tree) const { tree.append_levels(pages_); }
};

} // namespace rlife::llsss
