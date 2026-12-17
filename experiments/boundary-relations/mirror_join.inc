  // This experiment needs a fresh, reflection-invariant query. The
  // witness itself need not be symmetric. A reflected whole solution
  // must have survived every prefix test, so do not use any cover that
  // can select a different representative of an old rolling word.
  bool symmetric_query() const {
    if(s.options_.left_edge != EdgeMode::Background || s.options_.right_edge != EdgeMode::Background ||
       s.geometry_.diagonal() || s.geometry_.subtile_count != 1 || s.options_.rolling_cover ||
       h > 256 || rows > 21 || n < 3)
      return false;
    for(unsigned x = 0; x < 512; ++x) {
      const auto mirror = ((x & 0111U) << 2) | (x & 0222U) | ((x & 0444U) >> 2);
      if(s.rule_.accepts(x | 512) != s.rule_.accepts(mirror | 512))
        return false;
    }
    return true;
  }

  // At i the right half gives a domain on A and a fixed B. The
  // reflected half from n-1-i gives a domain on B and a fixed A.
  // Match the whole old pair reversed, test the two memberships and
  // require at least one first-tile witness.
  [[nodiscard]] std::optional<Board> reflected() {
    const auto cut = (n - 1) / 2, rev = n - 1 - cut;
    std::vector<std::vector<Item>> states(n);
    states.back().push_back({PhaseTail::zero_column, 0, 0, 0, 0});
    for(auto j = n - 1; j > cut; --j) {
      states[j - 1] = layer(j - 1, states[j]);
      if(states[j - 1].empty())
        return std::nullopt;
    }
    const auto& rhs = states[cut];
    const auto& lhs = states[rev];
    const auto& rtree = s.slices_[cut];
    const auto& ltree = s.slices_[rev];
    std::vector<Word> singleton(1U << rows);
    for(Id j = 0; j < singleton.size(); ++j)
      singleton[j] = plan.singleton(j);

    struct Range {
      Id first, last;
    };
    std::vector<Range> groups;
    for(Id j = 0; j < rhs.size();) {
      const Id first = j++;
      while(j < rhs.size() && rhs[first].ref == rhs[j].ref)
        ++j;
      groups.push_back({first, j});
    }
    constexpr auto absent = ~Word{0};
    std::atomic<Word> selected = absent;
    std::atomic<Word> pairs = 0;
    parallel(groups.size(), [&](std::size_t index, std::size_t) {
      if(index % batch == 0 && checkpoint_interrupt_requested_)
        throw Stop{};
      const auto [first, last] = groups[index];
      if((Word{first} << 32) >= selected.load(std::memory_order_relaxed))
        return;
      const auto path = rtree.lineage(rtree.leaf_begin() + rhs[first].ref);
      auto v = ltree.level_begin(start);
      for(auto d = start; d < h; ++d) {
        const auto bit = 1U << (((path[d] & 1) << 1) | (path[d] >> 1));
        const auto block = ltree.child_block(v);
        if(!(block.mask & bit))
          return;
        v = block.first + std::popcount(block.mask & (bit - 1));
      }
      const Id ref = v - ltree.leaf_begin();
      const auto begin = std::lower_bound(lhs.begin(), lhs.end(), ref, [](const Item& x, Id k) { return x.ref < k; });
      if(begin == lhs.end() || begin->ref != ref)
        return;
      auto end = begin + 1;
      while(end != lhs.end() && end->ref == ref)
        ++end;
      const Word work = Word{last - first} * (end - begin);
      if(pairs.fetch_add(work, std::memory_order_relaxed) + work > max_visits)
        throw Limit{};
      for(Id r = first; r < last; ++r) {
        const auto b = singleton[rhs[r].column];
        for(auto m = begin; m != end; ++m) {
          const auto a = singleton[m->column];
          if((rhs[r].seen || m->seen) && !(a & ~rhs[r].domain) && !(b & ~m->domain)) {
            const Word id = (Word{r} << 32) | static_cast<Id>(m - lhs.begin());
            auto earlier = selected.load(std::memory_order_relaxed);
            while(id < earlier && !selected.compare_exchange_weak(earlier, id, std::memory_order_relaxed)) {}
            return;
          }
        }
      }
    });
    if(s.options_.phase_timings)
      std::cerr << "Reflected cut " << cut << " groups " << groups.size() << " pairs " << pairs.load() << '\n';
    check_stop();
    const Word hit = selected.load();
    if(hit == absent)
      return std::nullopt;

    Board result(h + rows, Bytes(s.width_));
    const auto& r = rhs[hit >> 32];
    const auto& l = lhs[static_cast<Id>(hit)];
    for(bool mirror : {false, true}) {
      Item item = mirror ? l : r;
      unsigned a = mirror ? r.column : l.column;
      const auto begin = mirror ? rev : cut;
      for(std::size_t i = begin; i < n; ++i) {
        const auto& tree = s.slices_[i];
        const auto path = tree.lineage(tree.leaf_begin() + item.ref);
        const auto x = mirror ? n - i : i;
        const auto y = mirror ? x - 1 : x + 1;
        for(auto j = start; j < h + rows; ++j) {
          const auto aa = j < h ? path[j] >> 1 : (a >> (j - h)) & 1U;
          const auto bb = j < h ? path[j] & 1U : (item.column >> (j - h)) & 1U;
          if(((mirror || i != begin) && result[j][x] != aa) ||
             (mirror && i == begin && result[j][y] != bb))
            throw std::logic_error("mismatched reflected join");
          result[j][x] = aa;
          result[j][y] = bb;
        }
        a = item.column;
        if(i + 1 < n)
          item = states[i + 1][item.next];
      }
    }
    return result;
  }

