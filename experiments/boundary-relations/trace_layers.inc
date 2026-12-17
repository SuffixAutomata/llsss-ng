  // A completed layer is used only for reconstruction once its parent
  // exists. Its choice of A comes from that parent. Neither its phase
  // domains nor its witness preference can be queried again.
  struct Trace {
    Id column, ref, next;
    Item restore() const { return {0, column, ref, next, 0}; }
  };
  using Archive = std::vector<std::vector<Trace>>;
  void archive(std::size_t i, std::vector<Item>& items, Archive& saved) {
    auto& dest = saved[i];
    dest.reserve(items.size());
    for(const auto& x : items)
      dest.push_back({x.column, x.ref, x.next});
    // Charge the same cumulative payload allowance in bytes. Whole
    // record slots are rounded up at each level, never down.
    const auto charge = (Word{dest.size()} * sizeof(Trace) + sizeof(Item) - 1) / sizeof(Item);
    retained -= items.size() - charge;
    if(s.options_.phase_timings)
      std::cerr << "Archive " << i << " entries " << dest.size() << " charged " << charge << '\n';
    std::vector<Item>().swap(items);
  }

