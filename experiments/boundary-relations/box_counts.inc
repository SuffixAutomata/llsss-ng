  // Read-only measurements on a completed layer. One byte represents
  // the set of choices in a phase. The number of distinct assignments
  // in the union can be much smaller than the sum of product sizes.
  struct BoxCounts {
    using List = std::vector<Word>;
    std::array<List, 9> lists;
    Word groups = 0, multiple = 0, dominated = 0, exact_merges = 0;
    Word assignments = 0, unique = 0, inflated = 0, unsafe = 0, checks = 0;

    static Word volume(Word product, unsigned phases) {
      Word result = 1;
      for(; phases; --phases, product >>= 8)
        result *= std::popcount(static_cast<unsigned>(product) & 255U);
      return result;
    }

    // Partition the union by the next letter. If all sets allow the
    // same letters at this step, the recursive answer is shared.
    Word size(unsigned phases) {
      const auto& here = lists[phases];
      if(!phases)
        return 1;
      if(here.size() == 1)
        return volume(here[0], phases);
      if(here.size() == 2)
        return volume(here[0], phases) + volume(here[1], phases) - volume(here[0] & here[1], phases);
      unsigned any = 0, all = 255;
      for(auto domain : here) {
        any |= domain & 255U;
        all &= domain;
      }
      auto& next = lists[phases - 1];
      Word total = 0;
      for(auto choices = any; choices; choices &= choices - 1) {
        const auto bit = choices & -choices;
        next.clear();
        for(auto domain : here)
          if(domain & bit)
            next.push_back(domain >> 8);
        if(all == any)
          return std::popcount(any) * size(phases - 1);
        total += size(phases - 1);
      }
      return total;
    }

    void account(const PhaseTail& plan, unsigned p, const List& domains) {
      if(domains.empty())
        return;
      ++groups;
      if(domains.size() == 1) {
        const auto count = volume(domains[0], p);
        assignments += count;
        unique += count;
        inflated += count;
        return;
      }
      ++multiple;
      Word hull = 0, sum = 0;
      for(std::size_t i = 0; i < domains.size(); ++i) {
        const auto d = domains[i];
        hull |= d;
        sum += volume(d, p);
        // Sorted ascending by domain. A strict superset has a larger
        // unsigned value. Count an item at most once.
        for(auto j = i + 1; j < domains.size(); ++j)
          if((d & domains[j]) == d) {
            ++dominated;
            break;
          }
      }
      lists[p] = domains;
      const auto count = size(p);
      const auto upper = volume(hull, p);
      if(!count || count > upper || count > sum)
        throw std::logic_error("invalid union of products");
      if(count == upper)
        exact_merges += domains.size() - 1;
      else
        ++unsafe;
      unique += count;
      inflated += upper;
      assignments += sum;
      // Check nontrivial examples independently by enumerating concrete
      // column words using the actual phase order of this query.
      if(checks < 128 && sum <= 16384) {
        std::vector<Id> words;
        for(auto d : domains)
          plan.enumerate(d, [&](unsigned x) { words.push_back(x); return false; });
        std::sort(words.begin(), words.end());
        if(words.size() != sum || static_cast<Word>(std::unique(words.begin(), words.end()) - words.begin()) != count)
          throw std::logic_error("product count differs from enumeration");
        ++checks;
      }
    }
  };

  void count_boxes(std::size_t i, const std::vector<Item>& items) const {
    BoxCounts c;
    std::vector<std::pair<Word, Id>> labels;
    labels.reserve(items.size());
    std::array<BoxCounts::List, 2> alternatives;
    for(std::size_t at = 0; at < items.size();) {
      const auto first = at;
      for(auto& list : alternatives)
        list.clear();
      do {
        const auto& item = items[at++];
        alternatives[item.seen].push_back(item.domain);
        labels.emplace_back(item.domain, item.column);
      } while(at < items.size() && items[at].ref == items[first].ref && items[at].column == items[first].column);
      for(const auto& list : alternatives)
        c.account(plan, s.geometry_.period, list);
    }
    std::sort(labels.begin(), labels.end());
    const auto last = std::unique(labels.begin(), labels.end());
    const auto different = last - labels.begin();
    const auto shapes = std::unique(labels.begin(), last, [](const auto& a, const auto& b) {
      return a.first == b.first;
    }) - labels.begin();
    std::cerr << "Boxes " << i << ' ' << items.size() << ' ' << shapes << ' ' << different << ' '
              << c.groups << ' ' << c.multiple << ' ' << c.dominated << ' ' << c.exact_merges << ' '
              << c.unsafe << ' ' << c.assignments << ' ' << c.unique << ' ' << c.inflated << ' ' << c.checks << '\n';
  }

