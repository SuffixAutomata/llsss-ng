#include "lattice_cycle.hpp"
#include "row_search.hpp"

namespace rlife::llsss::rows {

std::vector<Row> search_lattice(const Options& options, const LatticeOrder& order, const RuleTable& rule, std::size_t end,
                                Counts& counts, std::vector<std::vector<Word>>* queue, const std::function<void(const Counts&)>& checkpoint,
                                const RecordCallback& record) {
  auto run = [&]<unsigned Words, bool Diagonal>() {
    return Search<LatticeCycle<Words, Diagonal>, LatticeOrder>(options, order, rule, order.bits, end).run(counts, queue, checkpoint, record);
  };
  auto execute = [&]<bool Diagonal>() {
    switch(order.bits) {
      case 12: return run.template operator()<64, Diagonal>();
      case 11: return run.template operator()<32, Diagonal>();
      case 10: return run.template operator()<16, Diagonal>();
      case 9: return run.template operator()<8, Diagonal>();
      case 8: return run.template operator()<4, Diagonal>();
      case 7: return run.template operator()<2, Diagonal>();
      default: return run.template operator()<1, Diagonal>();
    }
  };
  return order.scale == 2 ? execute.template operator()<true>() : execute.template operator()<false>();
}

} // namespace rlife::llsss::rows
