#include "predictive.hpp"
#include <omp.h>

namespace {
using namespace repr;
using namespace repr::predict;

void run(const Source& src,const Inverter& table) {
  Stored data(src);
  auto start=Clock::now();
  std::vector<std::array<Stats,Count>> results(omp_get_max_threads());
  #pragma omp parallel
  {
    Block test(table);
    Chunk b;
    auto& a=results[omp_get_thread_num()];
    #pragma omp for schedule(dynamic,16)
    for(U i=0;i<data.blocks.size();++i) {
      b.parse(data.blocks[i],src.g);
      test.process<Copy>(b,a[Copy]);
      test.process<Incoming>(b,a[Incoming]);
      test.process<Ring>(b,a[Ring]);
    }
  }
  for(U i=0;i<Count;++i) {
    Stats r;
    for(auto& a:results) r.add(a[i]);
    require(src.g.slots()*r.records==r.predicted+r.mask+r.literal+r.reference,"wrong domain accounting");
    std::cout<<src.series<<','<<src.tag<<','<<names[i]<<','<<r.records<<','<<r.equal<<','
             <<r.reference<<','<<r.literal<<','<<r.mask<<','<<r.predicted<<','<<r.fallback<<','
             <<r.history_bits<<','<<r.domain_bits<<','<<data.file.size()<<','<<data.payload<<','
             <<r.bytes<<','<<data.file.size()-data.payload+r.bytes<<','<<r.write_ns<<','<<r.read_ns<<'\n';
  }
  std::cout<<std::flush;
  std::cerr<<src.series<<' '<<src.tag<<" in "<<seconds(start)<<"s\n";
}
}
int main(int argc,char** argv) {
  require(argc>1,"predictive series...");
  std::cout<<"series,tag,mode,records,all_predicted,reused,literal,mask,predicted,fallback,history_bits,"
             "domain_bits,bytes,payload,packed,estimate,encode_ns,decode_ns\n";
  for(int i=1;i<argc;++i) {
    auto files=sources(argv[i]);
    auto table=table_for(files.front());
    for(auto& file:files) run(file,*table);
  }
}
