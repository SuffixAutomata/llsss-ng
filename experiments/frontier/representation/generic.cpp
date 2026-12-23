// Local general-purpose controls. All calls use the one-shot C ABI.
// Build with -l:libzstd.so.1 -l:liblz4.so.1 on Linux.
#include "archive.hpp"

#if __has_include(<zstd.h>)
#include <zstd.h>
#else
extern "C" {
  unsigned ZSTD_versionNumber();
  unsigned ZSTD_isError(std::size_t);
  std::size_t ZSTD_compressBound(std::size_t);
  std::size_t ZSTD_compress(void*,std::size_t,const void*,std::size_t,int);
  std::size_t ZSTD_decompress(void*,std::size_t,const void*,std::size_t);
}
#endif
#if __has_include(<lz4.h>)
#include <lz4.h>
#else
extern "C" {
  int LZ4_versionNumber();
  int LZ4_compressBound(int);
  int LZ4_compress_default(const char*,char*,int,int);
  int LZ4_decompress_safe(const char*,char*,int,int);
}
#endif

namespace {
using namespace repr;
using namespace repr::predict;
using container::Blob;
struct Control {
  const Source& src;
  int level;
  Word saved=0,pack=0,unpack=0,chunks=0,raw=0;
  std::vector<char> compressed,restored;
  Control(const Source& source,int l):src(source),level(l) {}
  void test(const Byte* data,std::size_t n,bool block) {
    require(n && n<0x7e000000,"control size out of range");
    std::size_t space=level?ZSTD_compressBound(n):LZ4_compressBound(n);
    // Scratch allocation is outside the timed span in both directions.
    if(space>compressed.size()) compressed.resize(space);
    if(n>restored.size()) restored.resize(n);
    auto t0=Clock::now();
    auto input=reinterpret_cast<const char*>(data);
    std::size_t result=level?ZSTD_compress(compressed.data(),space,input,n,level):
      LZ4_compress_default(input,compressed.data(),n,space);
    auto t1=Clock::now();
    require(result && result<=space && (!level || !ZSTD_isError(result)),"compression failed");
    std::size_t size=level?ZSTD_decompress(restored.data(),n,compressed.data(),result):
      LZ4_decompress_safe(compressed.data(),restored.data(),result,n);
    auto t2=Clock::now();
    require(size==n && !std::memcmp(input,restored.data(),n),"control failed to round-trip");
    ++chunks;
    // For independent blocks charge a four-byte size including a
    // literal flag. Raw fallback is still timed as a compressed test.
    raw+=block && result>=n;
    saved+=block?4+std::min(n,result):result;
    auto ns=[](auto d){return std::chrono::duration_cast<std::chrono::nanoseconds>(d).count();};
    pack+=ns(t1-t0);unpack+=ns(t2-t1);
  }
  void print(std::string mode,Word bytes,Word overhead=0) const {
    fragments::csv(std::cout,src.series,src.tag,mode,level?"zstd":"lz4",level,
        level?ZSTD_versionNumber():LZ4_versionNumber(),chunks,raw,bytes,overhead+saved,pack,unpack);
    std::cout<<std::flush;
  }
};
void controls(const Source& src,const Inverter& table) {
  auto start=Clock::now();
  Stored data(src);
  for(int level:{0,1,3,9}) {
    Control check(src,level);
    check.test(data.file.data(),data.file.size(),false);
    check.print("file",data.file.size());
  }
  for(int level:{0,1,3}) {
    Control check(src,level);
    for(auto b:data.blocks) check.test(b.pos+16,b.end-b.pos-16,true);
    check.print("block",data.file.size(),data.file.size()-data.payload);
  }
  for(auto mode:{Copy,Incoming}) {
    Stats stats;
    Blob file=mode==Copy?container::pack<Copy>(data,table,stats):container::pack<Incoming>(data,table,stats);
    for(int level:{0,1,3,9}) {
      Control check(src,level);
      check.test(file.bytes.data(),file.bytes.size(),false);
      check.print(names[mode],file.bytes.size());
    }
  }
  std::cerr<<src.series<<' '<<src.tag<<" in "<<seconds(start)<<"s\n";
}
}
int main(int argc,char** argv) {
  require(argc>1,"generic series...");
  std::cout<<"series,tag,input,codec,level,version,chunks,raw_blocks,before,bytes,pack_ns,unpack_ns\n";
  for(int i=1;i<argc;++i) {
    auto files=sources(argv[i]);
    auto table=table_for(files.front());
    for(auto& f:files) controls(f,*table);
  }
}
