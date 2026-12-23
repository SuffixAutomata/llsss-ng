// Lossless standalone experiment for trusted local XNRF files. No solver
// invocation. The experimental wrapper is not a solver checkpoint.
#include "archive.hpp"
namespace {
using namespace repr;
using namespace repr::predict;
using namespace repr::container;
Blob roundtrip(const Stored& data,const Inverter& table,const Source& src,U method,bool audit) {
  Stats s;
  auto t0=Clock::now();
  auto encoded=method==Copy?pack<Copy>(data,table,s):
               method==Incoming?pack<Incoming>(data,table,s):pack<Ring>(data,table,s);
  auto t1=Clock::now();
  auto restored=unpack(encoded.bytes,&table);
  auto t2=Clock::now();
  require(restored.bytes==data.file,"byte comparison failed");
  if(audit) {
    auto ns=[](auto d){return std::chrono::duration_cast<std::chrono::nanoseconds>(d).count();};
    std::cout<<src.series<<','<<src.tag<<','<<names[method]<<','<<s.records<<','<<data.blocks.size()
             <<','<<data.file.size()<<','<<encoded.bytes.size()<<','<<restored.bytes.size()
             <<','<<ns(t1-t0)<<','<<ns(t2-t1)<<'\n'<<std::flush;
  }
  return encoded;
}
int run(int argc,char** argv) {
  if(argc>2 && std::string_view(argv[1])=="audit") {
    std::cout<<"series,tag,mode,records,blocks,original,compressed,restored,pack_ns,unpack_ns\n";
    for(int j=2;j<argc;++j) {
      auto files=sources(argv[j]);
      auto table=table_for(files.front());
      for(auto& f:files) {
        Stored data(f);
        for(U m=0;m<Count;++m) roundtrip(data,*table,f,m,true);
        std::cerr<<"verified "<<f.series<<' '<<f.tag<<'\n';
      }
    }
  } else if(argc==5 && std::string_view(argv[1])=="pack") {
    U m=0;
    while(m<Count && std::string_view(argv[2])!=names[m]) ++m;
    require(m<Count,"unknown method");
    auto bytes=load<Byte>(argv[3]);
    auto src=identify({bytes.data(),bytes.data()+bytes.size()});
    Stored data(src,std::move(bytes));
    auto table=table_for(src);
    auto out=roundtrip(data,*table,src,m,false);
    out.save_new(argv[4]);
    std::cout<<"verified "<<data.file.size()<<" -> "<<out.bytes.size()<<" bytes\n";
  } else if(argc==4 && std::string_view(argv[1])=="unpack") {
    auto out=unpack(load<Byte>(argv[2]));
    out.save_new(argv[3]);
    std::cout<<"restored "<<out.bytes.size()<<" bytes\n";
  } else {
    std::cerr<<"archive pack copy|incoming|ring CHECKPOINT NEW_FILE\n"
             <<"archive unpack FILE NEW_CHECKPOINT\n"
             <<"archive audit SERIES...\n";
    return 2;
  }
  return 0;
}
}
int main(int argc,char** argv) {
  try {return run(argc,argv);}
  catch(const std::exception& e) {std::cerr<<"archive error "<<e.what()<<'\n';return 1;}
}
