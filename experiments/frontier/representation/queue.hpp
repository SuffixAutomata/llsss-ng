#pragma once
// Access the original physical block order for storage comparisons.
// Read only the unbounded narrow archives in fragments/sources.tsv.
#include "tape.hpp"
#include <memory>
#include "../fragments/artifact.hpp"
#include <rlife/row_support.hpp>

namespace repr {
using Geo=fragments::Geo;
struct Source {
  std::string series,tag,rule,path;
  Geo g;
};
inline std::vector<Source> sources(std::string series) {
  std::ifstream input("experiments/frontier/fragments/sources.tsv");
  std::vector<Source> files;
  for(std::string line;std::getline(input,line);) {
    if(line.empty() || line[0]=='#') continue;
    Source a;
    std::string edge;
    U p,k,w;
    std::istringstream parse(line);
    require(bool(parse>>a.series>>a.tag>>p>>k>>w>>edge>>a.rule>>a.path),"bad source");
    a.path="build/wave/"+a.path;
    a.g=fragments::geom(p,k,w,edge,a.rule);
    if(a.series==series) files.push_back(a);
  }
  require(!files.empty(),"series not found");
  return files;
}
struct DataReader {
  const Byte* pos;
  const Byte* end;
  template<class T=Word> T read() {
    require(end-pos>=std::ptrdiff_t(sizeof(T)),"truncated record");
    T t;
    std::memcpy(&t,pos,sizeof(T));pos+=sizeof(T);
    return t;
  }
  Word get() {return read();}
  std::string_view str() {
    Word n=get();
    auto s=pos;
    skip(n);
    return {reinterpret_cast<const char*>(s),n};
  }
  void skip(std::size_t n) {
    require(std::size_t(end-pos)>=n,"invalid offset");
    pos+=n;
  }
};
inline Word checksum(std::span<const Byte> bytes) {
  Word hash=14695981039346656037ULL;
  for(Byte v:bytes) hash=(hash^v)*1099511628211ULL;
  return hash;
}
inline DataReader checked(std::span<const Byte> bytes) {
  require(bytes.size()>=8,"no checksum");
  DataReader in{bytes.data(),bytes.data()+bytes.size()-8};
  Word expected;
  std::memcpy(&expected,in.end,8);
  require(expected==checksum(bytes.first(bytes.size()-8)),"damaged input");
  return in;
}
inline Word prefix(DataReader& in,const Source& src) {
  auto g=src.g;
  auto geo=std::to_string(g.k)+"c"+std::to_string(g.p)+"-w"+
           std::to_string(g.mirror?2*g.w-(g.mirror==1):g.w);
  require(in.end-in.pos>=16 && !std::memcmp(in.pos,"RLIFE-LLSSS-CP\0\1",16),"bad magic");
  in.skip(16);
  require(in.read<U>()==9 && in.str()==src.rule && in.str()==geo && in.str()=="@bg" &&
          in.read<Byte>()==g.mirror && in.read<Byte>()==0,"wrong source or configuration");
  in.skip(4+16+1+8);
  in.str();in.str();in.skip(3+8);in.str();in.str();in.skip(8);
  require(in.read<Byte>()==1,"wrong engine");
  in.skip(5*4);
  require(in.read<U>()==0x46524e58U,"wrong checkpoint type");
  in.skip(4+4+8);
  require(in.get()==0 && in.read<Byte>()==0,"bounded input");
  in.skip(5*4+6*8);
  return in.get();
}
inline U field_width(Word head,U w) {
  return head>>63 ? (w==10 ? 10 : w<=12 ? 12 : 16) : 16;
}
struct Stored {
  std::vector<Byte> file;
  std::vector<DataReader> blocks;
  Word payload=0;
  explicit Stored(const Source& src):Stored(src,load<Byte>(src.path)) {}
  Stored(const Source& src,std::vector<Byte> input_bytes):file(std::move(input_bytes)) {
    static_assert(std::endian::native==std::endian::little);
    require(file.size()>1024,"short input");
    auto input=checked(file);
    Word n=prefix(input,src);
    require(n && n<=file.size()/32,"bad block count");
    for(Word i=0;i<n;++i) {
      Word count=input.get();
      require(count>=3 && count<=(1U<<26),"bad archive block");
      auto begin=input.pos;
      input.skip(8*count);
      blocks.push_back({begin,input.pos});
      payload+=8*(count-2);
    }
  }
};
struct Fields {
  Word head;
  U start,suffix,bound,stop;
};
struct Chunk {
  U height=0;
  std::vector<Fields> frames;
  List data;
  void parse(DataReader in,const Geo& g) {
    Word h=in.get(),count=in.get();
    require(h>=2*g.p && h<=16384 && count>0 && count<=Word(in.end-in.pos)/8,"bad block metadata");
    height=h;
    data.clear();frames.clear();
    for(U i=0;i<count;++i) {
      auto& f=frames.emplace_back();
      f.head=in.get();
      Word shared=f.head&((Word(1)<<56)-1);
      require(shared<height && (i || !shared),"bad prefix encoding");
      f.suffix=height-shared;
      f.bound=f.head>>56&127;
      U bits=field_width(f.head,g.w);
      U fields=0;
      Word v=0;
      auto take=[&](){
        if(fields++%(64/bits)==0) v=in.get();
        auto x=Row(v&((1u<<bits)-1));v>>=bits;
        return x;
      };
      auto row=[&](){
        Row x=take();
        require(x<(1u<<g.w),"invalid row");
        return x;
      };
      f.start=data.size();
      for(U t=0;t<f.suffix+f.bound;++t) data.push_back(row());
      for(U j=0;j<g.slots();++j) {
        U n=take()+(bits!=16);
        require(n>=1 && n<=1U<<g.w,"bad domain length");
        data.push_back(n);
        for(U k=0;k<n;++k) data.push_back(row());
      }
      require(!v,"nonzero padding");
      require(data.size()<none,"big block");
      f.stop=data.size();
    }
    require(in.pos==in.end,"incomplete decoding");
  }
  Rows values(const Fields& f) const {return Rows(data).subspan(f.start,f.stop-f.start);}
};
struct Inverter {
  Geo g;
  virtual void inverse(const Row* y,int j,List& out) const=0;
  virtual void incoming(const Row* y,int j,Rows previous,List& out) const=0;
  virtual Row evolve(Row a,Row b,Row c) const=0;
  virtual bool edge(const Row* y,int j,Row x,Row z) const=0;
  virtual ~Inverter()=default;
  explicit Inverter(Geo geo):g(geo) {}
};
template<unsigned words> struct Physical final:Inverter {
  const rlife::llsss::rows::Projection<words> rule;
  explicit Physical(const Source& src):Inverter(src.g),
    rule(rlife::llsss::RuleTable::parse(src.rule),rlife::llsss::EdgeMode(src.g.mirror),src.g.w,false) {}
  void inverse(const Row* y,int j,List& out) const override {
    int p=g.p;
    out.clear();
    rule.enumerate(y[j-2*p],y[j-p],y[j+int(g.k)-p],[&](Row v){out.push_back(v);});
  }
  void incoming(const Row* y,int j,Rows previous,List& out) const override {
    int p=g.p,k=g.k;
    // For j<k the missing input at j+p-k first has two known rows.
    // For j>=k the earlier explicit slot j-k provides the middle row.
    Row top=y[j-p-k];
    Rows source=j<k ? Rows(y+j-k,1) : previous;
    out.clear();
    rule.materialize(top,source,y[j-2*p],y[j-p],y[j+k-p],[&](Row x){out.push_back(x);});
  }
  Row evolve(Row a,Row b,Row c) const override {return rule.evolve(a,b,c);}
  bool edge(const Row* y,int j,Row x,Row z) const override {
    int p=g.p,k=g.k;
    return j+k<p-k ? rule.direct(y[j-p],x,z)
                   : rule.through(y[j-p],x,y[j+k-2*p],y[j+k-p],z);
  }
};
inline std::unique_ptr<Inverter> table_for(const Source& f) {
  switch(f.g.w) {
    case 10:return std::make_unique<Physical<16>>(f);
    case 11:return std::make_unique<Physical<32>>(f);
    case 12:return std::make_unique<Physical<64>>(f);
    case 13:return std::make_unique<Physical<128>>(f);
    case 14:return std::make_unique<Physical<256>>(f);
    default:throw std::runtime_error("unknown series width");
  }
}
} // namespace repr
