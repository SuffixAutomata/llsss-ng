#pragma once
#include "predictive.hpp"
#include <cstdio>

namespace repr::container {
using namespace repr::predict;
using Bytes=std::vector<Byte>;
constexpr Word signature=0x0001455641524646ULL; // FFRAVE, version 1, method in bits 56..63

// Infer the configuration from the saved front matter even when the
// original input or the manifest is unavailable.
inline Source identify(DataReader in) {
  in.skip(20);
  std::string rule(in.str()),shape(in.str());
  in.str();
  U left=in.read<Byte>();
  for(const auto& [series,p,k,w,mirror]:{
      std::tuple{"E20",8u,3u,10u,2u},{"O21",8u,3u,11u,1u},{"O25",9u,4u,13u,1u},
      {"L27",7u,3u,14u,1u},{"A12",8u,3u,12u,0u}}) {
    auto width=mirror?2*w-(mirror==1):w;
    if(left!=mirror || shape!=std::to_string(k)+"c"+std::to_string(p)+"-w"+std::to_string(width)) continue;
    require(rule==(p==7?"B3/S23":"B36/S245"),"unsupported rule");
    return {series,"",rule,"",fragments::geom(p,k,w,mirror==1?"odd":mirror==2?"even":"bg",rule)};
  }
  throw std::runtime_error("unsupported geometry");
}
struct Blob {
  Bytes bytes;
  void append(const Byte* p,std::size_t n) {
    bytes.insert(bytes.end(),p,p+n);
  }
  void put(Word value) {
    auto n=bytes.size();
    bytes.resize(n+8);
    std::memcpy(bytes.data()+n,&value,8);
  }
  void save_new(const char* path) const {
    // O_EXCL via C11 fopen, including when an existing file is empty.
    auto f=std::fopen(path,"wbx");
    require(f,"cannot create destination (already exists or not writable)");
    bool ok=std::fwrite(bytes.data(),1,bytes.size(),f)==bytes.size();
    require(std::fclose(f)==0 && ok,"short write to new file");
  }
};
template<Method m> Blob pack(const Stored& src,const Inverter& table,Stats& stats) {
  Blob out;
  out.put(signature|(Word(m)<<56));
  out.put(src.file.size());
  out.append(src.file.data(),src.blocks.front().pos-src.file.data()-8);
  Block work(table);
  Chunk b;
  for(auto in:src.blocks) {
    b.parse(in,table.g);
    work.write<m>(b,stats);
    Word n=work.stream.a.size();
    require(n && n<=none,"invalid bit stream size");
    // Three original header words suffice. Lengths are now pairs of
    // 32-bit fields and the new length permits independent block reads.
    out.put((in.end-in.pos)/8);
    out.put(Word(b.height)|(n<<32));
    out.put(b.frames.size());
    out.append(reinterpret_cast<const Byte*>(work.stream.a.data()),8*n);
  }
  auto end=src.blocks.back().end;
  out.append(end,src.file.data()+src.file.size()-end);
  out.put(checksum(out.bytes));
  require(out.bytes.size()==src.file.size()-src.payload+stats.bytes+24,"wrong packed size");
  return out;
}
// The checkpoint uses floor(64 / bits) fields per word. Its domain
// lengths start at zero for packed 10- and 12-bit fields.
inline void restore(Blob& out,const Chunk& b,const Geo& g) {
  out.put(b.height);out.put(b.frames.size());
  for(auto& f:b.frames) {
    out.put(f.head);
    U bits=field_width(f.head,g.w),per=64/bits,index=0;
    Word v=0;
    auto put=[&](Row x) {
      v|=Word(x)<<(bits*index);
      if(++index==per) {out.put(v);index=0;v=0;}
    };
    auto data=b.values(f);
    U i=0;
    while(i<f.suffix+f.bound) put(data[i++]);
    for(U j=0;j<g.slots();++j) {
      U size=data[i++];
      put(size-(bits!=16));
      for(U k=0;k<size;++k) put(data[i++]);
    }
    require(i==data.size(),"incorrect record length");
    if(index) out.put(v);
  }
}
inline Blob unpack(const Bytes& bytes,const Inverter* existing=nullptr) {
  auto in=checked(bytes);
  auto marker=in.get();
  U m=marker>>56;
  require((marker&((Word(1)<<56)-1))==signature && m<Count,"bad archive signature or method");
  Word size=in.get();
  auto begin=in.pos;
  auto src=identify(in);
  auto built=existing?nullptr:table_for(src);
  const Inverter& table=existing?*existing:*built;
  require(src.g==table.g,"incorrect rule table");
  Word count=prefix(in,src);
  require(count && count<=Word(in.end-in.pos)/32,"bad block count");
  Blob out;
  if(size<=Word(1)<<30) out.bytes.reserve(size);
  out.append(begin,in.pos-begin);
  Block work(table);
  for(Word i=0;i<count;++i) {
    auto n=in.get(),head=in.get(),records=in.get();
    U h=U(head),words=head>>32;
    require(h>=2*src.g.p && h<=16384 && n>=3 && n<=1u<<26 && records &&
            records<=n-2 && words && 8*Word(words)<=Word(in.end-in.pos),"bad block metadata");
    auto& a=work.stream.a;
    a.resize(words);
    std::memcpy(a.data(),in.pos,8*Word(words));in.skip(8*Word(words));
    U limit=(n-2)*6;
    auto& b=m==Copy?work.read<Copy>(h,records,limit):
            m==Incoming?work.read<Incoming>(h,records,limit):work.read<Ring>(h,records,limit);
    out.put(n);
    auto start=out.bytes.size();
    restore(out,b,src.g);
    require(out.bytes.size()==start+8*n && out.bytes.size()<=size,"bad reconstructed block length");
  }
  out.append(in.pos,in.end-in.pos);
  require(out.bytes.size()==size,"wrong restored size");
  checked(out.bytes);
  return out;
}
} // namespace repr::container
