#pragma once
// Predict each list from physical support, then transmit the exact
// exceptions. One bit stream per block, with the full shared-prefix
// information and the original inclusive bound.
#include "bit_stream.hpp"
#include "phase_code.hpp"

namespace repr::predict {
enum Method : U { Copy, Incoming, Ring, Count };
inline constexpr const char* names[]={"copy","incoming","ring"};
struct Stats {
  Word records=0,equal=0,history_bits=0,domain_bits=0,bytes=0;
  Word reference=0,literal=0,mask=0,predicted=0,fallback=0,write_ns=0,read_ns=0;
  void add(const Stats& a) {
    records+=a.records;equal+=a.equal;history_bits+=a.history_bits;
    domain_bits+=a.domain_bits;bytes+=a.bytes;
    reference+=a.reference;literal+=a.literal;mask+=a.mask;predicted+=a.predicted;
    fallback+=a.fallback;write_ns+=a.write_ns;read_ns+=a.read_ns;
  }
};
using Domains5=std::array<Rows,5>;
struct Block {
  const Inverter& table;
  U w,d,k;
  const rlife::llsss::rows::Order order;
  Writer stream;
  List history;
  Chunk raw;
  U room=0;
  std::array<List,5> guess;
  Recent recent;
  explicit Block(const Inverter& t):table(t),w(t.g.w),d(t.g.slots()),k(t.g.k),
      order(rlife::llsss::Geometry::parse(std::to_string(k)+"c"+std::to_string(t.g.p)+"-f2b")) {
    require(k<d && order.tile==1,"only isolated wraps in this test");
  }
  void closure(const Row* t) {
    // Acyclic initialization uses the actual two known input rows
    // for a missing phase. No stored list enters this fixed point.
    for(U j=0;j<d;++j)
      table.incoming(t,j,j<k?Rows{}:Rows(guess[j-k]),guess[j]);
    U same=0;
    for(U i=0;same<d;i=(i+k)%d) {
      U j=(i+k)%d;
      auto& y=guess[j];
      U n=y.size();
      std::erase_if(y,[&](Row z){
        for(Row x:guess[i]) if(table.edge(t,i,x,z)) return false;
        return true;
      });
      same=y.size()==n ? same+1 : 0;
    }
  }
  static bool equal(Rows v,const List& a) {
    return v.size()==a.size() && std::equal(v.begin(),v.end(),a.begin());
  }
  template<Method m> void encode(const Row* t,Domains5& values,Stats& s) {
    if constexpr(m==Ring) {
      closure(t);
      bool complete=true;
      for(U j=0;j<d;++j) complete&=equal(values[j],guess[j]);
      stream.put(complete,1);
      s.equal+=complete;
      if(complete) {
        s.predicted+=d;
        for(U j=0;j<d;++j) recent.values[Recent::key(values[j])]=values[j];
        return;
      }
    }
    for(U j=0;j<d;++j) {
      Rows v=values[j];
      U slot=Recent::key(v);
      bool same=std::ranges::equal(recent.values[slot],v);
      recent.values[slot]=v;
      if(same && (m!=Ring || !equal(v,guess[j]))) {
        stream.put(1,m==Copy ? 1:2);stream.put(slot,8);
        ++s.reference;
        continue;
      }
      if constexpr(m==Incoming)
        table.incoming(t,j,j<k?Rows{}:values[j-k],guess[j]);
      if constexpr(m!=Copy) {
        auto& xs=guess[j];
        if(equal(v,xs)) {stream.put(2,2);++s.predicted;continue;}
        if(xs.size()<w*(1+v.size())) {
          if(std::includes(xs.begin(),xs.end(),v.begin(),v.end())) {
            stream.put(3,2);
            U i=0;
            for(Row x:xs) {
              bool yes=i<v.size() && x==v[i];
              stream.put(yes,1);i+=yes;
            }
            require(i==v.size(),"failed mask");
            ++s.mask;
            continue;
          }
          ++s.fallback;
        }
      }
      stream.put(0,m==Copy ? 1 : 2);stream.put(v.size()-1,w);
      for(auto x:v) stream.put(x,w);
      ++s.literal;
    }
  }
  template<Method m> void decode(Reader& in,const Row* t) {
    bool complete=false;
    if constexpr(m==Ring) {
      closure(t);
      complete=in.take(1);
    }
    auto& decoded=raw.data;
    auto push=[&](Row x) {
      require(decoded.size()<room,"list exceeds block size");
      decoded.push_back(x);
    };
    Domains5 values;
    for(U j=0;j<d;++j) {
      U tag=complete ? 2:in.take(m==Copy?1:2);
      U origin=decoded.size();
      push(0);
      if(tag==0) {
        U n=in.take(w)+1;
        for(U i=0;i<n;++i) push(in.take(w));
      } else if(tag==1) {
        auto v=recent.values[in.take(8)];
        for(auto x:v) push(x);
      } else {
        if constexpr(m==Incoming)
          table.incoming(t,j,j<k?Rows{}:values[j-k],guess[j]);
        for(auto x:guess[j]) if(tag==2 || in.take(1)) push(x);
      }
      U n=decoded.size()-origin-1;
      require(n && n<=1u<<w,"empty list");
      decoded[origin]=n;
      values[j]=Rows(decoded).subspan(origin+1,n);
      recent.values[Recent::key(values[j])]=values[j];
    }
  }
  template<Method m> void write(const Chunk& b,Stats& stats) {
    stats.records+=b.frames.size();
    U bits=std::bit_width(b.height-1);
    history.resize(2*order.p+b.height+127);
    std::fill_n(history.begin(),2*order.p,0);
    Row* t=history.data()+2*order.p+b.height;
    stream.a.clear();recent.reset();
    for(auto& f:b.frames) {
      auto data=b.values(f);
      Word before=stream.bits();
      stream.put(f.suffix-1,bits);
      stream.put(f.head>>56,8);
      auto y=t-f.suffix;
      U n=f.suffix+f.bound,l=n-bool(f.bound);
      std::copy_n(data.begin(),n,y);
      PhasePlan plan(order,b.height-f.suffix,l);
      bool ok=plan.equations([&](int j,int a,int z,int c){
        return table.evolve(y[a],y[z],y[c])==y[j];
      });
      stream.put(ok,1);
      if(ok) {
        plan.fields([&](int j){stream.put(y[j],w);});
        if(f.bound) stream.put(y[l],w);
      } else for(U j=0;j<n;++j) stream.put(y[j],w);
      stats.history_bits+=stream.bits()-before;
      Domains5 values;
      for(U j=0;j<d;++j) {
        U size=data[n++];
        values[j]=data.subspan(n,size);
        n+=size;
      }
      require(n==data.size(),"wrong record");
      before=stream.bits();
      encode<m>(t,values,stats);
      stats.domain_bits+=stream.bits()-before;
    }
    stream.finish();
    stats.bytes+=8*stream.a.size();
  }
  // The decoder is given only the compressed words, height, number of
  // records and an upper bound on the number of original row fields.
  template<Method m> const Chunk& read(U height,U count,U capacity) {
    Reader in{stream.a};
    recent.reset();
    room=capacity;
    U bits=std::bit_width(height-1);
    history.assign(2*order.p+height+127,0);
    Row* t=history.data()+2*order.p+height;
    raw.height=height;
    raw.frames.clear();
    raw.frames.reserve(count);
    auto& decoded=raw.data;
    decoded.clear();decoded.reserve(room); // Stable backing for Recent.
    for(U j=0;j<d;++j) guess[j].clear();
    for(U r=0;r<count;++r) {
      U suffix=in.take(bits)+1,flags=in.take(8),bound=flags&127;
      require(suffix<=height && (r || suffix==height),"bad prefix in archive");
      auto& f=raw.frames.emplace_back();
      f.head=(Word(flags)<<56)|(height-suffix);
      f.start=decoded.size();f.suffix=suffix;f.bound=bound;
      auto y=t-suffix;
      U n=suffix+bound,l=n-bool(bound);
      if(in.take(1)) {
        PhasePlan plan(order,height-suffix,l);
        plan.fields([&](int i){y[i]=in.take(w);});
        if(bound) y[l]=in.take(w);
        plan.equations([&](int i,int a,int z,int c){
          y[i]=table.evolve(y[a],y[z],y[c]);
          require(y[i]<(1u<<w),"invalid phase reconstruction");
          return true;
        });
      } else for(U i=0;i<n;++i) y[i]=in.take(w);
      require(decoded.size()+n<=room,"too many rows");
      decoded.insert(decoded.end(),y,y+n);
      decode<m>(in,t);
      f.stop=decoded.size();
    }
    in.finish();
    require(in.pos==stream.a.size(),"incomplete decoding");
    return raw;
  }
  template<Method m> void process(const Chunk& b,Stats& stats) {
    auto begin=Clock::now();
    write<m>(b,stats);
    auto half=Clock::now();
    auto& copy=read<m>(b.height,b.frames.size(),b.data.size());
    auto end=Clock::now();
    require(copy.data==b.data,"incorrect decoding");
    for(U i=0;i<b.frames.size();++i)
      require(b.frames[i].head==copy.frames[i].head && b.frames[i].stop==copy.frames[i].stop,
              "wrong header or length");
    stats.write_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(half-begin).count();
    stats.read_ns+=std::chrono::duration_cast<std::chrono::nanoseconds>(end-half).count();
  }
};
} // namespace repr::predict
