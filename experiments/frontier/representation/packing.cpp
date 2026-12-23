// Round-trip the domain, path and bound values of the archived
// frontier blocks, keeping their physical block and record order.
#include "bit_stream.hpp"
#include "phase_code.hpp"
#include <omp.h>

namespace {
using namespace repr;
enum Mode:U { Tight, Reuse, Vary, Inverse, Phase, PhaseVary, PhaseInverse, Count };
const char* names[Count]={"tight","reuse","vary","inverse","phase","phase_vary","phase_inverse"};
struct Stats {
  Word blocks=0,records=0,domains=0,values=0,raw=0,reuse=0,compact=0,implicit=0;
  Word referenced=0,implicit_values=0,history=0,bound=0,bytes=0,domain_bits=0,encode=0,decode=0;
  Word kept=0,copy=0;
  void add(const Stats& s) {
    blocks+=s.blocks;records+=s.records;domains+=s.domains;values+=s.values;
    raw+=s.raw;reuse+=s.reuse;compact+=s.compact;implicit+=s.implicit;
    referenced+=s.referenced;implicit_values+=s.implicit_values;history+=s.history;bound+=s.bound;
    kept+=s.kept;copy+=s.copy;
    bytes+=s.bytes;domain_bits+=s.domain_bits;encode+=s.encode;decode+=s.decode;
  }
};
struct Codec {
  const Inverter& table;
  U w,d;
  const rlife::llsss::rows::Order order;
  Writer out;
  Recent back;
  List history,candidates,decoded;
  explicit Codec(const Inverter& t):table(t),w(t.g.w),d(t.g.slots()),
    order(rlife::llsss::Geometry::parse(std::to_string(t.g.k)+"c"+std::to_string(t.g.p)+"-f2b")) {}
  template<Mode m> void write_list(const Row* y,U j,Rows v,Stats& stats) {
    ++stats.domains;stats.values+=v.size();
    U n=v.size();
    if constexpr(m!=Tight) {
      U slot=Recent::key(v);
      if(std::ranges::equal(back.values[slot],v)) {
        out.put(1,m==Reuse?1:2);out.put(slot,8);
        ++stats.reuse;stats.referenced+=n;
        return;
      }
      back.values[slot]=v;
    }
    if constexpr(m==Vary) {
      U mask=0;
      for(Row x:v) mask|=v[0]^x;
      U k=std::popcount(mask);
      if(n==(1U<<k) && n>1) {
        out.put(3,2);out.put(mask,w);out.put(v[0],w);
        ++stats.implicit;stats.implicit_values+=n;
        return;
      }
      if(w*3+(n-1)*k < w*(n+1)) {
        out.put(2,2);out.put(n-1,w);out.put(mask,w);out.put(v[0],w);
        for(U i=1;i<n;++i) out.put(compress(v[i],mask),k);
        ++stats.compact;
        return;
      }
    }
    if constexpr(m==Inverse) {
      table.inverse(y,j,candidates);
      require(n<=candidates.size() && std::ranges::is_sorted(candidates),"invalid physical preimage");
      if(n==candidates.size()) {
        require(std::ranges::equal(v,candidates),"invalid whole list");
        out.put(3,2);
        ++stats.implicit;stats.implicit_values+=n;
        return;
      }
      if(candidates.size()<w*(n+1)) {
        out.put(2,2);
        U i=0;
        for(Row x:candidates) {
          bool take=i<n && x==v[i];
          out.put(take,1);i+=take;
        }
        require(i==n,"missing retained value");
        ++stats.compact;
        return;
      }
    }
    if constexpr(m!=Tight) out.put(0,m==Reuse?1:2);
    ++stats.raw;
    out.put(n-1,w);
    for(auto x:v) out.put(x,w);
  }
  template<Mode m> void read_list(Reader& in,const Row* y,U j) {
    U tag=m==Tight?0:in.take(m==Reuse?1:2);
    U begin=decoded.size();
    decoded.push_back(0);
    if(!tag) {
      U n=1+in.take(w);
      for(U i=0;i<n;++i) decoded.push_back(in.take(w));
    } else if(tag==1) {
      Rows v=back.values[in.take(8)];
      require(!v.empty(),"missing prior list");
      for(auto x:v) decoded.push_back(x);
    } else if(m==Vary) {
      U n=tag==2 ? 1+in.take(w) : 0;
      U mask=in.take(w),first=in.take(w),k=std::popcount(mask);
      if(tag==3) n=1U<<k;
      decoded.push_back(first);
      for(U i=1;i<n;++i) decoded.push_back((first&~mask)|expand(tag==2 ? in.take(k):i,mask));
    } else {
      require(m==Inverse,"unknown encoding");
      table.inverse(y,j,candidates);
      for(Row x:candidates) if(tag==3 || in.take(1)) decoded.push_back(x);
    }
    U n=decoded.size()-begin-1;
    require(n && n<=(1U<<w),"bad length");
    decoded[begin]=n;
    if constexpr(m!=Tight) {
      auto v=Rows(decoded).subspan(begin+1,n);
      back.values[Recent::key(v)]=v;
    }
  }
  template<Mode mode> void process(const Chunk& b,Stats& stats) {
    constexpr Mode m=mode==Phase?Tight:mode==PhaseVary?Vary:mode==PhaseInverse?Inverse:mode;
    auto stamp=Clock::now();
    ++stats.blocks;
    stats.records+=b.frames.size();
    history.resize(2*order.p+b.height+127);
    std::fill_n(history.begin(),2*order.p,0);
    Row* end=history.data()+2*order.p+b.height;
    out.a.clear();
    back.reset();
    for(auto& f:b.frames) {
      out.a.push_back(f.head);
      auto data=b.values(f);
      stats.history+=f.suffix;stats.bound+=f.bound;
      U index=f.suffix+f.bound;
      auto y=end-f.suffix;
      std::copy_n(data.begin(),index,y);
      if constexpr(mode>=Phase) {
        // Preserve the last, possibly untried, bound symbol literally.
        U length=index-bool(f.bound);
        PhasePlan plan(order,b.height-f.suffix,length);
        bool ok=plan.equations([&](int j,int a,int l,int c) {
          return table.evolve(y[a],y[l],y[c])==y[j];
        });
        out.put(ok,1);
        if(ok) {
          plan.fields([&](int j){out.put(y[j],w);++stats.kept;});
          if(f.bound) {out.put(y[length],w);++stats.kept;}
        } else {
          ++stats.copy;stats.kept+=index;
          for(U j=0;j<index;++j) out.put(data[j],w);
        }
      } else {
        stats.kept+=index;
        for(U j=0;j<index;++j) out.put(data[j],w);
      }
      auto pos=out.bits();
      for(U j=0;j<d;++j) {
        U n=data[index++];
        write_list<m>(end,j,data.subspan(index,n),stats);
        index+=n;
      }
      stats.domain_bits+=out.bits()-pos;
      require(index==data.size(),"encoding length mismatch");
      out.finish();
    }
    auto split=Clock::now();
    stats.bytes+=out.a.size()*8;
    std::fill(history.begin(),history.end(),0);
    Reader in{out.a};
    back.reset();
    decoded.clear();
    // The original decoded size is used as scratch capacity. There
    // is no encoded pointer outside the current block.
    decoded.reserve(b.data.size());
    for(auto& f:b.frames) {
      auto head=in.get();
      require(head==f.head,"record header changed");
      U n=b.height-(head&((Word(1)<<56)-1)),bound=head>>56&127;
      Row* y=end-n;
      if(mode>=Phase && in.take(1)) {
        U length=n+bound-bool(bound);
        PhasePlan plan(order,b.height-n,length);
        plan.fields([&](int j){y[j]=in.take(w);});
        if(bound) y[length]=in.take(w);
        plan.equations([&](int j,int a,int l,int c){
          y[j]=table.evolve(y[a],y[l],y[c]);
          return true;
        });
      } else {
        for(U j=0;j<n+bound;++j) y[j]=in.take(w);
      }
      decoded.insert(decoded.end(),y,y+n+bound);
      for(U j=0;j<d;++j) read_list<m>(in,end,j);
      in.finish();
    }
    auto finish=Clock::now();
    require(in.pos==out.a.size() && decoded==b.data,"round trip mismatch");
    stats.encode+=std::chrono::duration_cast<std::chrono::nanoseconds>(split-stamp).count();
    stats.decode+=std::chrono::duration_cast<std::chrono::nanoseconds>(finish-split).count();
  }
};

void run(const Source& src,const Inverter& table) {
  auto start=Clock::now();
  Stored input(src);
  std::vector<std::array<Stats,Count>> parts(omp_get_max_threads());
  #pragma omp parallel
  {
    Chunk b;
    Codec test(table);
    auto& dst=parts[omp_get_thread_num()];
    #pragma omp for schedule(dynamic,64)
    for(U i=0;i<input.blocks.size();++i) {
      b.parse(input.blocks[i],src.g);
      test.process<Tight>(b,dst[Tight]);
      test.process<Reuse>(b,dst[Reuse]);
      test.process<Vary>(b,dst[Vary]);
      test.process<Inverse>(b,dst[Inverse]);
      test.process<Phase>(b,dst[Phase]);
      test.process<PhaseVary>(b,dst[PhaseVary]);
      test.process<PhaseInverse>(b,dst[PhaseInverse]);
    }
  }
  for(U j=0;j<Count;++j) {
    Stats a;
    for(auto& row:parts) a.add(row[j]);
    require(a.domains==a.raw+a.reuse+a.compact+a.implicit && a.domains==a.records*src.g.slots(),"lost domains");
    std::cout<<src.series<<','<<src.tag<<','<<names[j]<<','<<a.blocks<<','<<a.records<<','<<a.history
             <<','<<a.bound<<','<<a.domains<<','<<a.values<<','<<a.raw<<','<<a.reuse<<','<<a.compact
             <<','<<a.implicit<<','<<a.referenced<<','<<a.implicit_values<<','<<a.domain_bits<<','
             <<input.file.size()<<','<<input.payload<<','<<a.bytes<<','<<input.file.size()-input.payload+a.bytes
             <<','<<a.encode<<','<<a.decode<<','<<a.kept<<','<<a.copy<<'\n';
  }
  std::cout<<std::flush;
  std::cerr<<src.series<<" "<<src.tag<<" after "<<seconds(start)<<"s\n";
}
}
int main(int argc,char** argv) {
  require(argc>=2,"packing series...");
  std::cout<<"series,tag,mode,blocks,records,history,bound,lists,values,raw,reuse,compact,implicit,"
             "referenced_values,implicit_values,domain_bits,bytes,payload,packed,estimate,encode_ns,decode_ns,kept_rows,literal_fallback\n";
  for(int j=1;j<argc;++j) {
    auto files=sources(argv[j]);
    auto table=table_for(files.front());
    for(auto& f:files) run(f,*table);
  }
}
