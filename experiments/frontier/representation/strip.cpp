// Physical refutations of individual three-transfer requests.
#include "questions.hpp"

namespace {
using namespace repr;
struct Summary {
  Word calls=0,hits=0,possible_pairs=0,seen=0;
  // In each count, how many negatives still fail under the relaxation.
  std::array<Word,16> independent{}, whole{};
  std::array<Word,12> uniform{},different{},shortest{},seam{};
  std::array<std::array<Word,12>,12> minimal{};
  std::vector<Certificate> results;
  static U best(const std::array<U,11>& endpoints) {
    U j=0;
    for(U i=1;i<11;++i)
      if(endpoints[i]<11 && endpoints[i]-i<endpoints[j]-j) j=i;
    return j;
  }
  void inspect(U k,const Recorder& trace,const Strip& dp) {
    const auto& q=trace.calls[k];
    ++calls;
    hits+=q.answer;
    possible_pairs+=Word(q.n)*q.m;
    Rows bs(trace.values.data()+q.start,q.n);
    Rows ys(bs.data()+q.n,q.m);
    // Intersect the impossibility certificates for all (b,y).
    std::array<U,11> joint{};
    U length=0;
    U accepted=0,breaks=0;
    bool found=false;
    for(auto y:ys) {
      for(auto b:bs) {
        const auto v=dp.word(q.a,b,q.c,q.d,q.e,q.f,y);
        ++seen;
        std::array<U,11> right;
        right[0]=dp.first(v,0);
        found=right[0]>10;
        if(found) {
          // Verify on the first supporting pair that all relaxations
          // preserve the answer.
          for(U mask=1;mask<=7;++mask)
            require(dp.relaxed(v,mask) && dp.relaxed(v,mask,5),"lost a valid pair");
          break;
        }
        if(q.answer) continue;
        for(U i=1;i<11;++i) {
          right[i]=dp.first(v,i);
          require(right[i]>=right[i-1],"lost interval monotonicity");
        }
        for(U i=0;i<11;++i) joint[i]=std::max(joint[i],right[i]);
        U i=best(right);
        U len=right[i]-i+1;
        shortest[len]++;
        minimal[i][right[i]]++;
        length=std::max(length,len);
        results.push_back({k,Byte(i),Byte(right[i]),v});
        for(U mask=1;mask<=7;++mask) for(U s=0;s<2;++s) {
          U slot=2*mask+s;
          bool hit=dp.relaxed(v,mask,s*5);
          accepted|=hit<<slot;
          independent[slot]+=!hit;
        }
        // All rows forgotten at split j. Equivalently at least one
        // individual side refutes the pair regardless of the other.
        for(U j=1;j<=10;++j)
          breaks|=U(right[0]>=j && right[j]>10)<<j;
      }
      if(found) break;
    }
    require(found==q.answer,"transfer result mismatch");
    if(q.answer) return;
    U i=best(joint);
    require(joint[i]<=10 && joint[i]-i+1>=length,"invalid common certificate");
    ++uniform[joint[i]-i+1];
    ++different[length];
    for(U j=2;j<16;++j) whole[j]+=!(accepted>>j&1);
    for(U j=1;j<=10;++j) seam[j]+=!(breaks>>j&1);
    require((breaks>>5&1)==(accepted>>15&1),"split test disagrees");
  }
  void add(const Summary& v) {
    calls+=v.calls;hits+=v.hits;possible_pairs+=v.possible_pairs;seen+=v.seen;
    auto join=[](auto& a,const auto& b){for(U i=0;i<a.size();++i) a[i]+=b[i];};
    join(independent,v.independent);join(whole,v.whole);join(uniform,v.uniform);
    join(different,v.different);join(shortest,v.shortest);join(seam,v.seam);
    for(U i=0;i<11;++i) join(minimal[i],v.minimal[i]);
    results.insert(results.end(),v.results.begin(),v.results.end());
  }
  void emit(std::string f,std::string file) const {
    auto out=std::ofstream(file+".strip.csv");
    out<<"family,calls,hits,pairs,checked,failed_pairs\n"<<f<<','<<calls<<','<<hits<<','
       <<possible_pairs<<','<<seen<<','<<results.size()<<'\n';
    out=std::ofstream(file+".forget.csv");
    out<<"hidden_mask,at,pairs_refuted,calls_refuted\n";
    for(U i=2;i<16;++i)
      out<<(i>>1)<<','<<(i%2 ? 5 : 0)<<','<<independent[i]<<','<<whole[i]<<'\n';
    out=std::ofstream(file+".widths.csv");
    out<<"length,single_pair,separate_intervals,common_interval,split_before\n";
    for(U i=1;i<=11;++i)
      out<<i<<','<<shortest[i]<<','<<different[i]<<','<<uniform[i]<<','<<seam[i]<<'\n';
    out=std::ofstream(file+".places.csv");
    out<<"first,last,chosen\n";
    for(U i=0;i<=10;++i) for(U j=i;j<=10;++j)
      out<<i<<','<<j<<','<<minimal[i][j]<<'\n';
    save(scratch(f)+".strips",results);
  }
};
}
int main(int argc,char** argv) {
  require(argc==3,"strip A|B file_stem");
  std::string f=argv[1];
  auto trials=contact::subset(f,128,11,1024);
  contact::Replay<Recorder> replay(contact::seed(f));
  replay.run(trials);
  const Strip strip;
  const auto& t=replay.cycle.table;
  std::vector<Summary> blocks(omp_get_max_threads());
  #pragma omp parallel for schedule(static)
  for(U k=0;k<t.calls.size();++k) blocks[omp_get_thread_num()].inspect(k,t,strip);
  Summary sum;
  for(auto& b:blocks) sum.add(b);
  sum.emit(f,argv[2]);
}
