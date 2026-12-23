// Catalog of every completed whole-frame proof against every later
// visited state. Full row-set containment, including different proof
// shapes in the earlier and later occurrence. This deliberately
// overcredits the catalog by allowing all earlier proofs to be free.
#include "proofs.hpp"
#include "deduction.hpp"
#include <omp.h>

namespace {
using namespace repr;
struct Key {
  Word a,b;
  bool operator==(const Key&) const=default;
};
struct Entry {
  Key key;
  U origin,link;
};
struct Result {
  Word sources=0,lookups=0,inspect=0,rows=0,equal=0,subset=0,other=0;
  Word alive=0,capped=0,shorter=0;
  U max_work=0;
};
struct Coverage {
  Word n=0,work=0,visits=0,alive=0,capped=0,maximum=0;
  U next=0;
  void add(U i,const Node& v) {
    ++n;
    if(i<next) return;
    next=v.next;
    ++visits;
    work+=v.cost;
    maximum=std::max<Word>(maximum,v.cost);
    alive+=v.status==Live;
    capped+=v.status==Capped;
  }
};

struct Index {
  const Tape& tape;
  const std::vector<Proof>& proof;
  U which;
  std::array<int,11> position;
  U size=0,mask;
  std::vector<U> head;
  std::vector<Entry> rows;
  Result stat;
  Index(const Tape& t,const std::vector<Proof>& p,U which,U expected)
      : tape(t),proof(p),which(which),mask(std::bit_ceil(2*expected)-1),head(mask+1,none) {
    rows.reserve(expected);
    stat.sources=expected;
    for(int i=-11;i<0;++i) if(which&T(i)) position[size++]=i;
  }
  Key key(const Row* t) const {
    Key k{0,0};
    for(U i=0;i<std::min(size,6U);++i) k.a=(k.a<<10)|t[position[i]];
    for(U i=6;i<size;++i) k.b=(k.b<<10)|t[position[i]];
    return k;
  }
  bool subset(U x,U y) const {
    if(x==y) return true;
    auto a=tape.pool[x],b=tape.pool[y];
    return a.size()<b.size() && std::includes(b.begin(),b.end(),a.begin(),a.end());
  }
  Byte test(const Node& now,const Node& then) const {
    bool smaller=false;
    for(U k=0;k<5;++k) if((which&D(k)) && now.dom[k]!=then.dom[k]) {
      if(!subset(now.dom[k],then.dom[k])) return 1;
      smaller=true;
    }
    return smaller ? 3 : 7;
  }
  void scan(std::vector<Byte>& flags) {
    tape.scan([&](U i,const Row* t,const Trial&) {
      auto& v=tape.nodes[i];
      auto k=key(t);
      U slot=mix(k.a ^ std::rotl(k.b,32))&mask;
      Byte hit=0;
      for(U pos=head[slot];pos!=none;pos=rows[pos].link) {
        auto& e=rows[pos];
        ++stat.lookups;
        if(e.key!=k) continue;
        const auto& old=tape.nodes[e.origin];
        if(old.next>i) continue;
        ++stat.inspect;
        hit|=test(v,old);
        if(hit==7) break;
      }
      stat.rows+=hit!=0;
      if(hit&2) {
        ++stat.subset;
        stat.equal+=hit==7;
        stat.other+=proof[i].mask!=which;
        stat.alive+=v.status==Live;
        stat.capped+=v.status==Capped;
        stat.shorter+=v.cost<=2;
        stat.max_work=std::max<U>(stat.max_work,v.cost);
      }
      flags[i]|=hit;
      if(proof[i].mask==which) {
        U link=head[slot];
        head[slot]=rows.size();
        rows.push_back({k,i,link});
      }
    });
  }
};
void run(std::string f,std::string stem) {
  Tape tape(f);
  auto proof=load<Proof>(scratch(f)+".claims");
  require(proof.size()==tape.nodes.size(),"invalid claims");
  std::vector<U> count(65536);
  std::vector<U> masks;
  for(auto v:proof) if(v.mask && !count[v.mask]++) masks.push_back(v.mask);
  std::sort(masks.begin(),masks.end(),[&](U a,U b){return count[a]>count[b];});
  std::vector<Byte> hits(tape.nodes.size());
  std::vector<Result> results(masks.size());
  #pragma omp parallel
  {
    std::vector<Byte> local(hits.size());
    #pragma omp for schedule(dynamic,1)
    for(U j=0;j<masks.size();++j) {
      U m=masks[j];
      Index index(tape,proof,m,count[m]);
      index.scan(local);
      results[j]=index.stat;
    }
    #pragma omp critical
    for(U i=0;i<hits.size();++i) hits[i]|=local[i];
  }
  std::ofstream file(stem+".catalog.csv");
  file<<"mask,sources,buckets_checked,compatible,rows,equal,subset,other_shape,alive,capped,cost_le_2,max_work\n";
  for(U i=0;i<masks.size();++i) {
    auto& s=results[i];
    file<<masks[i]<<','<<s.sources<<','<<s.lookups<<','<<s.inspect<<','<<s.rows<<','<<s.equal<<','
        <<s.subset<<','<<s.other<<','<<s.alive<<','<<s.capped<<','<<s.shorter<<','<<s.max_work<<'\n';
  }
  std::array<Coverage,3> total{};
  for(U i=0;i<hits.size();++i)
    for(U j=0;j<3;++j) if(hits[i]&(1U<<j)) total[j].add(i,tape.nodes[i]);
  std::ofstream summary(stem+".subsumption.csv");
  summary<<"family,guard,hits,outermost,choices,max_work,live,capped\n";
  for(U j=0;j<3;++j) {
    auto& s=total[j];
    summary<<f<<','<<std::array{"rows","subset","equal"}[j]<<','<<s.n<<','<<s.visits<<','<<s.work
           <<','<<s.maximum<<','<<s.alive<<','<<s.capped<<'\n';
  }
}
}
int main(int argc,char** argv) {
  require(argc==3,"subsumption A|B output_stem");
  auto begin=Clock::now();
  run(argv[1],argv[2]);
  std::cerr<<argv[1]<<" catalog in "<<seconds(begin)<<" s\n";
}
