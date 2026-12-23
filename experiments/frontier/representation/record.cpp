// Reconstitute only the original 40-row probes. Do not extend a record
// after its budget, test omitted siblings, or advance any checkpoint.
#include "tape.hpp"
#include <rlife/row_support.hpp>

namespace {
using namespace repr;
using namespace rlife::llsss;
using Cycle = rows::ProjectedCycle<16>;

struct Intern : Pool {
  std::vector<U> slots=std::vector<U>(1<<18,none);
  U count=0;
  static U hash(Rows xs) {
    Word x=xs.size();
    for(auto a:xs) x=(x<<11) ^ (x>>53) ^ (x*31) ^ a;
    return mix(x);
  }
  void grow() {
    slots.assign(2*slots.size(),none);
    for(U id=0;id<data.size();id+=1+data[id]) {
      const U mask=slots.size()-1;
      U i=hash((*this)[id]) & mask;
      while(slots[i]!=none) i=(i+1)&mask;
      slots[i]=id;
    }
  }
  U id(Rows xs) {
    require(!xs.empty() && xs.size()<=1024,"invalid domain");
    if(2*count>=slots.size()) grow();
    const U mask=slots.size()-1;
    U i=hash(xs)&mask;
    while(slots[i]!=none) {
      if(std::ranges::equal((*this)[slots[i]],xs)) return slots[i];
      i=(i+1)&mask;
    }
    require(data.size()+1+xs.size()<none,"domain pool exceeds four billion rows");
    slots[i]=data.size();
    data.push_back(xs.size());
    data.insert(data.end(),xs.begin(),xs.end());
    ++count;
    return slots[i];
  }
};

struct Replay {
  const rows::Order order{Geometry::parse("3c8-f2b")};
  const RuleTable rule=RuleTable::parse("B36/S245");
  const Cycle cycle{order,rule,EdgeMode::Even,10,false};
  Cycle::Payload payload;
  std::array<Cycle::State,65> stack;
  std::array<Row,80> buf{};
  Row* const root=buf.data()+16;
  List bound;
  Intern pool;
  std::vector<Node> nodes;
  U visits=0,limit=0;

  explicit Replay(const Record& s) : bound(s.bound) {
    std::copy_n(s.path.data(),16,buf.data());
    std::copy(s.domain.begin(),s.domain.end(),payload.begin());
    cycle.load(stack[0],payload);
  }

  Outcome walk(U depth, U parent, bool match) {
    const U j=24+depth, k=j%8, start=visits;
    match=match && j<bound.size();
    const auto& at=stack[j];
    U index=nodes.size();
    auto& v=nodes.emplace_back();
    v.parent=parent;
    v.depth=depth;
    v.row=root[j-1];
    v.bound=match ? bound.size()-j : 0;
    for(U a=0;a<5;++a) {
      auto slot=(a+k)%8;
      auto ptr=at.lists[slot];
      if(depth && a<4 && ptr==stack[j-1].lists[slot])
        v.dom[a]=nodes[parent].dom[a+1];
      else v.dom[a]=pool.id(*ptr);
    }
    Outcome result=Dead;
    for(Row x:*at.lists[k]) {
      if(match && x<bound[j]) {++v.skip; continue;}
      if(visits==8192) {result=Capped; break;}
      require(++visits<=limit,"probe exceeded archived work");
      ++v.tried;
      if(!cycle.extend(root+j,k,SIZE_MAX,at,stack[j+1],x)) continue;
      result=j==63 ? Live : walk(depth+1,index,match && x==bound[j]);
      if(result!=Dead) break;
    }
    v.status=result;
    v.cost=visits-start;
    v.next=nodes.size();
    return result;
  }
  void run(std::string f,std::string tag, U n) {
    auto records=trials(f);
    if(n) records.resize(std::min<std::size_t>(n,records.size()));
    Word sum=0;
    for(auto& t:records) sum+=t.probe;
    require(records.size()+sum<none,"frame count too large");
    // At most one frame per attempted choice, plus the roots.
    nodes.reserve(records.size()+sum);
    U kept=0, capped=0;
    for(U i=0;i<records.size();++i) {
      const auto& t=records[i];
      U begin=i ? std::mismatch(t.path.begin(),t.path.end(),root).first-t.path.begin() : 0;
      for(U j=begin;j<24;++j)
        require(cycle.extend(root+j,j%8,SIZE_MAX,stack[j],stack[j+1],t.path[j]),"input mismatch");
      visits=0;limit=t.probe;
      bool match=bound.size()>24 && std::equal(t.path.begin(),t.path.end(),bound.begin());
      auto result=walk(0,i,match);
      require(visits==t.probe && (result!=Dead)==bool(t.alive) &&
              (result==Capped)==bool(t.capped),"probe result mismatch");
      kept+=result!=Dead;
      capped+=result==Capped;
    }
    save(scratch(tag)+".lists",pool.data);
    save(scratch(tag)+".nodes",nodes);
    std::cout<<"family,roots,choices,kept,capped,frames,lists,words16\n"<<f<<','<<records.size()
             <<','<<sum<<','<<kept<<','<<capped<<','<<nodes.size()<<','<<pool.count<<','<<pool.data.size()<<'\n';
  }
};
}
int main(int argc,char** argv) {
  require(argc==2 || argc==4,"record A|B [scratch_name first_n]");
  std::string f=argv[1];
  Replay replay(seed(f));
  replay.run(f,argc==2 ? f : argv[2],argc==2 ? 0 : std::stoul(argv[3]));
}
