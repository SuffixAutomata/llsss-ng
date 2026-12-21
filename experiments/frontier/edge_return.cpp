// Backwards reachability for a strip at either boundary of the
// B36/S245 3c/8 search. Drop the equation touching the omitted cells.
// A reduced quaternary or octal decision diagram stores the set of
// possible 16-row rolling windows. Use chronological or phase order.
#include "edge_rule.hpp"

#include <iostream>
#include <random>
#include <unordered_map>
#ifdef __BMI2__
#include <immintrin.h>
#endif

namespace {
using namespace even20;
using namespace even20::edge;
struct Limit {};

// Dense reference for the two-column abstraction. Each group of
// four bits lists all possible new symbols z for a fixed 15-row
// suffix. Apply the local equation to 16 such groups at a time.
unsigned project(Word v,Word allowed) {
  v&=allowed;
  v|=v>>2;
  v|=v>>1;
#ifdef __BMI2__
  return _pext_u64(v,0x1111111111111111ULL);
#else
  v&=0x1111111111111111ULL;
  v=(v|(v>>3))&0x0303030303030303ULL;
  v=(v|(v>>6))&0x000f000f000f000fULL;
  v=(v|(v>>12))&0x000000ff000000ffULL;
  return (v|(v>>24))&65535;
#endif
}

void dense(bool mirror) {
  constexpr unsigned block=1U<<24;
  Word mask[4][2][4]{};
  for(Id a=0;a<4;++a)
    for(Id b=0;b<4;++b)
      for(Id z=0;z<4;++z) {
        const Id y=image<2>(mirror,a,b,z);
        if(y!=unknown) mask[b][y][a]|=0x1111111111111111ULL<<z;
      }
  std::vector<Word> current(4*block),next(4*block);
  current[0]=1;
  Word count=1;
  const std::string name=mirror?"mirror":"outer";
  for(unsigned n=1;n<=128;++n) {
    Word changed=0;
    for(unsigned k=0;k<block;++k) {
      const auto& m=mask[(k>>8)&3][(k>>2)&1];
      auto* p=current.data()+4*k;
      for(unsigned a=0;a<4;++a) {
        const Word w=m[a];
        Word x=project(p[0],w) | (Word(project(p[1],w))<<16)
              | (Word(project(p[2],w))<<32) | (Word(project(p[3],w))<<48);
        auto i=k+a*block;
        require((x&current[i])==current[i],"non-monotone dense transfer");
        next[i]=x;
        changed+=std::popcount(x^current[i]);
      }
    }
    current.swap(next);
    count+=changed;
    std::cout<<name<<",2,return,"<<n<<','<<count<<",\n"<<std::flush;
    if(!changed) return;
  }
  throw std::runtime_error("dense return did not converge");
}

template<unsigned W> struct Diagram {
  static constexpr unsigned q=1U<<W;
  using Node=std::array<Id,q>;
  struct Hash {
    std::size_t operator()(const Node& n) const {
      Word v=0;
      for(auto i:n) v=v*0x9e3779b97f4a7c15ULL+i;
      return v^(v>>31);
    }
  };
  // Layer h has h rows still to read. States 0 and 1 mean reject
  // and accept everything. Equal children are shared within a layer.
  struct Level {
    std::vector<Node> nodes;
    std::vector<Word> count;
    std::unordered_map<Node,Id,Hash> ids;
  };
  std::array<Level,17> levels;
  Id root=1;
  Word size=0;

  Diagram() {
    for(unsigned h=0;h<=16;++h) {
      auto& l=levels[h];
      l.nodes.resize(2);
      l.nodes[1].fill(1);
      l.count={0,Word{1}<<(W*h)};
    }
  }
  Id intern(unsigned h,const Node& v) {
    if(v==levels[h].nodes[0]) return 0;
    if(v==levels[h].nodes[1]) return 1;
    auto& l=levels[h];
    auto [p,inserted]=l.ids.try_emplace(v,l.nodes.size());
    if(inserted) {
      if(++size>1'500'000) throw Limit{};
      Word n=0;
      for(auto i:v) n+=levels[h-1].count[i];
      l.nodes.push_back(v);
      l.count.push_back(n);
    }
    return p->second;
  }
  void blank() {
    for(unsigned h=1;h<=16;++h) root=intern(h,Node{root});
  }
  Word count() const {return levels[16].count[root];}
  static Id encode(Id x,bool mirror) {
    return edge::encode<W>(x,mirror);
  }
  bool admits(const Row* tape,bool mirror,bool by_phase=false) const {
    Id id=root;
    for(int h=16;h>0 && id>=2;--h) {
      const int i=16-h;
      const int j=by_phase?phase[i/2]+8*(i%2):i;
      id=levels[h].nodes[id][encode(tape[j],mirror)];
    }
    return id!=0;
  }
};

// Eliminate a whole period X at once. Read (A_s,B_s) in physical
// time order and simultaneously feed (B_s,X_s) to the old diagram.
// At each old node carry a mask of outputs from the previous phase.
// The first symbol B_3 is the output of the last phase, so remembering
// its low W-1 bits suffices to close the ring.
template<unsigned W> struct Period {
  using D=Diagram<W>;
  static constexpr unsigned q=D::q,low=q/2-1;
  // The first item is the closing value. Remaining items pair a
  // diagram node id with a nonempty mask of required outputs.
  using Set=std::vector<Id>;
  struct Hash {
    std::size_t operator()(const Set& n) const {
      Word v=0;
      for(auto i:n) v=v*0x9e3779b97f4a7c15ULL+i;
      return v^(v>>31);
    }
  };
  const D& old;
  D next;
  Id output[q][q][q]{};
  std::array<std::unordered_map<Set,Id,Hash>,8> memo;
  Word work=0;

  Period(const D& in,bool mirror):old(in) {
    for(Id a=0;a<q;++a)
      for(Id b=0;b<q;++b)
        for(Id z=0;z<q;++z) {
          auto y=image<W>(mirror,a,b,z);
          if(y!=unknown) output[a][b][z]=1U<<y;
        }
    next.root=visit(0,Set{0,(old.root<<4)|15});
    for(auto& l:next.levels) l.ids={};
  }

  Id visit(unsigned j,const Set& active) {
    if(auto it=memo[j].find(active);it!=memo[j].end()) return it->second;
    if((work+=active.size()*q*q*q)>1'800'000'000) throw Limit{};
    const int h=16-2*j;
    const bool incoming_x=phase[j]<3;
    typename D::Node outer,inner;
    Set dest;
    for(Id a=0;a<q;++a) {
      for(Id b=0;b<q;++b) {
        dest.clear();
        dest.push_back(j?active[0]:b&low);
        bool closed=false;
        for(std::size_t i=1;i<active.size();++i) {
          const Id u=active[i]>>4,mask=active[i]&15;
          if(!incoming_x && !(mask&(1U<<(b&low)))) continue;
          const Id v=old.levels[h].nodes[u][b];
          if(!v) continue;
          for(Id z=0;z<q;++z) {
            if(incoming_x && !(mask&(1U<<(z&low)))) continue;
            const Id y=output[a][b][z];
            if(!y) continue;
            const Id w=old.levels[h-1].nodes[v][z];
            if(!w) continue;
            if(j==7) closed|=bool(y&(1U<<dest[0]));
            else dest.push_back((w<<4)|y);
          }
        }
        if(dest.size()==1) {
          inner[b]=closed;
          continue;
        }
        std::sort(dest.begin()+1,dest.end());
        unsigned last=1;
        for(std::size_t i=2;i<dest.size();++i) {
          if((dest[last]>>4)==(dest[i]>>4)) dest[last]|=dest[i];
          else dest[++last]=dest[i];
        }
        dest.resize(last+1);
        inner[b]=visit(j+1,dest);
      }
      outer[a]=next.intern(h-1,inner);
    }
    const Id result=next.intern(h,outer);
    memo[j].emplace(active,result);
    return result;
  }
};

// For y[0..15], test whether (y[1..15],z) belongs to the old
// diagram for any z with F(y[0],y[8],z) = y[11]. The state carried
// down the diagram switches from y[0] to (y[0],y[8]) and then to
// the mask of possible z. Existential projection is the last step.
template<unsigned W> struct Preimage {
  using D=Diagram<W>;
  static constexpr unsigned q=D::q;
  const D& old;
  D next;
  Id mask[q*q][q]{};
  std::array<std::vector<Id>,16> memo;

  explicit Preimage(const D& in,bool mirror) : old(in) {
    for(Id a=0;a<q;++a)
      for(Id b=0;b<q;++b)
        for(Id z=0;z<q;++z) {
          Id y=image<W>(mirror,a,b,z);
          if(y==unknown) continue;
          mask[a*q+b][y]|=1U<<z;
          mask[a*q+b][y+q/2]|=1U<<z;
        }
    Word cells=0;
    for(int i=1;i<=15;++i) {
      const auto n=old.levels[17-i].nodes.size()*states(i);
      if((cells+=n)>130'000'000) throw Limit{};
      memo[i].assign(n,unknown);
    }
    typename D::Node v;
    for(Id a=0;a<q;++a) v[a]=visit(1,old.root,a);
    next.root=next.intern(16,v);
    for(auto& l:next.levels) l.ids={};
    // Check the symbolic shift against direct substitution.
    std::mt19937 r(49);
    for(int n=0;n<8192;++n) {
      Row x[17]{};
      for(int i=0;i<16;++i)
        if(i<=n%18 || n>=1024) x[i]=r()&1023;
      bool ok=false;
      for(Id z=0;z<q && !ok;++z) {
        if(image<W>(mirror,D::encode(x[0],mirror),D::encode(x[8],mirror),z)
           !=(D::encode(x[11],mirror)&(q/2-1))) continue;
        x[16]=z;
        if(!mirror) {
          x[16]=0;
          for(unsigned j=0;j<W;++j) x[16]|=((z>>j)&1)<<(9-j);
        }
        ok=old.admits(x+1,mirror);
      }
      require(ok==next.admits(x,mirror),"inconsistent backwards shift");
    }
  }
  static unsigned states(int i) {return i<=8?q:i<=11?q*q:1U<<q;}
  Id visit(int i,Id u,Id state) {
    if(!u || (i>11 && !state)) return 0;
    if(u==1 && i>11) return 1;
    const auto& v=old.levels[17-i].nodes[u];
    if(i==16) {
      for(;state;state&=state-1)
        if(v[std::countr_zero(state)]) return 1;
      return 0;
    }
    auto& id=memo[i][u*states(i)+state];
    if(id!=unknown) return id;
    typename D::Node result;
    for(Id y=0;y<q;++y) {
      const auto code=i==8?state*q+y:i==11?mask[state][y]:state;
      result[y]=visit(i+1,v[y],code);
    }
    return id=next.intern(16-i,result);
  }
};

template<unsigned W>
void run(bool mirror,bool all,int n,char** files,const List& ref,bool by_phase) {
  const std::string tag=std::string(mirror?"mirror":"outer")+","+std::to_string(W)+
                        (all?",open":",return");
  Diagram<W> set;
  if(!all) set.blank();
  const auto step=[&](unsigned k) {
    std::cout<<tag<<','<<k<<','<<set.count()<<','<<set.size<<'\n'<<std::flush;
  };
  step(0);
  bool fixed=false;
  try {
    const int stride=by_phase?8:1;
    for(int k=stride;k<=128;k+=stride) {
      const auto old=set.count();
      if(by_phase) set=std::move(Period<W>(set,mirror).next);
      else set=std::move(Preimage<W>(set,mirror).next);
      step(k);
      require(all?set.count()<=old:set.count()>=old,"wrong direction");
      // Starting at the universe or the blank self-loop makes these
      // sets nested. Equal cardinality therefore proves equality.
      if(set.count()==old) {
        fixed=true;
        break;
      }
    }
  } catch(Limit) {}
  if(!fixed) {
    std::cerr<<"incomplete,"<<tag<<'\n';
    return;
  }
  std::cerr<<"fixed,"<<tag<<'\n';
  for(unsigned h=16;h<=ref.size();++h)
    require(set.admits(ref.data()+h-16,mirror,by_phase),"lost ship window");
  for(int i=0;i<n;++i) {
    Word total=0,bad=0,work=0,saved=0,live=0,capped=0;
    auto data=read_trials(files[i]);
    for(auto& t:data) {
      ++total;
      work+=t.probe;
      if(set.admits(t.path.data()+8,mirror,by_phase)) continue;
      ++bad;
      saved+=t.probe;
      live+=t.alive && !t.capped;
      capped+=t.capped;
    }
    std::cerr<<"replay,"<<tag<<','<<i<<','<<total<<','<<bad<<','<<work<<','<<saved<<','
             <<live<<','<<capped<<'\n';
  }
}
} // namespace

int main(int argc,char** argv) {
  if(argc==3 && std::string_view(argv[1])=="--dense") {
    const auto edge=std::string_view(argv[2]);
    require(edge=="outer" || edge=="mirror","expected outer or mirror");
    std::cout<<"boundary,width,goal,step,windows,nodes\n";
    dense(edge=="mirror");
    return 0;
  }
  List ref;
  bool by_phase=argc>=2 && std::string_view(argv[1])=="--phase";
  if(by_phase) {++argv;--argc;}
  if(argc>=3 && std::string_view(argv[1])=="--reference") {
    std::ifstream file(argv[2]);
    std::string line;
    std::getline(file,line);
    require(line=="B36/S245 3 8 even 10","unexpected ship");
    ref.resize(16);
    for(Row x;file>>x;) ref.push_back(x);
    require(ref.size()==2136,"expected a ship with 2120 active rows");
    ref.resize(ref.size()+16);
    argv+=2;
    argc-=2;
  }
  if(argc<2 || (std::string_view(argv[1])!="2" && std::string_view(argv[1])!="3"))
    throw std::invalid_argument("edge_return [--phase] [--reference SHIP.rows] WIDTH [TRIALS ...] | --dense outer|mirror");
  std::cout<<"boundary,width,goal,step,windows,nodes\n";
  for(bool mirror:{false,true})
    for(bool all:{false,true})
      if(*argv[1]=='2') run<2>(mirror,all,argc-2,argv+2,ref,by_phase);
      else run<3>(mirror,all,argc-2,argv+2,ref,by_phase);
}
