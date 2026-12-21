// Hindsight partitions of two finite labelled tables. An empty leaf
// is relative to that table. Neither the tests nor the learned trees
// are used for pruning. Inputs are pre-existing complete records.
#include "observed.hpp"
#include "effect.hpp"
using namespace fragments;
namespace {
enum Mode { chronological, row, literal, joint, separate, atom };
constexpr array modes{"chronological","row","literal","joint","separate","atom"};

struct Label {
  U group;
  R cost;
  bool positive;
};
struct Record {
  R a[16];
  W site[8];
  Label tag;
};
using Corpus=vector<Record>;
Corpus data(string root,U horizon,const Tables& table){
  auto t=trials(root);
  Corpus c;
  vector<Trial> more;
  vector<Key> pos;
  if(horizon==16){
    pos=recorded_keys(root);
    more=observed(root,"lag");
  }
  c.reserve(t.size()+more.size());
  auto add=[&](const Trial& v,Label l){
    auto& x=c.emplace_back();
    copy_n(v.path.data()+8,16,x.a);table.compute(x);x.tag=l;
  };
  U group=0;
  for(U i=0;i<t.size();++i){
    auto& x=t[i];
    if(!i || !equal(x.path.begin(),x.path.begin()+19,t[i-1].path.begin()))++group;
    if(horizon==16 && binary_search(pos.begin(),pos.end(),key(x)))continue;
    require(horizon==40||!x.alive,"missing survivor from lag set");
    add(x,{group,x.probe,bool(x.alive)});
  }
  for(auto& v:more)add(v,{0,0,true});
  return c;
}

// Train a tree by greedily separating as many opposite-label pairs
// as possible at each node. In a tie use the earliest coordinate.
// Partition *both* archives but never use foreign labels or values
// to choose the tests. The first member of a leaf stays chronological.
struct Counters {
  W pos=0,neg=0,work=0,slow=0;
  void add(Label v){
    if(v.positive)++pos;
    else {++neg;work+=v.cost;slow+=v.cost>=1024?v.cost:0;}
  }
};
struct Score {
  W nodes=0,leaves=0,impure=0,repeats=0,repeated=0,first=0,beyond=0;
  W tests=0,neg_tests=0,hit=0,broken=0;
  Counters local,foreign,own,other,clean;
  void emit(ostream& out,string source,U horizon,Mode mode,bool control)const{
    csv(out,source,horizon,modes[mode],control,local.pos,local.neg,local.work,local.slow,
        foreign.pos,foreign.neg,foreign.work,foreign.slow,nodes,leaves,impure,own.neg,
        own.work,tests,neg_tests,repeats,repeated,first,beyond,hit,broken,
        other.pos,other.neg,other.work,other.slow,clean.neg,clean.work,clean.slow);
  }
};
struct Entry {U index;Label l;};
using Range=span<Entry>;
struct Count {
  U n=0,p=0;
  W pairs()const{return W(n)*p;}
  void add(bool pos){n+=!pos;p+=pos;}
};
struct Split {U col=0;W mask=0;}; // mask==0 keeps the entire value

// For a second-period site with known contribution q, equality of
// one truth-table result gives a binary test on q. The other inputs
// are a center c and an additional neighbor count z from 0 to 5.
inline auto tests(){
  auto g=even_geo();
  set<W> masks;
  for(int c=0;c<=1;++c)for(int z=0;z<=5;++z){
    W a=0;
    for(int q=0;q<4;++q)a|=W(g.value(c,q+z))<<q;
    a=min<W>(a,a^15);
    if(a)masks.insert(a);
  }
  return vector<W>(masks.begin(),masks.end());
}

template<Mode mode>
struct Partition {
  static constexpr bool rows=mode<=row;
  static constexpr U dims=rows?16:mode==literal?160:mode==joint?88:176;
  static constexpr U arity=rows?1024:mode==literal?2:mode==joint?64:16;
  static constexpr U branches=mode==atom?2:arity;
  using Letter=conditional_t<rows,R,uint8_t>;
  using Code=array<Letter,dims>;
  using Hist=array<Count,arity>;
  vector<Code> code;
  vector<Entry> v,aux;
  vector<Hist> hist;
  const vector<W> qtest=tests();
  Score score;

  void add(const Corpus& c,bool control){
    U start=v.size();
    for(auto& r:c){
      v.push_back({U(v.size()),r.tag});
      auto& b=code.emplace_back();
      if constexpr(rows)copy_n(r.a,16,b.begin());
      else if constexpr(mode==literal){
        for(U i=0;i<160;++i)b[i]=(r.a[i/10]>>(i%10))&1;
      }else for(U i=0;i<88;++i){
        U x=i%11,value=(r.site[i/11]>>(6*x))&63;
        if constexpr(mode==joint)b[i]=value;
        else {
          b[i]=value&(x==10?1:15);
          b[i+88]=value>>(x==10?1:4);
        }
      }
    }
    if(control){
      // Exchange complete descriptors within the cohort. Preserve
      // the labels, costs, prefix-group tags and record order.
      for(U i=c.size();i>1;--i)swap(v[start+i-1].index,v[start+mix(i+3298+start)%i].index);
    }
  }
  Split pick(Range src,U depth,Count total){
    if constexpr(mode==chronological)
      return {min<U>(depth,dims),0};
    fill(hist.begin(),hist.end(),Hist{});
    for(auto& e:src){
      auto& a=code[e.index];
      for(U k=0;k<dims;++k)hist[k][a[k]].add(e.l.positive);
    }
    W best=total.pairs();
    Split result{dims,0};
    for(U i=0;i<dims;++i){
      auto test=[&](W cost,W mask){
        if(cost<best){best=cost;result={i,mask};}
      };
      if constexpr(mode==atom){
        auto bin=[&](W mask){
          Count yes;
          for(W m=mask;m;m&=m-1){
            auto b=hist[i][countr_zero(m)];
            yes.n+=b.n;yes.p+=b.p;
          }
          test(yes.pairs()+Count{total.n-yes.n,total.p-yes.p}.pairs(),mask);
        };
        if((i%88)%11==10)bin(2);
        else if(i<88)for(W m:{0xAAAA,0xCCCC,0xF0F0,0xFF00})bin(m);
        else for(W m:qtest)bin(m);
      }else {
        W sum=0;
        for(auto h:hist[i])sum+=h.pairs();
        test(sum,0);
      }
    }
    return result;
  }

  using Offsets=array<U,branches+1>;
  Offsets divide(Range r,Split s){
    Offsets begin{};
    auto value=[&](const Entry& e)->U{
      U q=code[e.index][s.col];
      if constexpr(mode==atom)return (s.mask>>q)&1;
      return q;
    };
    for(auto& e:r)++begin[value(e)+1];
    partial_sum(begin.begin(),begin.end(),begin.begin());
    auto pos=begin;
    for(auto& e:r)aux[pos[value(e)]++]=e;
    copy_n(aux.begin(),r.size(),r.begin());
    return begin;
  }
  void visit(Range src,Range dst,U depth){
    Count total{};
    for(auto& e:src)total.add(e.l.positive);
    if(!total.n)return;
    auto& s=score;
    if(!total.p){
      ++s.leaves;s.first+=src.front().l.cost;
      s.neg_tests+=W(depth)*src.size();
      if(src.size()>1){++s.repeats;s.repeated+=src.size();}
      for(auto& e:src){
        s.own.add(e.l);
        if(e.l.group!=src.front().l.group)s.beyond+=e.l.cost;
      }
      if(!dst.empty()){
        ++s.hit;
        bool ok=true;
        for(auto& e:dst){s.other.add(e.l);ok&=!e.l.positive;}
        if(ok)for(auto& e:dst)s.clean.add(e.l);
        else ++s.broken;
      }
      return;
    }
    auto next=pick(src,depth,total);
    if(next.col==dims){
      s.impure+=total.n;
      return;
    }
    ++s.nodes;s.tests+=src.size();
    auto a=divide(src,next),b=divide(dst,next);
    for(U i=0;i<branches;++i)if(a[i]<a[i+1])
      visit(src.subspan(a[i],a[i+1]-a[i]),dst.subspan(b[i],b[i+1]-b[i]),depth+1);
  }
  Partition(const Corpus& a,const Corpus& b,bool control):aux(max(a.size(),b.size())),hist(dims){
    code.reserve(a.size()+b.size());v.reserve(a.size()+b.size());
    add(a,control);add(b,control);
    for(auto& x:a)score.local.add(x.tag);
    for(auto& x:b)score.foreign.add(x.tag);
    visit(Range(v).first(a.size()),Range(v).subspan(a.size()),0);
    require(score.own.neg+score.impure==score.local.neg,"lost negative labels");
    if constexpr(rows||mode==literal)if(!control)
      require(!score.impure,"ambiguous rolling history");
  }
};
template<Mode mode=chronological>
Score run(const Corpus& a,const Corpus& b,bool control,Mode pick){
  if(mode==pick)return Partition<mode>(a,b,control).score;
  if constexpr(mode!=atom)return run<Mode(mode+1)>(a,b,control,pick);
  throw runtime_error("invalid mode");
}
} // namespace

int main(int argc,char** argv){
  require(argc==3,"usage: partitions output_dir 16|40");
  U horizon=stoul(argv[2]);
  require(horizon==16||horizon==40,"expected 16 or 40 rows");
  auto table=make_unique<Tables>();
  auto a=data("A",horizon,*table),b=data("B",horizon,*table);
  ofstream out(string(argv[1])+"/partitions"+to_string(horizon)+".csv");
  csv(out,"source","horizon","feature","control","positives","rejected","rejected_work","costly",
      "other_positives","other_rejected","other_work","other_costly","nodes","leaves","unclassified",
      "caught","work","all_tests","negative_tests","reused_leaves","reused_cases","first_work",
      "different19_work","hit_leaves","broken_leaves","hit_positive","hit_negative","hit_work",
      "hit_costly","clean_negative","clean_work","clean_costly");
  // One set of input data, one working partition per thread.
  array<ostringstream,24> lines;
  #pragma omp parallel for schedule(dynamic,1)
  for(U task=0;task<lines.size();++task){
    Mode m=Mode(task/4);
    bool control=task%4>=2,rev=task%2;
    auto score=run(rev?b:a,rev?a:b,control,m);
    score.emit(lines[task],rev?"B":"A",horizon,m,control);
    #pragma omp critical
    cerr<<"completed "<<task<<" ("<<modes[m]<<")\n";
  }
  for(auto& line:lines)out<<line.str();
  require(bool(out),"output failed");
}
