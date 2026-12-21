#pragma once
#include "observed.hpp"

namespace fragments {
// Minimal forbidden partial assignments in the observed finite set.
// Membership is tested by bitset intersection over archived records.
// No formulas are given to a solver, and no CA transitions are generated.
constexpr U variables=160,lit=2*variables;
using Clause=array<R,4>;
inline U literal(const Trial& t,U x){return 2*x+((t.path[8+x/10]>>(x%10))&1);}
inline U paircode(U a,U b){return a*lit+b;}
inline U triplecode(U a,U b,U c){return (a*lit+b)*lit+c;}
inline U after(U a){return 2*((a>>1)+1);}

struct Antecedents {
  vector<W> single,pair;
  vector<uint8_t> one,two,three;
  array<vector<Clause>,5> clauses;
  U n,words;
  W* atom(U a){return single.data()+W(a)*words;}
  W* both(U a,U b){return pair.data()+W(paircode(a,b))*words;}
  bool intersection(const W* a,const W* b)const{
    for(U i=0;i<words;++i)if(a[i]&b[i])return true;
    return false;
  }
  explicit Antecedents(vector<Trial> pos,U degree):n(pos.size()),words((n+63)/64) {
    require(degree>=1&&degree<=4 && n>0 && n<100000,"invalid positive list");
    // Spread similar chronological records over bitset words.
    for(U i=n;i>1;--i)swap(pos[i-1],pos[mix(i)%i]);
    single.resize(W(lit)*words);one.resize(lit);
    for(U j=0;j<n;++j)for(U i=0;i<variables;++i)atom(literal(pos[j],i))[j>>6]|=W(1)<<(j&63);
    for(U a=0;a<lit;++a){
      one[a]=intersection(atom(a),atom(a));
      if(!one[a])clauses[1].push_back({R(a)});
    }
    if(degree==1)return;
    pair.resize(W(lit)*lit*words);two.resize(lit*lit);
    for(U a=0;a<lit;++a)if(one[a])
      for(U b=after(a);b<lit;++b)if(one[b]){
        W* p=both(a,b);auto s=atom(a),t=atom(b);
        W any=0;
        for(U j=0;j<words;++j){p[j]=s[j]&t[j];any|=p[j];}
        two[paircode(a,b)]=any!=0;
        if(!any)clauses[2].push_back({R(a),R(b)});
      }
    if(degree==2)return;
    three.resize(lit*lit*lit);
    vector<array<vector<Clause>,2>> lists(lit);
    #pragma omp parallel for schedule(dynamic,1)
    for(U a=0;a<lit;++a)if(one[a]){
      for(U b=after(a);b<lit;++b)if(two[paircode(a,b)])
        for(U c=after(b);c<lit;++c)if(two[paircode(a,c)]&&two[paircode(b,c)]){
          bool ok=intersection(both(a,b),atom(c));
          three[triplecode(a,b,c)]=ok;
          if(!ok)lists[a][0].push_back({R(a),R(b),R(c)});
        }
    }
    if(degree==4){
      #pragma omp parallel for schedule(dynamic,1)
      for(U a=0;a<lit;++a)if(one[a]){
        for(U b=after(a);b<lit;++b)if(two[paircode(a,b)])
          for(U c=after(b);c<lit;++c)if(three[triplecode(a,b,c)]){
            auto p=both(a,b);
            for(U d=after(c);d<lit;++d)if(three[triplecode(a,b,d)] && three[triplecode(a,c,d)] &&
                three[triplecode(b,c,d)] && !intersection(p,both(c,d)))
              lists[a][1].push_back({R(a),R(b),R(c),R(d)});
          }
      }
    }
    for(U a=0;a<lit;++a)for(U j=0;j<2;++j)
      clauses[j+3].insert(clauses[j+3].end(),lists[a][j].begin(),lists[a][j].end());
  }
};

inline bool stencil(Clause q,U k){
  int origin=q[0]/20,x=q[0]/2%10;
  for(int t:{origin,origin+8,origin+16,origin+5})for(int u=max(0,x-1);u<=x+1;++u){
    bool ok=true;
    for(U j=0;j<k;++j){
      int r=t-q[j]/20;
      int dx=abs(u-int(q[j]/2%10));
      if(!((r==5 && dx==0) || ((r==0||r==8||r==16) && dx<=1))){ok=false;break;}
    }
    if(ok)return true;
  }
  return false;
}
inline bool allowed(Clause q,U k,string_view region) {
  if(region=="any")return true;
  if(region=="end")return q[0]/20>=11;
  if(region=="row")return q[0]/20==q[k-1]/20;
  if(region=="stencil")return stencil(q,k);
  if(region=="strip3"){
    U a=10,b=0;for(U j=0;j<k;++j){a=min<U>(a,q[j]/2%10);b=max<U>(b,q[j]/2%10);}
    return b-a<=2;
  }
  require(region=="phase_pair","invalid scope");
  U p=0;
  for(U j=0;j<k;++j)p|=1u<<(q[j]/20%8);
  if(popcount(p)==1)return true;
  for(int j=0;j<8;++j)if(p==((1u<<j)|(1u<<((j+3)%8))))return true;
  return false;
}

struct TileBits {
  array<W,lit> lanes{};
  W current=0,all=0;
};
struct Count {
  W n=0,work=0,slow=0,kept=0,capped=0,alive_work=0;
  void add(const Trial& t){
    ++n;work+=t.probe;kept+=t.alive;capped+=t.capped;
    if(t.alive)alive_work+=t.probe;
    if(!t.alive && t.probe>=1024)slow+=t.probe;
  }
  void merge(const Count& b){
    n+=b.n;work+=b.work;slow+=b.slow;kept+=b.kept;capped+=b.capped;alive_work+=b.alive_work;
  }
};
struct Batches {
  span<const Trial> a;
  vector<TileBits> b;
  explicit Batches(span<const Trial> v):a(v),b((a.size()+63)/64){
    #pragma omp parallel for schedule(static)
    for(U j=0;j<b.size();++j){
      auto& x=b[j];
      U end=min<U>(64,a.size()-64*j);
      for(U i=0;i<end;++i){
        W z=W(1)<<i;
        for(U k=0;k<variables;++k)x.lanes[literal(a[64*j+i],k)]|=z;
        x.all|=z;
      }
    }
  }
  void clear(){
    for(auto& x:b)x.current=0;
  }
  // Cumulative. Test all partial assignments of this size on 64
  // archive members at once. Check the covered/retained overlap too.
  template<U k>
  Count apply(const vector<Clause>& p){
    vector<Count> counts(omp_get_max_threads());
    #pragma omp parallel for schedule(dynamic,16)
    for(U j=0;j<b.size();++j){
      auto& x=b[j];
      const auto& v=x.lanes;
      W sum=x.current;
      if(sum!=x.all)for(U i=0;i<p.size();++i){
        auto q=p[i];
        W m=v[q[0]];
        if constexpr(k>=2)m&=v[q[1]];
        if constexpr(k>=3)m&=v[q[2]];
        if constexpr(k>=4)m&=v[q[3]];
        sum|=m;
        if((i&63)==63 && sum==x.all)break;
      }
      x.current=sum;
      auto& n=counts[omp_get_thread_num()];
      for(;sum;sum&=sum-1)n.add(a[j*64+countr_zero(sum)]);
    }
    Count n;
    for(auto& q:counts)n.merge(q);
    return n;
  }
  Count update(const vector<Clause>& clauses,U k){
    switch(k){
      case 1:return apply<1>(clauses);
      case 2:return apply<2>(clauses);
      case 3:return apply<3>(clauses);
      case 4:return apply<4>(clauses);
      default:throw runtime_error("invalid degree");
    }
  }
};
} // namespace fragments
