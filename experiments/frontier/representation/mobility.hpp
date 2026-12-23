#pragma once
// Edges are substitutions in one fixed archived language. A clique
// groups records agreeing outside a chosen row, set of sites or word.
// No candidate absent from the input is ever evaluated.
#include "features.hpp"
#include "../fragments/observed.hpp"
#include <cstring>
#include <sstream>

namespace repr {
using Path=std::array<Row,24>;
constexpr U big=std::numeric_limits<U>::max();

struct Dsu {
  std::vector<int> link;
  explicit Dsu(U n):link(n,-1) {}
  U root(U a) {
    U v=a;
    while(link[v]>=0) v=link[v];
    while(a!=v) {U next=link[a];link[a]=v;a=next;}
    return v;
  }
  void join(U i,U j) {
    i=root(i);j=root(j);
    if(i==j) return;
    if(link[i]>link[j]) std::swap(i,j);
    link[i]+=link[j];link[j]=i;
  }
};
struct Move {
  std::string name;
  U kind,parameter=0;
};
enum Type:U { Zero, Literal, Basis, Tail, Strip, BasisRow, Phase, Prefix, Adjacent };
inline std::vector<Move> menu() {
  std::vector<Move> out{{"none",Zero},{"literal",Literal},{"end",Tail},
                         {"end_row",Strip,0},{"end_col",Strip,1},{"end_cols",Strip,2},
                         {"rows3",BasisRow,3},{"words",Phase},
                         {"prefix19",Prefix,19},{"prefix22",Prefix,22},
                         {"adjacent",Adjacent}};
  for(U k=3;k<8;++k) out.push_back({"basis"+std::to_string(k),Basis,k});
  return out;
}

struct Incidence {
  std::vector<U> boundary{0},members,where,which;
  U size() const {return boundary.size()-1;}
  std::span<const U> list(U j) const {
    return std::span(members).subspan(boundary[j],boundary[j+1]-boundary[j]);
  }
  std::span<const U> groups(U x) const {
    return std::span(which).subspan(where[x],where[x+1]-where[x]);
  }
  void end() {
    require(members.size()<big && boundary.size()<big,"graph too big");
    if(members.size()>boundary.back()+1) boundary.push_back(members.size());
    else members.resize(boundary.back());
  }
  void index(U n) {
    which.resize(members.size());
    where.assign(n+1,0);
    for(U x:members) ++where[x+1];
    std::partial_sum(where.begin(),where.end(),where.begin());
    auto p=where;
    for(U j=0;j<size();++j) for(U x:list(j)) which[p[x]++]=j;
  }
};

// Index a projection with two words. The literal comparison checks
// all the earlier rows explicitly, including on a hash collision.
struct Key {
  Word lo=0,hi=0;
  bool operator==(const Key&) const=default;
};
struct Build {
  const std::vector<Trial>& rows;
  U n,mask;
  std::vector<Key> key;
  std::vector<U> next,slots,heads;
  Incidence g;
  bool literal=false;
  explicit Build(const std::vector<Trial>& data):
      rows(data),n(rows.size()),mask(std::bit_ceil(2*n)-1),
      key(n),next(n),slots(mask+1) {}
  U find(Key k,U src) const {
    U j=mix(k.lo^mix(k.hi+3109))&mask;
    while(slots[j]!=big) {
      U u=slots[j];
      if(k==key[u] && (!literal || !std::memcmp(rows[src].path.data(),rows[u].path.data(),19*sizeof(Row))))
        break;
      j=(j+1)&mask;
    }
    return j;
  }
  void chain(U u) {
    for(;u!=big;u=next[u]) g.members.push_back(u);
  }
  void group(U flips=0,bool distinct=false) {
    std::fill(slots.begin(),slots.end(),big);
    heads.clear();
    for(U i=0;i<n;++i) {
      auto& j=slots[find(key[i],i)];
      if(j==big) {
        next[i]=big;j=i;
      } else {
        require(!distinct,"nonunique determining set");
        if(next[j]==big) heads.push_back(j);
        next[i]=next[j];next[j]=i;
      }
    }
    for(U u:heads) {chain(u);g.end();}
    if(!flips) return;
    for(U u:slots) if(u!=big) {
      for(U b=0;b<flips;++b) {
        Key a=key[u];
        auto& word=b<50 ? a.lo:a.hi;
        Word bit=Word(1)<<(b<50?b:b-50);
        if(word&bit) continue;
        word|=bit;
        U j=slots[find(a,u)];
        if(j!=big) {
          chain(u);chain(j);g.end();
        }
      }
    }
  }
  static Word end(const Path& y) {
    Word z=0;
    for(U j=0;j<5;++j) z|=Word(y[19+j])<<(10*j);
    return z;
  }
  static Word anchor(const Path& y,U r) {
    return y[r]|(U(y[r+8])<<10);
  }
  Incidence make(Move move,bool reverse=false) {
    U type=move.kind,r=move.parameter;
    literal=type==Literal;
    if(type==Prefix) {
      for(U i=0;i<n;++i) {
        if(i && !std::equal(rows[i].path.begin(),rows[i].path.begin()+r,rows[i-1].path.begin())) g.end();
        g.members.push_back(i);
      }
      g.end();
    } else if(type==Adjacent) {
      for(U i=1;i<n;++i) {
        g.members.push_back(i-1);g.members.push_back(i);g.end();
      }
    } else if(type==Basis || literal || type==Tail) {
      for(U i=0;i<n;++i) {
        auto& y=rows[i].path;
        Word h=0;
        if(literal) for(U j=0;j<19;++j) h=h*65599+y[j];
        if(type==Basis) h=anchor(y,r);
        key[i]={end(y),h};
      }
      group(type==Basis?70:50,type!=Tail);
    } else if(type==Strip || type==BasisRow) {
      U count=type==BasisRow?7:r?11-r:5;
      for(U k=0;k<count;++k) {
        Word m=0;
        if(type==BasisRow || !r) {
          if(k<5) m=Word(1023)<<(10*k);
        } else {
          for(U j=0;j<5;++j) m|=((Word(1)<<r)-1)<<(10*j+k);
        }
        for(U i=0;i<n;++i) {
          auto& y=rows[i].path;
          Word a=type==BasisRow ? anchor(y,r) : 0;
          if(type==BasisRow && k>=5) a&=~(Word(1023)<<(10*(k-5)));
          key[i]={end(y)&~m,a};
        }
        group();
      }
    } else if(type==Phase) {
      for(U k=0;k<5;++k) {
        for(U i=0;i<n;++i) {
          auto code=fragments::key(rows[i]);
          Word x[2]{};
          for(U j=0,c=0;j<5;++j) if(j!=k) {
            x[c/2]|=Word(code[j])<<(30*(c%2));++c;
          }
          key[i]={x[0],x[1]};
        }
        group();
      }
    } else require(type==Zero,"bad move type");
    if(reverse) for(U i=0;i<g.size();++i)
      std::reverse(g.members.begin()+g.boundary[i],g.members.begin()+g.boundary[i+1]);
    g.index(n);
    return std::move(g);
  }
};

inline bool verified(const Trial& t) {return t.alive && !t.capped;}
struct Connectivity {
  U size=0,active=0,components=0,largest=0,in32=0,ship=0;
  void summary(const std::vector<Trial>& rows,U ref,Dsu& d,bool live) {
    for(U i=0;i<rows.size();++i) if(!live || verified(rows[i])) {
      ++size;
      int z=d.link[i];
      if(z<0) {
        ++components;largest=std::max(largest,U(-z));
        if(z<=-2) active-=z;
        if(z<=-32) in32-=z;
      }
    }
    if(ref!=none && (!live || verified(rows[ref]))) ship=-d.link[d.root(ref)];
  }
};
inline Connectivity report(const std::vector<Trial>& data,const Incidence& g,
                           std::string mode,U ref,bool live,std::ostream& out) {
  Dsu d(data.size());
  Word pairs=0,success=0;
  for(U i=0;i<g.size();++i) {
    U first=big,n=0,pos=0;
    for(U x:g.list(i)) {
      pos+=verified(data[x]);
      if(live && !verified(data[x])) continue;
      if(first==big) first=x;
      else d.join(x,first);
      pairs+=n++;
    }
    success+=Word(pos)*(pos-1)/2;
  }
  Connectivity info;
  info.summary(data,ref,d,live);
  out<<mode<<','<<live<<','<<info.size<<','<<info.active<<','<<info.components<<','
     <<info.largest<<','<<info.in32<<','<<info.ship<<','<<g.size()<<','<<g.members.size()
     <<','<<pairs<<','<<success<<'\n';
  return info;
}
} // namespace repr
