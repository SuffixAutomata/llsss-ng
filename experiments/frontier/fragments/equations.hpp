#pragma once
#include "blocker.hpp"

namespace fragments {
struct Scope {
  const Blocker* table;
  int id[10];
  U fixed;
};
struct Contact {U factor,bit;};
struct Layout {
  Geo geo;
  U span,rows,width;
  array<Blocker,6> tables;
  vector<Scope> scope;
  vector<vector<Contact>> touches;
  Layout(const Layout&)=delete;
  Layout& operator=(const Layout&)=delete;
  explicit Layout(Geo geo,U length=0):geo(geo),span(geo.w+1+(!geo.mirror)),
       rows(length?length:geo.p*3+1),width(geo.w),tables(blockers(geo)),scope(span*rows),touches(width*rows){
    for(auto& table:tables)table.verify();
    int p=geo.p,w=width,lo=geo.mirror?0:-1;
    for(int t=0;t<int(rows);++t)for(int x=lo;x<=w;++x){
      U f=t*span+x-lo;
      auto& a=scope[f];
      U side=x==0?(geo.mirror==2?1:geo.mirror==1?4:5):x==w-1?2:(x==w||x<0)?3:0;
      a.table=&tables[side];
      U k=0;
      auto add=[&](int y,int c){
        U z=1u<<k;
        a.id[k++]=w*y+c;
        if(y<=0)a.fixed|=z;
        if(y>=0)touches[y*w+c].push_back({f,z});
      };
      int target=t-p+int(geo.k);
      for(int y:{t-2*p,t-p,target,t}){
        int d=y==target?0:1;
        for(int c=max(0,x-d);c<=min(w-1,x+d);++c)add(y,c);
      }
      require(k==a.table->k,"wrong scope size");
    }
  }
};
} // namespace fragments
