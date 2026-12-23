#pragma once
// Known past. In a path segment, remember the rows lacking a defining
// output equation and the least populated remaining time phase. The
// other rows are determined by one sweep around physical time.
#include <rlife/row_cycle.hpp>

namespace repr {
struct PhasePlan {
  const rlife::llsss::rows::Order& order;
  const int p,start,length;
  int pivot=0;
  int count[9]{},partial[9]{};
  PhasePlan(const rlife::llsss::rows::Order& o,int offset,int n):
      order(o),p(o.p),start(offset%p),length(n) {
    // Indices are residues relative to the start of the stored suffix.
    for(int i=0;i<p;++i) {
      int b=order.back[(start+i)%p];
      count[i]=(n+p-1-i)/p;
      partial[i]=count[i] && (i+p*count[i]-b>=n);
      if(count[i]-partial[i]<count[pivot]-partial[pivot]) pivot=i;
    }
  }
  template<class Fn> void fields(Fn visit) const {
    for(int t=pivot;t<length;t+=p) visit(t);
    for(int i=0;i<p;++i) if(i!=pivot && partial[i]) visit(i+p*(count[i]-1));
  }
  template<class Fn> bool equations(Fn visit) const {
    int i=pivot;
    for(int step=1;step<p;++step) {
      i=(order.next[(start+i)%p]+p-start)%p;
      int b=order.back[(start+i)%p];
      for(int j=0,t=i;j<count[i]-partial[i];++j,t+=p) {
        int center=t-b;
        if(!visit(t,center-p,center,center+p)) return false;
      }
    }
    return true;
  }
};
} // namespace repr
