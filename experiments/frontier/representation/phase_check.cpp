// Test the dependency schedule independently of any rule, including
// the tiled ordering at unreduced speeds. No pattern generation.
#include "tape.hpp"
#include "phase_code.hpp"

using namespace repr;
int main() {
  using rlife::llsss::Geometry;
  using rlife::llsss::rows::Order;
  std::cout<<"p,k,tile,cases,fields,derived\n";
  for(int p=2;p<=9;++p) for(int k=1;k<p;++k) {
    Order rule(Geometry::parse(std::to_string(k)+"c"+std::to_string(p)+"-f2b"));
    U count=0;
    Word sent=0,calculated=0;
    for(int start=0;start<p;++start) for(int n=0;n<=512;++n) {
      std::vector<Byte> covered(n);
      auto visit=[&](int i,Byte mark) {
        require(i>=0 && i<n && !covered[i],"site repeated");
        covered[i]=mark;
      };
      PhasePlan plan(rule,start,n);
      int fields=0;
      plan.fields([&](int i){visit(i,1);++fields;});
      plan.equations([&](int i,int top,int middle,int bottom) {
        require(top==middle-p && bottom==middle+p && top>=-2*p && bottom<n,"offset error");
        int input=(start+bottom)%p;
        require(middle+rule.jump[input]==i,"output relation");
        for(int j:{top,middle,bottom}) require(j<0 || covered[j],"data dependency");
        visit(i,2);
        return true;
      });
      int used[9]{};
      int trailing=0;
      for(int i=0;i<n;++i) {
        require(covered[i],"missing site");
        int needed=i+p-rule.back[(start+i)%p];
        if(needed>=n) {require(covered[i]==1,"missing terminal");++trailing;}
        else ++used[(start+i)%p];
      }
      require(fields==trailing+*std::min_element(used,used+p),"wrong storage");
      if(rule.tile==1) require(fields==std::min(n,p-k)+std::max(0,n-p+k)/p,"constant jump mismatch");
      sent+=fields;calculated+=n-fields;++count;
    }
    std::cout<<p<<','<<k<<','<<rule.tile<<','<<count<<','<<sent<<','<<calculated<<'\n';
  }
}
