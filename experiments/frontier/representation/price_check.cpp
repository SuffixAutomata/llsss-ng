// Check the one-node induction step against an independent scheduler.
// Unknown later siblings may succeed or fail. Finish paused children
// from the saved position, never double-counting an earlier attempt.
#include "price.hpp"
using namespace repr;
int main() {
  std::cout<<"width,cases,equal,slack,max_slack\n";
  for(U n=1;n<=5;++n) {
    Word count=0,equal=0,slack=0;
    U peak=0;
    for(U code=0;code<(1u<<(2*n));++code) {
      U cost[5]{};
      for(U j=0;j<n;++j) cost[j]=1+((code>>(2*j))&3);
      for(U rank=0;rank<n;++rank) {
        U before=std::accumulate(cost,cost+rank,0u);
        for(U later=0;later<(1u<<(n-rank-1));++later)
        for(U age=1;age<=before+cost[rank]+1;++age)
        for(U ticket=1;ticket<=5;++ticket)
        for(U choice=0;choice<=n;++choice) {
          U hits=(2*later+1)<<rank;
          U done[5]{},clock=0;
          bool found=false;
          auto work=[&](U j,U budget) {
            while(!found && budget && done[j]<cost[j]) {
              ++clock;++done[j];--budget;
              found=done[j]==cost[j] && ((hits>>j)&1);
            }
          };
          U current=0;
          while(!found && current<n && clock<age) {
            work(current,age-clock);
            if(done[current]==cost[current]) ++current;
          }
          if(!found) {
            if(choice==n) {
              if(done[current] && current+1<n) work(current+1,ticket);
            } else if(choice) work(choice,ticket);
          }
          for(U j=0;j<n;++j) work(j,4);
          require(found,"discarded the original winner");
          for(U extra:{0,1,4}) {
            U bound=promote_price(before,rank?cost[rank-1]:0,rank,n,cost[rank]+extra,
                                  age,ticket,choice==n,choice);
            require(clock<=bound,"unsafe price");
            ++count;equal+=clock==bound;slack+=bound-clock;peak=std::max(peak,bound-clock);
          }
        }
      }
    }
    std::cout<<n<<','<<count<<','<<equal<<','<<slack<<','<<peak<<'\n';
  }
}
