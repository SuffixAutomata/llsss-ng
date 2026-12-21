#include "observed.hpp"
using namespace fragments;

int main(int argc,char** argv) {
  require(argc==2,"usage: observed output_dir");
  ofstream out(string(argv[1])+"/traces.csv");
  csv(out,"root","set","members","probe","kept","capped","lower_equal","below_lower","no_bound");
  for(string s:{"A","B"}){
    auto seed=trialseed(s);
    auto all=trials(s);
    auto lag=observed(s,"lag");
    auto keys=recorded_keys(s);
    W found=0,failures=0,bad=0;
    vector<Trial> ok;
    vector<uint8_t> member(all.size());
    #pragma omp parallel for schedule(static) reduction(+:found,failures,bad)
    for(U i=0;i<all.size();++i){
      auto& t=all[i];
      auto it=lower_bound(keys.begin(),keys.end(),key(t));
      if(it!=keys.end() && *it==key(t)){
        ++found;
        member[i]=1;
        failures+=(t.path!=lag[it-keys.begin()].path);
      }else bad+=t.alive;
    }
    require(!failures && !bad,"inconsistent overlap or kept input");
    for(U i=0;i<all.size();++i)if(member[i])ok.push_back(all[i]);
    auto emit=[&](string mode,const vector<Trial>& a){
      W probes=0,alive=0,capped=0,invalid=0,equal=0,below=0;
      U len=min(24ul,seed.bound.size());
      #pragma omp parallel for schedule(static) reduction(+:probes,alive,capped,invalid,equal,below)
      for(U i=0;i<a.size();++i){
        auto& t=a[i];probes+=t.probe;alive+=t.alive;capped+=t.capped;
        invalid+=!legal(t,seed);
        if(len){
          auto c=lexicographical_compare_three_way(t.path.begin(),t.path.begin()+len,
                                                   seed.bound.begin(),seed.bound.begin()+len);
          equal+=c==0;below+=c<0;
        }
      }
      require(!invalid,"unexpected rule violation");
      csv(out,s,mode,a.size(),probes,alive,capped,equal,below,!len);
    };
    emit("all",all);emit("lag",lag);emit("ok16",ok);
    cerr<<s<<' '<<found<<" shared keys\n";
  }
}
