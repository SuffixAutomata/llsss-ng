#include "families.hpp"
using namespace fragments;

namespace {
struct Branch {U id,begin,end;};
struct Pair {U h,left,right;};
struct Moment {
  W pairs=0,row_same=0,edits=0,sites=0,mask_diff=0,raw_diff=0,halo_diff=0,
    same_rule=0,forced=0,different_next=0,history_diff=0,width=0;
  void add(const Moment& b) {
    pairs+=b.pairs;row_same+=b.row_same;edits+=b.edits;sites+=b.sites;mask_diff+=b.mask_diff;
    raw_diff+=b.raw_diff;halo_diff+=b.halo_diff;same_rule+=b.same_rule;
    forced+=b.forced;different_next+=b.different_next;history_diff+=b.history_diff;width+=b.width;
  }
};
struct Study {
  vector<Moment> age;
  vector<Pair> events;
  W forks=0,comparisons=0,measured=0,best=0,first=0,small_total=0;
  explicit Study(U d):age(d+1){}
  void add(const Study& q) {
    forks+=q.forks;comparisons+=q.comparisons;measured+=q.measured;best+=q.best;
    first+=q.first;small_total+=q.small_total;
    for(U i=0;i<age.size();++i)age[i].add(q.age[i]);
  }
  void emit(ostream& out,U d){
    for(U i=0;i<=d;++i) {
      auto& a=age[i];
      csv(out,d,i,forks,a.pairs,a.row_same,a.edits,a.sites,a.raw_diff,a.mask_diff,a.halo_diff,
          a.same_rule,a.forced,a.different_next,a.history_diff,a.width,comparisons,measured,
          best,first,small_total);
    }
  }
};
void observe(Study& stats,const R* a,const R* b,Geo g,U d){
  R ever=0;
  U count=0;
  int p=g.p,k=g.k;
  for(int t=0;t<=int(d);++t){
    auto& z=stats.age[t];
    R diff=a[t]^b[t];
    ++z.pairs;
    ever|=diff;count+=popcount(diff);
    z.width+=bit_width(ever)-countr_zero(ever);
    z.row_same+=!diff;z.edits+=popcount(diff);z.history_diff+=count;
    R u=a[t-2*p]^b[t-2*p],v=a[t-p]^b[t-p],w=a[t-p+k]^b[t-p+k];
    R changed=u|v;
    U touched=(w|changed|(changed<<1)|(changed>>1))&((1u<<g.w)-1);
    z.sites+=g.w;z.raw_diff+=popcount(touched);
    U affected=0;bool failA=false,failB=false;
    // Compare the two residual tests and the two observed choices.
    // Any swapping check is a lookup in an individual local truth table.
    for(int x=g.mirror?0:-1;x<=int(g.w);++x) {
      bool halo=x<0 || x==int(g.w);
      if(!halo && !(touched>>x&1))continue;
      U ma=g.mask(a[t-2*p],a[t-p],a[t-p+k],x,false);
      U mb=g.mask(b[t-2*p],b[t-p],b[t-p+k],x,false);
      if(halo){ma&=3;mb&=3;} // exterior sees just one unknown
      if(ma==mb)continue;
      if(halo)++z.halo_diff;else ++affected;
      failA|=!(ma>>g.three(b[t],x)&1);
      failB|=!(mb>>g.three(a[t],x)&1);
    }
    z.mask_diff+=affected;z.same_rule+=affected==0;
    z.forced+=failA||failB;z.different_next+=diff!=0;
    require(diff || !(failA||failB),"unchanged observed choice rejected");
    if(t==p-k)require(failA && failB,"original perturbation failed to propagate");
  }
}
template<class B>
void best_pair(Study& study,const Tree& t,U d,const Branch& a,const Branch& b){
  U n=a.end-a.begin,m=b.end-b.begin;
  if(W(n)*m>256)return;
  array<B,256> A,Bs;
  R r[64];
  auto get=[&](U i){
    t.past(i,r,d+1);return pack<B>(r,d+1,t.g.w);
  };
  for(U i=0;i<n;++i)A[i]=get(a.begin+i);
  for(U i=0;i<m;++i)Bs[i]=get(b.begin+i);
  U best=UINT32_MAX;
  for(U i=0;i<n;++i)for(U j=0;j<m;++j)best=min(best,(A[i]^Bs[j]).weight());
  study.best+=best;study.first+=(A[0]^Bs[0]).weight();++study.measured;
  study.small_total+=n*m;
}
void run(const Tree& t,U d,ostream& out,ofstream* saved){
  vector<Study> local(t.height()+1,Study(d));
  #pragma omp parallel for schedule(dynamic,1)
  for(U h=2*t.g.p+1+d;h<=t.height();++h){
    vector<Branch> group;
    auto& q=local[h];
    U start=t.level[h],end=t.level[h+1],left=start;
    while(left<end){
      U child=t.up(left,d),right=left+1;
      while(right<end && t.up(right,d)==child)++right;
      if(!group.empty() && t.edge[group.back().id].parent!=t.edge[child].parent)group.clear();
      if(group.size()==1)++q.forks;
      Branch next{child,left,right};
      for(auto b:group) {
        if(popcount(U(t.edge[b.id].value^t.edge[child].value))!=1)continue;
        ++q.comparisons;
        // For each original edit choose the first archived descendant
        // under each child, without looking at how much they disagree.
        R a[96]{},z[96]{};U p=2*t.g.p;
        t.past(b.begin,a,p+d+1);t.past(left,z,p+d+1);
        observe(q,a+p,z+p,t.g,d);
        if(saved)q.events.push_back({h-d,b.begin,left});
        if((d+1)*t.g.w<=256)best_pair<Bits<4>>(q,t,d,b,next);
        else best_pair<Bits<10>>(q,t,d,b,next);
      }
      group.push_back(next);
      left=right;
    }
  }
  Study sum(d);
  for(auto& x:local){
    sum.add(x);
    if(saved)saved->write((const char*)x.events.data(),x.events.size()*sizeof(Pair));
  }
  sum.emit(out,d);
  out.flush();
  cerr<<d<<" later: "<<sum.age[0].pairs<<" pairs\n";
}
} // namespace

int main(int argc,char** argv){
  require(argc==4,"usage: propagate scratch_dir output_dir series");
  string s=argv[3];
  Tree t(string(argv[1])+"/"+s+".bin",false);
  ofstream out(string(argv[2])+"/"+s+".spread.csv");
  csv(out,"horizon","age","forks","pairs","row_same","bits","sites","touched","changed","halo",
      "same_inside","cross_fails","different_choice","cumulative_bits","cumulative_span",
      "edits","small_pairs","min_hamming","first_hamming","small_combinations");
  for(U d:{t.g.p,2*t.g.p,3*t.g.p,5*t.g.p}){
    ofstream f;
    bool save=d==3*t.g.p;
    if(save)f.open(string(argv[1])+"/"+s+".events",ios::binary);
    run(t,d,out,save?&f:nullptr);
  }
}
