#include "flips.hpp"
using namespace fragments;
namespace {
struct Profile {
  W count=0,work=0,both=0,alive=0;
};
struct Stat {
  W families=0,n=0,edges=0,valid_edges=0,positives=0,mixed=0,failures=0,all_positive=0;
  W all_work=0,negative_work=0,discount=0,matched=0,active_negative=0;
  double expected_pos=0,expected_mix=0,delta=0,expected_delta=0;
};
struct Opportunity {
  U a,b,weight;
};
void analyze(string root,ostream& out,ostream& labels){
  auto a=trials(root);
  Ports ports(a);
  vector<W> edges(a.size());
  #pragma omp parallel for schedule(static)
  for(U i=0;i<a.size();++i){
    W z=0;
    for(U j=0;j<bits;++j)if(ports.across(i,j,false)!=empty_id)z|=W(1)<<j;
    edges[i]=z;
  }
  map<tuple<U,U,U>,Profile> hist;
  Stat s;
  vector<bool> used(a.size());
  vector<Opportunity> choices;
  for(auto [l,r]:families(a,5)){
    ++s.families;choices.clear();
    U m=0,k=0;double logsum=0,sq=0;
    W pairs=0;
    for(U i=l;i<r;++i){
      auto& t=a[i];s.all_work+=t.probe;
      U ok=0,cap=0;
      if(!t.alive){
        s.negative_work+=t.probe;
        if(edges[i])s.active_negative+=t.probe;
      }
      double h=log2(1.+t.probe);
      if(!t.capped){++m;k+=t.alive;logsum+=h;sq+=h*h;}
      for(W z=edges[i];z;z&=z-1){
        U j=ports.across(i,countr_zero(z),false);
        require(j>=l&&j<r,"literal edge across subtrees");
        auto& v=a[j];
        ok+=v.alive && !v.capped;cap+=v.capped;
        if(i>j)continue;
        ++s.edges;
        if(!t.alive&&!v.alive)choices.push_back({i,j,min(t.probe,v.probe)});
        if(t.capped||v.capped)continue;
        ++pairs;++s.valid_edges;
        s.mixed+=t.alive!=v.alive;s.positives+=t.alive&&v.alive;
        s.failures+=!t.alive&&!v.alive;
        double diff=h-log2(1.+v.probe);s.delta+=diff*diff;
      }
      if(!t.alive){
        auto& b=hist[{ok,cap,U(t.probe>=1024)}];
        ++b.count;b.work+=t.probe;b.both+=popcount(edges[i]);b.alive+=ok;
      }
    }
    s.n+=m;s.all_positive+=k;
    if(pairs){
      // Matched null: uniformly permute uncapped outcome/cost labels
      // over uncapped vertices sharing exactly the first 19 rows.
      double z=double(pairs)/m/(m-1);
      s.expected_pos+=z*k*(k-1);
      s.expected_mix+=z*2*k*(m-k);
      s.expected_delta+=z*2*(m*sq-logsum*logsum);
    }
    sort(choices.begin(),choices.end(),[](auto a,auto b){
      if(a.weight!=b.weight)return a.weight>b.weight;
      return tie(a.a,a.b)<tie(b.a,b.b);
    });
    for(auto [i,j,w]:choices)if(!used[i]&&!used[j]){
      used[i]=used[j]=true;
      ++s.matched;s.discount+=w;
    }
  }
  csv(out,root,s.families,s.n,s.all_positive,s.edges,s.valid_edges,s.positives,s.mixed,s.failures,
      s.expected_pos,s.expected_mix,s.delta,s.expected_delta,s.all_work,s.negative_work,s.active_negative,
      s.matched,s.discount);
  for(auto& [key,p]:hist)csv(labels,root,get<0>(key),get<1>(key),get<2>(key),p.count,p.work,p.both,p.alive);
}
} // namespace
int main(int argc,char** argv){
  require(argc==2,"usage: outcomes output_dir");
  ofstream out(string(argv[1])+"/outcomes.csv"),labels(string(argv[1])+"/necessary.csv");
  out<<setprecision(14);
  csv(out,"root","families","uncapped","confirmed","edges","uncapped_edges","both","mixed","neither",
      "null_both","null_mixed","log_squared","null_log_squared","work","failed_work","active_failed_work",
      "matched","smaller_work");
  csv(labels,"root","confirmed_neighbors","capped_neighbors","costly","rejections","work","degree","incidences");
  for(string s:{"A","B"})analyze(s,out,labels);
}
