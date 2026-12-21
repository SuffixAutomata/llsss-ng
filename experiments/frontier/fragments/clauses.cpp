#include "clauses.hpp"
using namespace fragments;

int main(int argc,char** argv){
  require(argc==4,"usage: clauses output_dir A|B|pool|controlA|controlB maximum_order");
  string test=argv[2],base=string(argv[1])+"/"+test;
  U degree=stoul(argv[3]);
  vector<Trial> pos;
  vector<string> roots=test=="pool"?vector<string>{"A","B"}:vector<string>{test.substr(test.size()-1)};
  for(auto& root:roots){
    auto a=trials(root);
    U want=count_if(a.begin(),a.end(),[](auto& t){return t.alive;});
    if(test.starts_with("control")){
      // Same cardinality as the kept set. Membership entirely independent
      // of labels. The original trial order is not used for selecting it.
      for(U j=a.size();j>1;--j)swap(a[j-1],a[mix(j+581)%j]);
      pos.insert(pos.end(),a.begin(),a.begin()+want);
    }else for(auto& t:a)if(t.alive)pos.push_back(t);
  }
  cerr<<test<<" reference paths "<<pos.size()<<'\n';
  Antecedents h(pos,degree);
  for(U k=1;k<=degree;++k)cerr<<k<<" minimal missing assignments "<<h.clauses[k].size()<<'\n';
  ofstream out(base+".clauses.csv");
  csv(out,"cohort","positives","region","k","minimal","tests","paths","work","rejected",
      "rejected_work","costly_work","hit","hit_work","hit_costly","hit_kept","hit_capped","hit_kept_work");
  for(auto& root:roots){
    auto a=trials(root);Batches v(a);
    Count all;for(auto& t:a)all.add(t);
    for(string region:{"row","stencil","strip3","phase_pair","end","any"}){
      if(test!=root && region!="any")continue;
      U terms=0;
      v.clear();
      for(U k=1;k<=degree;++k){
        vector<Clause> p;
        for(auto q:h.clauses[k])if(allowed(q,k,region))p.push_back(q);
        // Mix the scopes to improve early termination within large blocks.
        for(U j=p.size();j>1;--j)swap(p[j-1],p[mix(j)%j]);
        terms+=p.size();
        auto m=v.update(p,k);
        if(!test.starts_with("control"))require(m.kept==0,"dropped positive");
        csv(out,root,pos.size(),region,k,p.size(),terms,all.n,all.work,all.n-all.kept,
            all.work-all.alive_work,all.slow,m.n,m.work,m.slow,m.kept,m.capped,m.alive_work);
        out.flush();
      }
      cerr<<root<<" "<<region<<" ready\n";
    }
  }
}
