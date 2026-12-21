#include "relation.hpp"
using namespace fragments;

int main(int argc,char** argv) {
  require(argc==4,"usage: seams scratch_dir output_dir A|B");
  string root=argv[3];
  auto seed=trialseed(root);
  ofstream out(string(argv[2])+"/"+root+".seams.csv");
  Census::header(out);
  for(string mode:{"lag","all","kept","ok16"}){
    auto v=observed(root,mode);
    auto p=patches(v);
    vector<pair<Seam,bool>> shapes;
    for(U w:{2u,1u,3u}){
      if(mode=="ok16" && w!=2)continue;
      for(U x=1;x+w<10;++x){
        auto s=make_seam(10,24,array{x},w);
        shapes.emplace_back(s,false);
        if(w==2 && mode=="lag")shapes.emplace_back(s,true);
      }
    }
    vector<Census> stats(shapes.size());
    #pragma omp parallel for schedule(dynamic,1)
    for(U j=0;j<shapes.size();++j) {
      auto [s,d]=shapes[j];
      vector<W> tags;
      if(d){
        DomainTags labels(seed,s);
        tags.resize(v.size());
        transform(v.begin(),v.end(),tags.begin(),labels);
      }
      stats[j]=census(p,s,tags);
    }
    for(U i=0;i<stats.size();++i)
      stats[i].emit(out,mode,shapes[i].first,shapes[i].second?"domain":"none");
    out.flush();cerr<<root<<" "<<mode<<" seams\n";
  }
}
