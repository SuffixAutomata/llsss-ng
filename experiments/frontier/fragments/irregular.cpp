#include "shapes.hpp"
using namespace fragments;

void measure(ostream& out,string group,span<const Patch> p,U d,span<const Trial> a={},
             const even20::Record* seed=nullptr) {
  auto tests=shapes(even_geo(),d);
  vector<Census> v(tests.size());
  #pragma omp parallel for schedule(dynamic,1)
  for(U i=0;i<tests.size();++i){
    vector<W> tags;
    if(seed){
      DomainTags labels(*seed,tests[i]);
      tags.resize(p.size());
      transform(a.begin(),a.end(),tags.begin(),labels);
    }
    v[i]=census(p,tests[i],tags);
  }
  for(U i=0;i<v.size();++i)v[i].emit(out,group,tests[i],seed?"domain":"none");
  out.flush();cerr<<group<<" shapes complete\n";
}

int main(int argc,char** argv){
  require(argc==4,"usage: irregular scratch_dir output_dir series");
  string series=argv[3];
  ofstream out(string(argv[2])+"/"+series+".irregular.csv");
  Census::header(out);
  if(series=="E20"){
    Tree t(string(argv[1])+"/E20.bin");
    for(U h:{266,1370,1682,1874,1898}){
      vector<Patch> p;
      for(U id:t.tip_ids(h))p.push_back(pack<Patch>(t.window(id).data(),16,10));
      sort(p.begin(),p.end());p.erase(unique(p.begin(),p.end()),p.end());
      measure(out,to_string(h),p,16);
    }
  }else{
    auto seed=trialseed(series);
    for(string mode:{"lag","kept","all"}){
      auto a=observed(series,mode);
      auto p=patches(a);
      measure(out,mode,p,24,a,mode=="lag"?&seed:nullptr);
    }
  }
}
