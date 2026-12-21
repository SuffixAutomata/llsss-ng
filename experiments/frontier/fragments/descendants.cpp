#include "descendants.hpp"
using namespace fragments;
int main(int argc,char** argv){
  require(argc==4,"usage: descendants scratch_dir output_dir series");
  string s=argv[3];
  Tree t(string(argv[1])+"/"+s+".bin",false);
  auto far=reach(t);
  ofstream out(string(argv[2])+"/"+s+".continuations.csv");
  csv(out,"h","observed","reach1","reach4","reach8","reach16","reach24","reach32","reach40","reach64");
  W n=0;
  for(U h=2*t.g.p;h<=t.height();++h){
    array<U,65> c{};
    for(U i=t.level[h];i<t.level[h+1];++i)++c[far[i]];
    for(U i=64;i>0;--i)c[i-1]+=c[i];
    if(h>=3*t.g.p)n+=c[40];
    csv(out,h,c[0],c[1],c[4],c[8],c[16],c[24],c[32],c[40],c[64]);
  }
  cerr<<s<<" with 40 recorded rows: "<<n<<'\n';
}
