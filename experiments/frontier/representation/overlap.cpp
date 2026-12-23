// Keep the exact feasible assignments on the six shared bits of T,N,U.
// Enumerate the given Q and Y lists only, carrying their common indices.
#include "questions.hpp"
namespace {
using namespace repr;
// Reverse the order of the two 3-bit columns at the interface.
Word reverse(Word x) {
  for(auto [k,m]:{std::pair<U,Word>{7,0x00aa00aa00aa00aaULL},
                  {14,0x0000cccc0000ccccULL},{28,0x00000000f0f0f0f0ULL}}) {
    auto t=(x^(x>>k))&m;
    x^=t^(t<<k);
  }
  return x;
}
Pair sides(const Strip& dp,const Letters& v) {
  Pair p{dp.begin(0),1};
  for(U j=0;j<5;++j) p.left=dp.step(p.left,v[j],j);
  // Both columns beyond the strip are zero. Processing the halo
  // first leaves the outermost unknown column variable.
  for(int j=10;j>=5;--j) p.right=dp.step(p.right,v[j],0);
  p.right=reverse(p.right);
  return p;
}
}
int main(int argc,char** argv) {
  require(argc==2,"overlap A|B");
  std::string f=argv[1];
  auto trials=contact::subset(f,128,11,1024);
  contact::Replay<Recorder> replay(contact::seed(f));
  replay.run(trials);
  const Strip strip;
  const auto& t=replay.cycle.table;
  Word n=0;
  std::vector<Question> q(t.calls.size());
  for(U i=0;i<t.calls.size();++i) {
    auto& v=t.calls[i];
    q[i]={U(n),v.n*v.m,0};
    n+=v.n*v.m;
    require(n<none,"too many pairs");
  }
  std::vector<Pair> pairs(n);
  #pragma omp parallel for schedule(dynamic,256)
  for(U i=0;i<t.calls.size();++i) {
    auto& v=t.calls[i];
    U j=q[i].offset;
    Rows bs(t.values.data()+v.start,v.n);
    Rows ys(bs.data()+v.n,v.m);
    for(auto y:ys) for(auto b:bs) {
      auto word=strip.word(v.a,b,v.c,v.d,v.e,v.f,y);
      auto p=sides(strip,word);
      require(bool(p.left&p.right)==(strip.first(word,0)>10),"side mismatch");
      pairs[j++]=p;
      q[i].witnesses|=p.left&p.right;
    }
    require(bool(q[i].witnesses)==v.answer,"recorded answer changed");
  }
  save(scratch(f)+".questions",q);
  save(scratch(f)+".pairs",pairs);
  std::cerr<<f<<" sides "<<n<<" questions "<<q.size()<<'\n';
}
