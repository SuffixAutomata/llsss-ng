#include "diagram.hpp"
using namespace fragments;
namespace {
bool acyclic(U cut){
  U left=((1u<<19)-1)^cut;
  while(left){
    U blocked=(left<<11)|(left<<3)|(left>>5);
    U prev=left;left&=blocked;
    if(prev==left)return false;
  }
  return true;
}
void verify_positions(){
  U count=0;
  for(U i=0;i<19;++i)for(U j=i+1;j<19;++j){
    bool ok=acyclic((1u<<i)|(1u<<j));
    require(ok==(i>=3 && i<=7 && j==i+8),"unexpected two-row cut");
    count+=ok;
  }
  require(count==5,"wrong number of feedback frames");
}

// Independent decoding check using the literal rule. Every supplied
// seven-row key is taken from an archived path. No new key is tried.
void check(span<const Trial> v,const even20::Record& seed,U phase){
  auto g=even_geo();
  W failures=0;
  #pragma omp parallel for schedule(static) reduction(+:failures)
  for(U i=0;i<v.size();++i){
    const auto& x=v[i].path;
    array<R,40> data{};
    copy(seed.path.begin(),seed.path.end(),data.begin());
    R* y=data.data()+16;
    for(U j=19;j<24;++j)y[j]=x[j];
    y[phase]=x[phase];y[phase+8]=x[phase+8];
    for(int s=1;s<8;++s)for(int j=(phase+3*s)%8;j<19;j+=8){
      for(int col=0;col<10;++col){
        auto center=g.bit(y[j-3],col);
        auto n=g.three(y[j-11],col)+g.three(y[j-3],col)+g.three(y[j+5],col)-center;
        y[j]|=g.value(center,n)<<col;
      }
    }
    failures+=!equal(x.begin(),x.end(),y);
  }
  require(failures==0,"feedback frame reconstruction mismatch");
}

template<class F>
void report(ostream& out,const vector<Trial>& a,string name,string type,int r,U width,F at) {
  Diagram diagram(width,a.size());
  for(U j=0;j<width;++j)diagram.column(j,[&](U i)->U{return at(a[i].path,j);});
  diagram.finish(out,name,type,r);
  cerr<<name<<' '<<type<<' '<<r<<'\n';
}
} // namespace

int main(int argc,char** argv) {
  require(argc==4,"usage: frame scratch_dir output_dir root");
  verify_positions();
  string root=argv[3];
  ofstream out(string(argv[2])+"/"+root+".diagrams.csv");
  csv(out,"sample","coordinate","phase","size","orders","first","worst","nodes","edges","order");
  auto seed=trialseed(root);
  for(string mode:{"kept","all","lag"}){
    auto a=observed(root,mode);
    report(out,a,mode,"words",-1,5,[](auto& x,U j){
      U t=src[j];return x[t]|(U(x[t+8])<<10)|(U(x[t+16])<<20);
    });
    // This last-5 plus 2 *bits* encoding is only injective in hindsight.
    // It does not come with a circuit for reconstructing the interior.
    report(out,a,mode,"sample_only",-1,5,[&](auto& x,U j){
      U hint=root=="A"?((x[12]&1)|((x[9]&1)<<1)):(((x[17]>>3)&1)|(((x[5]>>4)&1)<<1));
      return U(x[19+j])|(j==0?hint<<10:0);
    });
    for(U r=3;r<=7;++r){
      check(a,seed,r);
      report(out,a,mode,"folded",r,5,[=](auto& x,U j){
        U t=src[j];return U(x[16+t])|(t==r?(U(x[t])<<10)|(U(x[t+8])<<20):0);
      });
      auto row=[=](U j){return j<2?r+8*j:17+j;};
      report(out,a,mode,"pairs",r,5,[&](auto& x,U j){
        U u=0;for(U k=0;k<7;++k)u|=U((x[row(k)]>>(2*j))&3)<<(2*k);
        return u;
      });
      report(out,a,mode,"rows",r,7,[&](auto& x,U j){return x[row(j)];});
    }
  }
}
