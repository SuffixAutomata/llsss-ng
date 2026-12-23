#include "sample.hpp"
using namespace contact;
namespace {
struct Count{
  Word n=0,failed=0,full=0,sum=0,visits=0,checks=0,choices=0,saved=0;
  void add(auto& g,bool ok,const Trial* t,const Row* target=nullptr){
    ++n;
    visits+=g.visits;checks+=g.checks;
    if(t)choices+=t->probe;
    if(!ok){
      require(t && (!t->alive || t->capped),"eliminated a witness");
      ++failed;saved+=t->probe;
    }else{
      U bits=g.unknown(target);
      full+=bits==0;sum+=bits;
    }
  }
  void print(std::string family,U horizon,U pins,double t){
    std::cout<<family<<','<<horizon<<','<<pins<<','<<n<<','<<failed<<','<<full<<','<<sum
             <<','<<visits<<','<<checks<<','<<choices<<','<<saved<<','<<t<<'\n'<<std::flush;
  }
};
void reference(const Kernel& k,const Record& s,std::string family,const std::vector<Trial>& a){
  auto lists=as_lists(s.domain);
  Grid<24> g;
  for(U j=0;j<=16;++j){
    Count c;
    auto started=Clock::now();
    for(U i=0;i<2048;++i){
      auto& t=a[(Word(2*i)+1)*a.size()/4096];
      g.init(s.path.data(),t.path.data(),j);
      c.add(g,g.close(k,lists),nullptr,t.path.data());
    }
    c.print(family,24,j,elapsed(started));
  }
}
template<U h> void open(const Kernel& k,std::string family,const std::vector<Case>& v){
  Grid<h> g;
  Count c;
  auto started=Clock::now();
  for(auto& x:v){
    g.init(x.past());
    c.add(g,g.close(k,as_lists(x.domains)),x.trace);
  }
  c.print(family,h,0,elapsed(started));
}
}
int main(int argc,char** argv){
  require(argc==3,"measure A|B samples");
  std::string family=argv[1];
  U n=std::stoul(argv[2]);
  Kernel k;
  auto s=seed(family);
  auto a=trials(family);
  std::cout<<"family,horizon,pins,records,failed,determined,unknown,visits,checks,choices,failed_choices,seconds\n";
  reference(k,s,family,a);
  Preparation p(s);
  auto v=sample(p,a,n);
  open<16>(k,family,v);open<24>(k,family,v);open<40>(k,family,v);
}
