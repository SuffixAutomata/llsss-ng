// Price a pure rejection filter, with a selector that knows in advance
// both which horizons will fail and each input's observed costs.
#include "replay.hpp"
using namespace contact;
namespace {
constexpr U rounds=3;
struct Timing {
  std::array<double,rounds> values;
  double median()const{
    auto ordered=values;
    std::sort(ordered.begin(),ordered.end());
    return ordered[rounds/2];
  }
};
struct Entry {
  Timing probe,grid[3];
  bool failed[3]{};
};

template<U h> void propagate(const Kernel& k,const std::vector<Case>& v,
                              std::vector<Entry>& data,U j,U pass){
  Grid<h> g;
  for(U i=0;i<v.size();++i){
    const auto& x=v[i];
    auto& d=data[i];
    auto start=Clock::now();
    g.init(x.past());
    bool ok=g.close(k,as_lists(x.domains));
    d.grid[j].values[pass]=elapsed(start);
    require(ok || !x.trace->alive || x.trace->capped,"lost a witness");
    require(!pass || d.failed[j]==!ok,"inconsistent propagation");
    d.failed[j]=!ok;
  }
}

void report(const std::string& family,const std::vector<Entry>& data){
  std::cout<<"family,horizon,divide_cost_by,records,probe_s,failed,failed_probe_s,"
             "grid_s,selected,selected_probe_s,selected_grid_s,saving_s\n";
  for(U factor:{1,4,16})for(U mode=0;mode<4;++mode){
    U selected=0,failed=0;
    double probes=0,skip=0,all=0,before=0,after=0;
    for(auto& d:data){
      double t=d.probe.median(),cost=t;
      bool reject=false;
      probes+=t;
      for(U i=0;i<3;++i)if(i==mode || mode==3){
        double price=d.grid[i].median()/factor;
        all+=price;
        if(d.failed[i]){
          reject=true;
          cost=std::min(cost,price);
        }
      }
      if(reject){++failed;skip+=t;}
      if(cost<t){++selected;before+=t;after+=cost;}
    }
    std::cout<<family<<','<<std::array{"16","24","40","best"}[mode]<<','<<factor<<','
             <<data.size()<<','<<probes<<','<<failed<<','<<skip<<','<<all<<','
             <<selected<<','<<before<<','<<after<<','<<before-after<<'\n';
  }
}
}
int main(int argc,char** argv){
  require(argc==3,"prices A|B samples");
  std::string family=argv[1];
  auto s=seed(family);
  auto a=trials(family);
  Preparation p(s);
  auto v=sample(p,a,std::stoul(argv[2]));
  std::vector<Entry> d(v.size());
  Kernel k;
  Replay<Nested<rows::Projection<16>>> r(s);
  for(U j=0;j<rounds;++j){
    for(U i=0;i<v.size();++i){
      const Trial& t=*v[i].trace;
      for(U b=0;b<24;++b)
        require(r.cycle.extend(r.root+b,b%8,SIZE_MAX,r.stack[b],r.stack[b+1],t.path[b]),"input mismatch");
      auto start=Clock::now();
      r.probe(t);
      d[i].probe.values[j]=elapsed(start);
    }
    propagate<16>(k,v,d,0,j);
    propagate<24>(k,v,d,1,j);
    propagate<40>(k,v,d,2,j);
  }
  report(family,d);
}
