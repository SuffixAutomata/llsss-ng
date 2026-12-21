#include "families.hpp"
using namespace fragments;

template<class B>
void layers(const Tree& t,ostream& out,string code,U d) {
  vector<Bins> stats(t.height()+1);
  #pragma omp parallel for schedule(dynamic,1)
  for(U h=2*t.g.p+d;h<=t.height();++h) {
    auto& bins=stats[h];
    array<R,32> path;
    vector<B> a;
    auto w=t.g.w;
    for(auto [l,r]:families(t,h,d)) {
      if(l+1==r){
        ++bins.a[0].groups;++bins.a[0].size;++bins.a[0].entries;
        continue;
      }
      a.resize(r-l);
      for(U i=l;i<r;++i){
        t.past(i,path.data(),d);
        a[i-l]=pack<B>(path.data(),d,w);
      }
      bins.update<B>(a,w);
    }
  }
  Bins total;
  for(U h=0;h<stats.size();++h){
    total.add(stats[h]);
    auto it=lower_bound(t.tips.begin(),t.tips.end(),Tip{t.level[h],0,0,0,0,{}});
    if(t.level[h+1]-t.level[h]>=10000 && it!=t.tips.end() && it->id<t.level[h+1])
      stats[h].emit(out,to_string(h),d);
  }
  total.emit(out,code,d);out.flush();
}

template<class B>
void trace(span<const Trial> a,ostream& out,string code,U d) {
  auto ranges=families(a,d);
  vector<Bins> stats(omp_get_max_threads());
  #pragma omp parallel
  {
    vector<B> x;
    #pragma omp for schedule(dynamic,64)
    for(U i=0;i<ranges.size();++i){
      auto [l,r]=ranges[i];
      x.resize(r-l);
      for(U j=l;j<r;++j)x[j-l]=pack<B>(&a[j].path[24-d],d,10);
      stats[omp_get_thread_num()].update<B>(x,10);
    }
  }
  Bins total;
  for(const auto& v:stats)total.add(v);
  total.emit(out,code,d);out.flush();
}

int main(int argc,char** argv){
  require(argc==4,"usage: families scratch_dir output_dir series");
  string s=argv[3];
  ofstream out(string(argv[2])+"/"+s+".families.csv");
  csv(out,"cohort","d","min_size","groups","members","varying","split_groups","split_members",
      "factor_values","free","primes","literals","rank","max_bits","split_cross_rows","cross_rows",
      "cross_bits");
  if(s=="A"||s=="B"){
    auto a=trials(s);vector<Trial> kept;
    for(auto& t:a)if(t.alive)kept.push_back(t);
    for(auto code:{"all","kept"}){
      const auto& v=string_view(code)=="all"?a:kept;
      for(U d:{1,2,3,4,5,6,7,8,10,12,14,16,18,20,22,24}){
        if(10*d<=64)trace<Bits<1>>(v,out,code,d);
        else trace<Bits<4>>(v,out,code,d);
      }
    }
    return 0;
  }
  Tree t(string(argv[1])+"/"+s+".bin");
  set<U> spans{1,2,4,t.g.p,2*t.g.p};
  if(t.g.w<=10)spans.insert(24);
  for(U d:spans){
    if(d*t.g.w<=64)layers<Bits<1>>(t,out,"tree",d);
    else layers<Bits<4>>(t,out,"tree",d);
    cerr<<s<<" d="<<d<<'\n';
  }
}
