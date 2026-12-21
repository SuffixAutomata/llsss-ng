// Paired read-only disclosure statistics on physical prefixes. The
// last row is the last checked equation. A free endpoint gives a
// different question from membership in the breadth-first queue.
#include "trajectory.hpp"
#include "observed.hpp"

using namespace fragments;
namespace {
struct Extent {
  W binary,required,forced,steps,failed,open,peak,high,cost,skipped;
  explicit Extent(const Record& v){
    auto& a=v.stat;
    binary=a.decisions;required=v.ones;
    forced=a.forced_live;steps=a.samples;failed=a.bad;open=a.open;
    peak=a.maxopen;high=a.maxfront;cost=v.pressure.spent;
    skipped=v.ship.pop-required;
  }
};
constexpr array methods{0u,2u,4u,5u,13u,14u,6u,15u,17u,21u};
void measure(ostream& out,string series,string selection,U population,U h,const vector<Known>& s,
             const Layout& layout,U pinned){
  require(!s.empty(),"no records selected");
  vector<vector<Extent>> stats(s.size());
  #pragma omp parallel for schedule(dynamic,4)
  for(U i=0;i<s.size();++i){
    for(U m:methods){
      Record r(s[i],layout,m,true,pinned);
      r.disclose();stats[i].emplace_back(r);
    }
  }
  for(U j=0;j<methods.size();++j){
    W cells=0,ones=0,asked=0,required=0,forced=0,steps=0,failed=0,open=0,peak=0,high=0,
      pressure=0,win=0,equal=0,skip=0,unseen=0;
    vector<int> savings;
    vector<W> peaks;
    for(U i=0;i<s.size();++i){
      auto& x=stats[i][j];
      cells+=s[i].length*s[i].g.w;ones+=s[i].pop;
      asked+=x.binary;required+=x.required;forced+=x.forced;
      steps+=x.steps;failed+=x.failed;open+=x.open;
      peak+=x.peak;high+=x.high;pressure+=x.cost;
      auto base=stats[i][0].binary;
      win+=base>x.binary;equal+=base==x.binary;
      skip+=!!x.skipped;unseen+=x.skipped;
      savings.push_back(int(base)-int(x.binary));peaks.push_back(x.peak);
    }
    sort(peaks.begin(),peaks.end());sort(savings.begin(),savings.end());
    U m=peaks.size();
    csv(out,series,selection,population,h,s[0].length,pinned,policy[methods[j]],m,cells,ones,asked,
        required,forced,steps,failed,open,peak,high,pressure,win,equal,skip,unseen,
        savings[m/20],savings[m/2],savings[19*m/20],peaks[m/2],peaks[19*m/20],peaks.back());
  }
  out.flush();
  cerr<<series<<' '<<selection<<' '<<h<<" measured "<<s.size()<<" prefixes at "<<pinned<<'\n';
}
void report(ostream& out,string series,string selection,U population,U h,const vector<Known>& s){
  Layout layout(s.at(0).g,s[0].y.size());
  for(U pinned:{0u,layout.geo.slots(),2*layout.geo.p})
    measure(out,series,selection,population,h,s,layout,pinned);
}

// Deterministic midpoints of equal-size ranges, ordered by path.
vector<U> sample(U n,U limit=512){
  vector<U> v;
  U k=min(n,limit);
  for(U j=0;j<k;++j)v.push_back((2*W(j)+1)*n/(2*k));
  return v;
}
void tree(ostream& out,string series,string file){
  Tree t(file,false);U p=t.g.p;
  vector<U> heights{t.height()};
  if(series=="E20")heights={266,826,1370,1898};
  for(U h:heights){
    U len=min(h-2*p,24*p);
    U start=t.level[h],stop=t.level[h+1];
    vector<pair<U,U>> groups;
    for(U i=start;i<stop;){
      U j=i+1,ancestor=t.up(i,len/2);
      while(j<stop && t.up(j,len/2)==ancestor)++j;
      groups.emplace_back(i,j);i=j;
    }
    for(bool ancestors:{false,true}){
      U n=ancestors?groups.size():stop-start;
      vector<Known> examples;
      for(U index:sample(n)){
        U id=start+index;
        if(ancestors)id=(groups[index].first+groups[index].second)/2;
        Rows y(2*p+len);t.past(id,y.data(),y.size());
        examples.emplace_back(to_string(id),t.g,Slice(y).first(2*p),Slice(y).last(len));
      }
      report(out,series,ancestors?"families":"prefixes",n,h,examples);
    }
  }
}

void local(ostream& out,string root){
  auto a=trials(root);auto s=trialseed(root);
  vector<Key> lag=recorded_keys(root);
  array<vector<U>,5> members;
  for(U i=0;i<a.size();++i){
    auto& x=a[i];
    U cohort=x.capped?4:x.alive?3:x.probe>=1024?2:binary_search(lag.begin(),lag.end(),key(x))?1:0;
    members[cohort].push_back(i);
  }
  for(U j=0;j<members.size();++j){
    vector<Known> examples;auto& ids=members[j];
    for(U i:sample(ids.size(),2048)){
      U id=ids[i];
      examples.emplace_back(to_string(id),even_geo(),s.path,a[id].path);
    }
    report(out,root,array{"no16","short","costly","confirmed","capped"}[j],ids.size(),1922,examples);
  }
}
} // namespace
int main(int argc,char** argv){
  require(argc==3,"usage: prefixes scratch_dir output.csv");
  ofstream out(argv[2]);
  csv(out,"series","sample","population","depth","length","pinned","policy","records","bits","live","binary",
      "revealed_live","implied_live","steps","failed","open","sum_peak","sum_boundary","pressure",
      "fewer","tied","incomplete","skipped_live","saved_p05","saved_p50","saved_p95","peak_p50",
      "peak_p95","peak_max");
  for(string s:{"E20","O25","O21","A12","L27"})tree(out,s,string(argv[1])+"/"+s+".bin");
  for(string s:{"A","B"})local(out,s);
  require(bool(out),"output failed");
}
