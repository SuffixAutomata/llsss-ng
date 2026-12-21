#include "adapt.hpp"
using namespace fragments;

struct Groups: Archive {
  vector<vector<U>> owner;
  Groups(span<const Trial> a,U maxdepth){
    owner.resize(maxdepth+1);
    for(U d=0;d<=maxdepth;++d){
      levels.push_back(nodes.size());
      auto& id=owner[d];id.resize(a.size());
      for(auto [l,r]:families(a,24-d)){
        fill(id.begin()+l,id.begin()+r,nodes.size());
        nodes.push_back({l,r,d?owner[d-1][l]:0,d});
      }
    }
    levels.push_back(nodes.size());
    cerr<<a.size()<<" inputs, "<<nodes.size()<<" prefixes through "<<maxdepth<<'\n';
  }
};

// Dense stamp spaces avoid allocating a table per child or seam value.
struct Seen {
  vector<U> mark,alive;
  explicit Seen(U n):mark(n),alive(n){}
  U touch(U k,U tag,bool ok){
    U different=mark[k]!=tag;mark[k]=tag;
    if(ok)alive[k]=tag;
    return different;
  }
};
void measure(const Groups& g,const Seam& s,span<const Trial> a,span<const Patch> p,
             const even20::Record& seed,vector<Price>& q,bool costs) {
  U n=a.size();
  q.resize(g.nodes.size());
  for(U i=0;i<q.size();++i){
    U m=g.nodes[i].count();
    q[i]={m,2*m,m,m,0,0};
  }
  vector<U> L(n),R(n),S(n);
  auto project=[&](vector<U>& v,Patch m,auto tag){
    Index x(p,m);for(U i=0;i<n;++i)v[i]=x.lookup(i,tag);
  };
  auto zero=[](U){return W(0);};
  project(L,s.left,zero);project(R,s.right,zero);
  DomainTags dt(seed,s);
  project(S,s.common,[&](U i){return dt(a[i]);});
  // Bucket by seam, preserving chronological order within each bucket.
  vector<U> offset(n+1),order(n);
  for(auto i:S)++offset[i+1];
  partial_sum(offset.begin(),offset.end(),offset.begin());
  for(U i=n;i-->0;)order[--offset[S[i]+1]]=i;
  Seen left(n),right(n);
  U stamp=0;
  for(U k=0;k<n;++k){
    U l=offset[k+1],r=k+1<n?offset[k+2]:n;
    if(l+1>=r)continue;
    for(U h=0;h<=g.height();++h){
      auto& owner=g.owner[h];
      bool any=false;
      for(U i=l;i<r;){
        U node=owner[order[i]],m=i+1;
        while(m<r && owner[order[m]]==node)++m;
        if(i+1==m){i=m;continue;}
        any=true;
        ++stamp;
        U u=0,v=0,good=0;
        for(U j=i;j<m;++j){
          U t=order[j];
          u+=left.touch(L[t],stamp,a[t].alive);
          v+=right.touch(R[t],stamp,a[t].alive);
          good+=a[t].alive;
        }
        U count=m-i;
        auto& score=q[node];
        require(W(u)*v>=count,"duplicate edges");
        score.pairs+=W(u)*v-count;
        score.arms-=2*count-u-v;
        score.common-=count-1;
        score.label-=count-min(u,v);
        if(costs && good && good<count){
          for(U j=i;j<m;++j){
            U t=order[j];
            if(!a[t].alive && left.alive[L[t]]==stamp && right.alive[R[t]]==stamp){
              ++score.false_paths;score.false_work+=a[t].probe;
            }
          }
        }
        i=m;
      }
      if(!any)break;
    }
  }
  // Fixing an additional row can only remove crossed combinations.
  W prev=W(-1),prev_work=W(-1);
  for(U d=0;d<=g.height();++d){
    W sum=0,work=0;
    for(U i=g.levels[d];i<g.levels[d+1];++i){
      require(q[i].label>=q[i].common && q[i].arms<=2*g.nodes[i].count(),"bad counts");
      sum+=q[i].pairs;work+=q[i].false_work;
    }
    require(sum<=prev && work<=prev_work,"nonmonotone conditional join");
    prev=sum;prev_work=work;
  }
}

int main(int argc,char** argv){
  require(argc==4,"usage: switch scratch_dir output_dir root");
  string root=argv[3];
  auto seed=trialseed(root);
  auto tests=alternatives();
  ofstream out(string(argv[2])+"/"+root+".policy_inputs.csv");
  csv(out,"population","shape","members","pairs","arms","common","label","false_paths","false_work");
  for(string name:{"lag","all","kept"}){
    auto a=observed(root,name);
    if(name=="lag")sort(a.begin(),a.end(),[](auto& x,auto& y){return x.path<y.path;});
    Groups g(a,16);
    auto p=patches(a);
    g.prices.resize(tests.size());
    for(U j=0;j<tests.size();j+=12){
      #pragma omp parallel for schedule(dynamic,1)
      for(U i=j;i<min<U>(tests.size(),j+12);++i)
        measure(g,tests[i],a,p,seed,g.prices[i],name=="all");
      cerr<<root<<" "<<name<<" "<<min<U>(tests.size(),j+12)<<'\n';
    }
    for(U i=0;i<tests.size();++i){
      const auto& q=g.prices[i][0];
      csv(out,name,tests[i].shape,a.size(),q.pairs,q.arms,q.common,q.label,q.false_paths,q.false_work);
    }
    out.flush();
    g.write(string(argv[1])+"/"+root+"."+name+".cost");
  }
}
