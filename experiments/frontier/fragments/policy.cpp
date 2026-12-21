#include "adapt.hpp"
using namespace fragments;

namespace {
constexpr U scale=16;
struct Eval {
  W value=0,moved=0;
  Eval& operator+=(const Eval& b){value+=b.value;moved+=b.moved;return *this;}
  auto operator<=>(const Eval&)const=default;
};
static W unit(Price p,string_view metric){
  if(metric=="pairs")return p.pairs;
  if(metric=="arms")return p.arms;
  if(metric=="label")return p.label;
  require(metric=="false_work","bad objective");return p.false_work;
}
struct Layer {
  U lo,hi,num=0;
  vector<U> group,parent,count;
  vector<W> value;
  vector<uint8_t> choice,take;
};

// Replace constraints that several vertices must agree by a single
// decision vertex whose local score is the sum over that group. This
// works for layers, for siblings, and for individually free branches.
struct Model {
  const Archive& data;
  vector<U> options;
  vector<Layer> layer;
  U step,K;
  string metric,coord;
  Model(const Archive& a,const vector<U>& shape,U stride,string objective,string mode)
    :data(a),options(shape),step(stride),K(shape.size()),metric(objective),coord(mode) {
    for(U d=0;d<=data.height();d+=step){
      auto& l=layer.emplace_back();
      l.lo=data.start(d);l.hi=data.start(d+1);
      Layer* prev=d?&layer[layer.size()-2]:nullptr;
      l.group.resize(l.hi-l.lo);
      l.num=(!d||coord=="level"||coord=="fixed")?1:coord=="siblings"?prev->hi-prev->lo:l.hi-l.lo;
      l.parent.resize(l.num);l.count.resize(l.num);
      l.value.resize(W(l.num)*K);
      l.choice.resize(W(l.num)*K);l.take.resize(l.num);
      for(U i=l.lo;i<l.hi;++i){
        U u=i;
        if(prev)for(U j=0;j<step;++j)u=data.nodes[u].parent;
        U group=l.num==1?0:coord=="siblings"?u-prev->lo:i-l.lo;
        l.group[i-l.lo]=group;
        U parent=d?prev->group[u-prev->lo]:0;
        require(group<l.num && (l.count[group]==0 || l.parent[group]==parent),
                "invalid grouped parent");
        l.parent[group]=parent;
        l.count[group]+=a.nodes[i].count();
      }
      for(U j=0;j<K;++j){
        auto& p=data.prices[shape[j]];
        for(U i=l.lo;i<l.hi;++i)
          l.value[W(l.group[i-l.lo])*K+j]+=unit(p[i],objective)*scale;
      }
    }
  }
  // child subtree cost G(c,s) includes its local price at s.
  // Pass to parent at r the smaller of G(c,r) and
  // min_s G(c,s) + fee * members(c). Break ties by fewer moves.
  Eval solve(U fee) {
    vector<Eval> val,par;
    Eval optimum;
    for(U h=layer.size();h-->0;){
      auto& l=layer[h];
      if(h)par.assign(layer[h-1].num*K,{});
      val.resize(l.num*K);
      for(U x=0;x<l.num;++x){
        auto* a=val.data()+x*K;
        for(U j=0;j<K;++j)a[j].value+=l.value[x*K+j];
        U best=min_element(a,a+K)-a;
        if(!h){l.take[0]=best;optimum=a[best];break;}
        auto* b=par.data()+l.parent[x]*K;
        auto alt=a[best];
        alt.value+=W(fee)*l.count[x];alt.moved+=l.count[x];
        for(U j=0;j<K;++j){
          bool change=alt<a[j] && coord!="fixed";
          b[j]+=change?alt:a[j];
          l.choice[x*K+j]=change?best:j;
        }
      }
      val.swap(par);
    }
    for(U h=1;h<layer.size();++h) {
      auto& l=layer[h];
      for(U x=0;x<l.num;++x)
        l.take[x]=l.choice[x*K+layer[h-1].take[l.parent[x]]];
    }
    return optimum;
  }
  struct Stat {
    W raw=0,moved=0,edges=0,branched=0,split=0,partial=0,partial_members=0,
      pairs=0,arms=0,labels=0,errors=0,work=0;
    Stat& operator+=(const Stat& s){
      raw+=s.raw;moved+=s.moved;edges+=s.edges;branched+=s.branched;split+=s.split;
      partial+=s.partial;partial_members+=s.partial_members;
      pairs+=s.pairs;arms+=s.arms;labels+=s.labels;errors+=s.errors;work+=s.work;
      return *this;
    }
  };
  Stat stats(U h)const{
    Stat v;
    const auto& l=layer[h];
    U last=UINT32_MAX,state=0;bool mixed=false,some=false,fixed=false;
    for(U i=l.lo;i<l.hi;++i){
      U s=options[l.take[l.group[i-l.lo]]];
      auto q=data.prices[s][i];
      v.raw+=unit(q,metric);v.pairs+=q.pairs;v.arms+=q.arms;v.labels+=q.label;
      v.errors+=q.false_paths;v.work+=q.false_work;
      if(!h)continue;
      auto& prev=layer[h-1];
      U u=i;
      for(U j=0;j<step;++j)u=data.nodes[u].parent;
      U z=options[prev.take[prev.group[u-prev.lo]]];
      if(u!=last){last=u;state=s;mixed=some=fixed=false;}
      else {
        if(!some)++v.branched;
        some=true;
        if(s!=state && !mixed){++v.split;mixed=true;}
      }
      if(s!=z){v.moved+=data.nodes[i].count();++v.edges;}
      else fixed=true;
      U next=i+1;
      if(next<l.hi)for(U j=0;j<step;++j)next=data.nodes[next].parent;
      if(next!=u && mixed && fixed){++v.partial;v.partial_members+=data.nodes[u].count();}
    }
    return v;
  }
  void report(ostream& total,ostream& depths,const vector<Seam>& tests,string cohort,string shapes,U fee){
    Eval opt=solve(fee);
    Stat sum;
    string root=tests[options[layer[0].take[0]]].shape;
    auto emit=[&](ostream& out,int depth,const Stat& a){
      csv(out,cohort,metric,shapes,step,coord,double(fee)/scale,root,data.total(),layer.size(),depth,
          a.raw,a.moved,a.raw*scale+a.moved*fee,a.edges,a.branched,a.split,a.partial,a.partial_members,
          a.pairs,a.arms,a.labels,a.errors,a.work);
    };
    for(U h=0;h<layer.size();++h) {
      auto a=stats(h);
      sum+=a;
      if((fee==0 || fee==scale) && (shapes=="balanced" || shapes=="near") && step==1)
        emit(depths,h*step,a);
    }
    require(opt.value==sum.raw*scale+sum.moved*fee && sum.moved==opt.moved,"policy replay mismatch");
    require(coord=="free" || sum.split==0,"inconsistent sibling moves");
    emit(total,-1,sum);
  }
};
}
int main(int argc,char** argv) {
  require(argc==4,"usage: policy scratch_dir output_dir root");
  string root=argv[3],base=string(argv[2])+"/"+root;
  ofstream totals(base+".policy.csv"),depths(base+".policy_depth.csv");
  for(auto out:{&totals,&depths})csv(*out,"population","metric","set","stride","sync","fee",
      "root","paths","levels","depth","raw","moved_paths","charged_x16","moves","parents",
      "mixed","partial","partial_paths","pairs","arms","labels","false_paths","false_work");
  const auto tests=alternatives();
  vector<U> near{0,141,142},straight{0,141,142,143,144,145,146},balanced(141);
  iota(balanced.begin(),balanced.end(),0);
  for(string source:{"lag","all","kept"}){
    Archive data;data.read(string(argv[1])+"/"+root+"."+source+".cost");
    for(string metric:{"pairs","arms","label","false_work"}){
      if(metric=="false_work" && source!="all")continue;
      if(metric=="label" && source!="lag")continue;
      for(U stride:{1,4,8})for(string shapes:{"near","straight","balanced"}){
        if(stride!=1 && (shapes=="straight" || metric=="label"))continue;
        auto& opt=shapes=="near"?near:shapes=="straight"?straight:balanced;
        for(string mode:{"fixed","level","siblings","free"}){
          Model model(data,opt,stride,metric,mode);
          for(U fee:{0,1,4,16,64,256}){
            if(fee && mode=="fixed")break;
            if(fee!=0 && fee!=16 && (stride!=1 || shapes=="straight"))continue;
            model.report(totals,depths,tests,source,shapes,fee);
          }
        }
      }
      cerr<<root<<' '<<source<<' '<<metric<<'\n';
      totals.flush();depths.flush();
    }
  }
}
