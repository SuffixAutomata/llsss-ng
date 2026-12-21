#include "clauses.hpp"
#include "effect.hpp"
#include "descendants.hpp"
using namespace fragments;
namespace {
constexpr U S=88;
using Ident=array<uint8_t,S>;
using Mask=array<W,S>;

struct Features {
  // 0 = mask of first-period sums, 1 = second-period known count,
  // 2 = both, 3 = literal bits in A and B, no lateral or target bits.
  static Ident code(const Trial& t,U kind,const Tables& table){
    struct {R a[16];W site[8];} v;
    copy_n(t.path.data()+8,16,v.a);table.compute(v);
    Ident id{};
    for(U j=0;j<8;++j)for(U x=0;x<=10;++x){
      U value=(v.site[j]>>(6*x))&63;
      if(kind==3)value=((v.a[j]>>x)&1)+2*((v.a[j+8]>>x)&1);
      else if(x<10){
        if(kind==0)value&=15;
        if(kind==1)value>>=4;
      }else{
        if(kind==0)value&=1;
        if(kind==1)value>>=1;
      }
      id[j*11+x]=value;
    }
    return id;
  }
};
struct Relation {
  array<array<U,64>,S> label{};
  array<U,S> size{};
  vector<Mask> context; // all projections on pairs
  array<array<W,S>,S> offset{};
  vector<W> triple;
  U kind;
  const Tables& table;

  Relation(span<const Trial> pos,U kind,const Tables& tab,bool third):kind(kind),table(tab) {
    vector<Ident> data;
    data.reserve(pos.size());
    context.resize(S*64);
    for(auto& t:pos){
      auto z=Features::code(t,kind,tab);
      for(U i=0;i<S;++i){
        U& id=label[i][z[i]];
        if(!id)id=++size[i];
        z[i]=id-1;
      }
      data.push_back(z);
    }
    // Each worker owns a full set of (i, j, *) tables for a fixed i.
    // Materialize bit vectors in small tiles even for millions of rows.
    W n=0;
    for(U i=0;i<S;++i)for(U j=i+1;j<S-1;++j){
      offset[i][j]=n;
      n+=W(size[i])*size[j]*(S-j-1);
    }
    if(third)triple.resize(n);
    constexpr U tile=512;
    #pragma omp parallel for schedule(dynamic,1)
    for(U i=0;i<S-1;++i){
      vector<Mask> rows(tile);
      for(U start=0;start<data.size();start+=tile){
        U len=min<U>(tile,data.size()-start);
        auto d=data.data()+start;
        for(U t=0;t<len;++t){
          auto& c=context[64*i+d[t][i]];
          for(U j=i+1;j<S;++j){
            rows[t][j]=W(1)<<d[t][j];
            c[j]|=rows[t][j];
          }
        }
        if(!third)continue;
        for(U j=i+1;j<S-1;++j){
          W* base=triple.data()+offset[i][j];
          for(U t=0;t<len;++t){
            W* z=base+(d[t][i]*size[j]+d[t][j])*(S-j-1);
            auto* y=rows[t].data()+j+1;
            #pragma omp simd
            for(U u=0;u<S-j-1;++u)z[u]|=y[u];
          }
        }
      }
    }
  }
  static bool mismatch(const W* allowed,const W* bits,U n){
    W conflict=0;
    #pragma omp simd reduction(|:conflict)
    for(U x=0;x<n;++x)conflict|=W(!(allowed[x]&bits[x]));
    return conflict;
  }
  U order(const Trial& t)const {
    auto x=Features::code(t,kind,table);
    Mask bits;
    for(U i=0;i<S;++i){
      U id=label[i][x[i]];
      if(!id)return 1;
      x[i]=id-1;bits[i]=W(1)<<x[i];
    }
    for(U i=0;i<S-1;++i)
      if(mismatch(context[64*i+x[i]].data()+i+1,bits.data()+i+1,S-1-i))return 2;
    if(!triple.empty()){
      for(U i=0;i<S-2;++i)for(U j=i+1;j<S-1;++j){
        W start=offset[i][j]+(x[i]*size[j]+x[j])*(S-j-1);
        if(mismatch(triple.data()+start,bits.data()+j+1,S-j-1))return 3;
      }
    }
    return 4;
  }
};

void classify(ostream& out,const Relation& h,string root,U positives,bool control){
  auto a=trials(root);
  vector<array<Count,5>> counts(omp_get_max_threads());
  #pragma omp parallel for schedule(dynamic,256)
  for(U i=0;i<a.size();++i){
    U k=h.order(a[i]);
    auto& c=counts[omp_get_thread_num()];
    c[0].add(a[i]);c[k].add(a[i]);
  }
  Count total,z;
  for(auto& b:counts)total.merge(b[0]);
  for(U k=1;k<=(h.triple.empty()?2u:3u);++k){
    for(auto& b:counts)z.merge(b[k]);
    if(!control)require(!z.kept,"forbidden observed positive");
    csv(out,root,positives,array{"mask","count","joint","bits"}[h.kind],k,total.n,total.work,
        total.n-total.kept,total.work-total.alive_work,total.slow,z.n,z.work,z.slow,z.kept,z.capped,
        z.alive_work);
  }
  out.flush();
}

} // namespace
int main(int argc,char** argv){
  require(argc==3 || argc==4,"usage: semantic output_dir A|B|pool|controlA|controlB|global [E20.bin]");
  auto table=make_unique<Tables>();
  string test=argv[2];
  vector<Trial> pos;
  bool global=test=="global";
  require((argc==4)==global,"global needs an archive");
  vector<string> roots=(test=="pool"||global)?vector<string>{"A","B"}:vector<string>{test.substr(test.size()-1)};
  if(global){
    Tree t(argv[3],false);
    require(t.g==even_geo(),"expected even-20");
    auto len=reach(t);
    auto first=t.level[24];
    pos.reserve(60000+count_if(len.begin()+first,len.end(),[](auto l){return l>=40;}));
    for(U i=first;i<t.edge.size();++i)if(len[i]>=40){
      Trial& v=pos.emplace_back();
      t.past(i,v.path.data()+8,16);
    }
    cerr<<"40-row witnesses "<<pos.size()<<'\n';
  }
  bool control=test.starts_with("control");
  // For a bound valid on physical 40-row continuation, use only
  // explicit witnesses from older queues, without any outcome labels.
  if(!global)for(auto& root:roots){
    auto a=trials(root);
    U count=count_if(a.begin(),a.end(),[](auto& t){return t.alive;});
    if(control){
      for(U j=a.size();j>1;--j)swap(a[j-1],a[mix(j+581)%j]);
      pos.insert(pos.end(),a.begin(),a.begin()+count);
    }else for(auto& t:a)if(t.alive)pos.push_back(t);
  }
  ofstream out(string(argv[1])+"/"+test+".semantic.csv");
  csv(out,"cohort","positives","feature","k","paths","work","rejected",
      "rejected_work","costly_work","hit","hit_work","hit_costly","hit_kept","hit_capped","hit_kept_work");
  for(U k:{2u,0u,1u,3u}){
    if(roots.size()>1 && k!=2)continue;
    Relation h(pos,k,*table,true);
    cerr<<test<<' '<<k<<" footprint "<<h.triple.size()*8<<" bytes\n";
    for(auto& s:roots)classify(out,h,s,pos.size(),control||global);
  }
}
