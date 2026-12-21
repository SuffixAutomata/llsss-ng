#include "flips.hpp"
using namespace fragments;
namespace {
constexpr U maxdeg=16;
struct Stat {
  W sets=0,valid=0,pairs=0,retained=0,complete=0,holes=0,rescued=0,
    blocked=0,disconnected=0,all_but_one=0;
  // Prefer wide examples of a high-order obstruction. Deterministic
  // tie break on the index of its (recorded) opposite corner.
  W example=0;
  U radius=0,id=UINT32_MAX;
  void add(const Stat& b){
    sets+=b.sets;valid+=b.valid;pairs+=b.pairs;retained+=b.retained;complete+=b.complete;
    holes+=b.holes;rescued+=b.rescued;blocked+=b.blocked;disconnected+=b.disconnected;
    all_but_one+=b.all_but_one;
    if(b.radius>radius || (b.radius==radius && b.id<id)){
      radius=b.radius;example=b.example;id=b.id;
    }
  }
  void emit(ostream& out,string mode,U apart,U k)const{
    if(sets)csv(out,mode,apart,k,sets,valid,pairs,retained,complete,holes,rescued,blocked,disconnected,
                all_but_one);
  }
};
struct Corner {
  W toggles;
  bool disjoint,present,cube,pairs,reachable;
};
struct FaceTotals {
  Stat a[2][maxdeg+1];
  W dist[10][5][2]{};
  W records=0,with_hole[17]{},extra[17]{};
  void add(const FaceTotals& b){
    for(U i=0;i<2;++i)for(U j=0;j<=maxdeg;++j)a[i][j].add(b.a[i][j]);
    for(U x=0;x<10;++x)for(U t=0;t<5;++t)for(U k=0;k<2;++k)dist[x][t][k]+=b.dist[x][t][k];
    records+=b.records;
    for(U i=0;i<=16;++i){with_hole[i]+=b.with_hole[i];extra[i]+=b.extra[i];}
  }
};

void inspect(U i,const Ports& g,W mask,FaceTotals& total,vector<Corner>& face,const array<W,bits>& remote){
  U ids[maxdeg],d=0;
  while(mask){
    require(d<maxdeg,"larger than recorded maximum degree");
    ids[d++]=countr_zero(mask);mask&=mask-1;
  }
  ++total.records;
  if(d<2)return;
  face.resize(1u<<d);
  face[0]={0,true,true,true,true,true};
  U max_hole=0,max_rescue=0;
  const W tail=g.p[g.owner[i]].v;
  for(U f=1;f<face.size();++f) {
    U k=popcount(f),b=ids[countr_zero(f)],rest=f&(f-1);
    auto& c=face[f];auto& prev=face[rest];
    c.toggles=prev.toggles|(W(1)<<b);
    c.disjoint=prev.disjoint && !(prev.toggles&~remote[b]);
    if(k==1){
      c.present=c.pairs=c.cube=c.reachable=true;
      continue;
    }
    // A lookup in the finite set. Never materialize or solve a missing path.
    c.present=g.literal(i,g.key[g.slot(tail^c.toggles)])!=empty_id;
    bool proper=true,pairs=true,reachable=false;
    U missing=0;
    for(U x=f;x;x&=x-1){
      const auto& sub=face[f^(x&-x)];
      proper&=sub.cube;pairs&=sub.pairs;reachable|=sub.reachable;
      missing+=!sub.present;
    }
    c.cube=proper && c.present;
    c.pairs=pairs && (k!=2 || c.present);
    c.reachable=c.present && reachable;
    if(k==2){
      U j=ids[countr_zero(rest)];
      ++total.dist[abs(int(j%10)-int(b%10))][j/10-b/10][c.present];
    }
    if(c.disjoint){
      if(proper && !c.present)max_hole=max(max_hole,k);
      if(!c.pairs && c.present)max_rescue=max(max_rescue,k);
    }
    for(U ax=0;ax<=U(c.disjoint);++ax){
      auto& q=total.a[ax][k];
      ++q.sets;q.valid+=c.present;q.pairs+=c.pairs;
      q.retained+=c.pairs && c.present;q.complete+=c.cube;
      q.rescued+=!c.pairs && c.present;
      q.blocked+=c.pairs && !c.present;
      q.disconnected+=c.present && !c.reachable;
      q.all_but_one+=c.present && missing==1;
      if(proper && !c.present){
        ++q.holes;
        U xlo=10,xhi=0,tlo=5,thi=0;
        for(W z=c.toggles;z;z&=z-1){
          U m=countr_zero(z);
          xlo=min(xlo,m%10);xhi=max(xhi,m%10);tlo=min(tlo,m/10);thi=max(thi,m/10);
        }
        U score=5*(xhi-xlo)+thi-tlo;
        if(score>q.radius || (score==q.radius && i<q.id)){
          q.radius=score;q.example=c.toggles;q.id=i;
        }
      }
    }
  }
  ++total.with_hole[max_hole];++total.extra[max_rescue];
}

void examples(ostream& f,const Ports& g,const FaceTotals& t,string mode){
  for(U k=2;k<=maxdeg;++k){
    auto& q=t.a[1][k];
    if(!q.holes)continue;
    vector<U> bit;
    for(W z=q.example;z;z&=z-1)bit.push_back(countr_zero(z));
    ostringstream pos,corners,rows;
    for(auto x:bit)pos<<19+x/10<<'.'<<x%10<<' ';
    auto p=g.p[g.owner[q.id]].v;
    for(auto row:g.a[q.id].path)rows<<row<<' ';
    for(U mask=0;mask<(1u<<k);++mask){
      W m=0;for(U j=0;j<k;++j)if(mask>>j&1)m|=W(1)<<bit[j];
      U found=g.literal(q.id,g.key[g.slot(p^m)]);
      require((found==empty_id)==(mask+1==(1u<<k)),"bad minimal obstruction");
      if(found!=empty_id)corners<<found<<' ';
    }
    csv(f,mode,k,q.id,pos.str(),rows.str(),corners.str());
  }
}
} // namespace

int main(int argc,char** argv){
  require(argc==4,"usage: faces scratch_dir output_dir A|B");
  string root=argv[3],base=string(argv[2])+"/"+root;
  ofstream out(base+".faces.csv"),dist(base+".distance.csv"),examples_out(base+".corners.csv"),
           hist(base+".obstructions.csv");
  csv(out,"population","disjoint","order","sets","present","pairwise","pairwise_present","cubes",
      "minimal_holes","rescued","pairwise_missing","no_monotone_path","one_missing_facet");
  csv(dist,"population","dx","dt","open","closed");
  csv(examples_out,"population","order","origin","row.x","origin_rows","present_indices");
  csv(hist,"population","paths","max_order","minimal_hole","rescued");
  array<W,bits> remote{};
  for(U i=0;i<bits;++i)remote[i]=far(i);
  for(string mode:{"lag","all","kept"}){
    auto v=observed(root,mode);Ports g(v);
    vector<FaceTotals> local(omp_get_max_threads());
    #pragma omp parallel
    {
      vector<Corner> face;
      #pragma omp for schedule(dynamic,1024)
      for(U i=0;i<v.size();++i){
        W n=0;
        for(U b=0;b<bits;++b)if(g.across(i,b,false)!=empty_id)n|=W(1)<<b;
        inspect(i,g,n,local[omp_get_thread_num()],face,remote);
      }
    }
    FaceTotals sum;
    for(auto& q:local)sum.add(q);
    for(U x=0;x<10;++x)for(U dt=0;dt<5;++dt)
      csv(dist,mode,x,dt,sum.dist[x][dt][0],sum.dist[x][dt][1]);
    for(U j=0;j<2;++j)for(U k=2;k<=maxdeg;++k)sum.a[j][k].emit(out,mode,j,k);
    for(U k=0;k<=maxdeg;++k)csv(hist,mode,sum.records,k,sum.with_hole[k],sum.extra[k]);
    examples(examples_out,g,sum,mode);
    out.flush();cerr<<root<<" "<<mode<<" subsets\n";
  }
}
