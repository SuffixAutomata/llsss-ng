// Measure local implications *on the way to an already known record*.
// Each step reveals one recorded difference, plus previously undisclosed
// equalities. There is no backtracking or trial of another assignment.
#include "equations.hpp"

using namespace fragments;
namespace {
constexpr U horizon=27,sites=(horizon+1)*14,factors=(horizon+1)*16;
constexpr array methods{"all","local","smallest","influence","reverse","later",
                        "impact_later","uniform","odds3","odds15"};

struct Cell {
  // A local truth-table index, initialized with the first record.
  // The fixed mask initially covers the entire past and the fork.
  U index,goal,fixed;
};
struct Input {
  array<Cell,factors> cells;
  array<U,horizon+1> bits;
  Input(const Layout& g,const R* a,const R* b){
    require(popcount(U(*a^*b))==1 && equal(a-2*g.geo.p,a,b-2*g.geo.p),"unexpected fork");
    for(U f=0;f<g.span*g.rows;++f){
      auto& s=g.scope[f];
      U i=0,j=0;
      for(U k=0;k<s.table->k;++k){
        int id=s.id[k]+2*g.geo.p*g.width,t=id/g.width-2*g.geo.p,x=id%g.width;
        i|=((a[t]>>x)&1)<<k;
        j|=((b[t]>>x)&1)<<k;
      }
      require(s.table->valid[i] && s.table->valid[j],"table and archive mismatch");
      cells[f]={(i&~s.fixed)|(j&s.fixed),j,s.fixed};
    }
    bits[0]=0;
    for(U i=1;i<g.rows;++i)bits[i]=bits[i-1]+popcount(U(a[i]^b[i]));
  }
};
struct Results {
  W n=0,bits=0,revealed=0,equalities=0,all_first=0,all_units=0,rest=0,
    missed=0,initial=0,max_active=0,active=0,reverse=0,out_of_order=0,flights=0,
    forced=0,at_first=0,opens=0,uniform=0,values=0,only_hit=0,peak=0,contact=0,initial_unit=0;
  array<W,11> sizes{};
  void emit(ostream& out,U age,U method,string sample){
    csv(out,sample,methods[method],age,n,bits,revealed,equalities,all_first,all_units,rest,
        missed,initial,max_active,active,reverse,out_of_order,flights,forced,at_first,opens,
        uniform,values,only_hit,peak,contact,initial_unit,
        sizes[1],sizes[2],sizes[3],sizes[4],sizes[5],sizes[6],sizes[7],sizes[8],sizes[9],sizes[10]);
  }
};
struct Event {U h,l,r;};
struct Disclosure {
  const Layout& g;
  U end;
  array<Cell,factors> c;
  U list[factors],where[factors],n=0;
  explicit Disclosure(const Layout& g,const Input& a,U rows):g(g),end(rows*g.span){
    copy_n(a.cells.data(),end,c.data());
    for(U f=0;f<end;++f){
      where[f]=factors;
      if(!g.scope[f].table->valid[c[f].index])mark(f);
    }
  }
  void mark(U f){
    if(where[f]<factors)return;
    where[f]=n;list[n++]=f;
  }
  void clear(U f){
    if(where[f]==factors)return;
    U last=list[--n];
    list[where[f]]=last;
    where[last]=where[f];where[f]=factors;
  }
  void reveal(U id,bool change){
    for(auto [f,k]:g.touches[id])if(f<end){
      auto& v=c[f];
      require(!(v.fixed&k) && change==bool((v.index^v.goal)&k),"not a recorded decision");
      v.fixed|=k;
      if(change){
        v.index^=k;
        if(g.scope[f].table->valid[v.index])clear(f);
        else mark(f);
      }
    }
  }
  // Boolean derivative at the current inputs. No suffix is proposed.
  int influence(U id,U method)const{
    int result=0;
    for(auto [f,k]:g.touches[id])if(f<end){
      const auto& gate=*g.scope[f].table;
      U j=c[f].index;
      if(method<7)result+=int(gate.valid[j^k])-int(gate.valid[j]);
      else {
        const auto& mass=gate.logmass[method-7];
        U u=(c[f].fixed|k)*gate.states+j;
        result+=mass[u^k]-mass[u];
      }
    }
    return result;
  }
  void measure(U bits,U method,Results& z){
    ++z.n;z.bits+=bits;z.initial+=n;
    U steps=0,wrong=0,back=0,last=0,last_x=0,high=0,maximum=n,nonunit=0;
    while(n){
      z.active+=n;maximum=max(maximum,n);
      U f=0,clause=0,width=0;
      W best=UINT64_MAX;
      for(U j=0;j<n;++j){
        U r=list[j];auto& a=c[r];
        auto& gate=*g.scope[r].table;
        U m=method?gate.get(a.fixed,a.index):((gate.states-1)^a.fixed);
        require(m && (m&(a.index^a.goal)),"clause misses disclosed target");
        U w=popcount(m),tie=method==4?factors-1-r:r;
        W cost=method<2?tie:(W(w)<<16)|tie;
        if(cost<best){best=cost;f=r;clause=m;width=w;}
      }
      auto& a=c[f];
      auto& s=g.scope[f];
      U acceptable=clause&(a.index^a.goal);
      ++z.sizes[width];
      if(width==1){++z.forced;z.initial_unit+=steps==0;}
      else {
        ++nonunit;
        // 2520 = lcm(1,...,10); expected first hits in integer units.
        z.uniform+=2520*popcount(acceptable)/width;
        z.only_hit+=has_single_bit(acceptable);
        z.values+=width;++z.opens;
      }
      U skipped=0;
      while(clause){
        U k=(method==4||method==5)?bit_width(clause)-1:countr_zero(clause);
        if(method==3||method>=6){
          int val=INT32_MIN;
          for(U m=clause;m;m&=m-1){
            U x=countr_zero(m);
            int gain=influence(s.id[x],method);
            if(gain>val || (method>=6 && gain==val)){k=x;val=gain;}
          }
        }
        clause^=1u<<k;
        U id=s.id[k],row=id/g.width;
        bool change=acceptable>>k&1;
        reveal(id,change);
        if(!change){++skipped;++z.equalities;continue;}
        if(row<last){++back;++z.reverse;}
        z.out_of_order+=row<high;
        z.contact+=steps && abs(int(last_x)-int(id%g.width))<=1;
        high=max(high,row);last=row;last_x=id%g.width;
        wrong+=!!skipped;
        z.at_first+=width>1 && skipped==0;
        ++steps;
        break;
      }
    }
    require(steps && steps<=bits,"wrong disclosure length");
    z.revealed+=steps;z.rest+=steps<bits;z.missed+=wrong;z.flights+=!!back;
    z.all_units+=!nonunit;z.all_first+=!wrong;z.peak=max<W>(z.peak,maximum);z.max_active+=maximum;
  }
};
void sample(ostream& out,const Tree& t,const Layout& g,vector<Event> e,string name){
  auto D=3*g.geo.p,p=g.geo.p;
  if(name=="shuffled"){
    // Uniform independent endpoint within each original child at D.
    // First endpoint IDs always start a contiguous descendant interval.
    unordered_map<U,U> lengths;
    auto choose=[&](U left,U seed){
      U& n=lengths[left];
      if(!n){
        U id=t.up(left,D),next=left+1;
        while(next<t.edge.size() && t.up(next,D)==id)++next;
        n=next-left;
      }
      return left+mix(seed+4242)%n;
    };
    for(U i=0;i<e.size();++i){
      auto& a=e[i];
      a.l=choose(a.l,2*i);a.r=choose(a.r,2*i+1);
    }
  }
  vector<Input> a;
  a.reserve(e.size());
  for(auto& v:e){
    R x[46],y[46];
    if(name=="reversed")swap(v.l,v.r);
    t.past(v.l,x,5*p+1);t.past(v.r,y,5*p+1);
    a.emplace_back(g,x+2*p,y+2*p);
  }
  set<U> ages{p-g.geo.k,p,p+2,p+p/2,p*2,p*2+p/2,3*p};
  vector<pair<U,U>> work;
  for(U method=0;method<methods.size();++method)for(U age:ages){
    if(name!="late" && (method<2||method==4||(age!=p && age!=2*p && age!=3*p)))continue;
    work.emplace_back(method,age);
  }
  vector<ostringstream> lines(work.size());
  #pragma omp parallel for schedule(dynamic,1)
  for(U i=0;i<lines.size();++i){
    auto [j,age]=work[i];
    Results z;
    for(auto& input:a){
      Disclosure v(g,input,age+1);
      v.measure(input.bits[age],j,z);
    }
    z.emit(lines[i],age,j,name);
  }
  for(auto& line:lines)out<<line.str();
  out.flush();
  require(bool(out),"cannot write results");
  cerr<<name<<' '<<a.size()<<" pairs checked\n";
}
} // namespace
int main(int argc,char** argv){
  require(argc==4,"usage: implications scratch_dir output_dir series");
  string s=argv[3],base=string(argv[1])+"/"+s;
  Tree t(base+".bin",false);
  require(t.g.p<=9 && t.g.w<=14,"unexpected archived geometry");
  Layout g(t.g);
  ifstream file(base+".events",ios::ate|ios::binary);
  require(file && file.tellg()>0 && file.tellg()%sizeof(Event)==0,"missing fork table");
  vector<Event> e(file.tellg()/sizeof(Event));
  file.seekg(0);file.read((char*)e.data(),sizeof(Event)*e.size());
  require(bool(file),"incomplete fork table");
  ofstream out(string(argv[2])+"/"+s+".implications.csv");
  csv(out,"sample","method","age","events","available_changes","revealed_changes","revealed_equalities",
      "first_only","units_only","with_remaining","missed","initial","sum_peak","sum_active",
      "backward","out_of_order","with_backward","forced","first","nonunit","expected_x2520",
      "options","single_hit","peak","neighbor","forced_first",
      "w1","w2","w3","w4","w5","w6","w7","w8","w9","w10");
  if(s=="E20"){
    auto mid=lower_bound(e.begin(),e.end(),1658u,[](auto& x,U h){return x.h<h;});
    sample(out,t,g,vector<Event>(mid,e.end()),"late");
    sample(out,t,g,vector<Event>(mid,e.end()),"reversed");
    sample(out,t,g,vector<Event>(mid,e.end()),"shuffled");
    sample(out,t,g,vector<Event>(e.begin(),mid),"earlier");
  }else {
    sample(out,t,g,e,"all");
    sample(out,t,g,e,"reversed");
  }
}
