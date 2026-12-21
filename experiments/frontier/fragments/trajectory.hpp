#pragma once

// Disclose only supplied cell values. No alternate branch is evaluated.
#include "equations.hpp"
namespace fragments {
struct Known {
  string name;
  Geo g;
  U length,pop=0;
  vector<R> y;
  array<R,18> prior{};
  U anchor()const{
    if(any_of(prior.begin(),prior.end(),[](auto v){return v!=0;}))return 0;
    require(y.front(),"missing leading activity");
    return 1+countr_zero(y.front());
  }
  Known(string name,Geo geo,Slice past,Slice path):name(name),g(geo),length(path.size()),
                                                    y(path.begin(),path.end()){
    require(past.size()==2*g.p && 2*g.p<=prior.size(),"wrong incoming history");
    copy(past.begin(),past.end(),prior.begin());
    for(U v:y)pop+=popcount(v);
  }
  explicit Known(string path){
    name=filesystem::path(path).stem().string();
    ifstream in(path);
    string edge,rule;
    require(bool(in>>rule>>g.k>>g.p>>edge>>g.w),"missing geometry");
    require(g.k>0 && g.k<g.p && g.p<=9 && g.w>=3 && g.w<=15,"unknown geometry");
    g.mirror=edge=="even"?2:edge=="odd"?1:0;
    require(g.mirror||edge=="bg","unknown edge");
    require(rule=="B36/S245"||rule=="B36/S125"||rule=="B3/S23","unknown rule");
    g.birth=rule=="B3/S23"?8:72;
    g.survive=rule=="B3/S23"?12:rule=="B36/S125"?38:52;
    U x;
    while(in>>x){
      require(x<(1u<<g.w),"bad row value");y.push_back(x);pop+=popcount(x);
    }
    require(in.eof()&&!y.empty()&&y.front()&&y.back(),"bad recorded ship");
    length=y.size();y.resize(length+4*g.p);
    auto get=[&](int i)->R{return i<0?0:y[i];};
    for(int i=0,p=g.p;i<int(y.size());++i)
      require(g.valid(get(i-2*p),get(i-p),get(i),get(i-p+g.k)),"bad return in archive");
  }
  bool bit(U id)const{return y[id/g.w]>>(id%g.w)&1;}
};
struct Cell {U fixed=0,index=0,truth=0;};
struct Selection {U id,count;};

struct Stats {
  W samples=0,bad=0,open=0,front=0,span=0,none=0;
  U maxbad=0,maxopen=0,maxfront=0,maxspan=0;
  U decisions=0,yes=0,forced=0,forced_live=0,questions_back=0;
  void see(U a,U b,U c,U d,U inactive){
    ++samples;bad+=a;open+=b;front+=c;span+=d;none+=inactive;
    maxbad=max(maxbad,a);maxopen=max(maxopen,b);
    maxfront=max(maxfront,c);maxspan=max(maxspan,d);
  }
};
constexpr array policy{"rows","earliest","smallest","near","anywhere","seal",
                       "old125","cut125","cut150","cut200","cut300","cut400","cut800",
                       "old100","old110","old150","old175","old200","old300","old400","old800",
                       "ends125"};
// Exact connectivity of *remaining* predicates. Rewinding a fixed
// answer only adds dependencies, so a single reverse union-find sweep
// suffices. Each factor is kept intact after dropping inert inputs.
// Keep all components touching the unknown future as a precaution.
struct Components {
  vector<int> p;
  vector<int> bad;
  U tail;
  explicit Components(U n,U horizon,U cells):p(n,-1),bad(n),tail(horizon){
    fill(bad.begin()+horizon,bad.begin()+cells,1);
  }
  U root(U i){
    if(p[i]<0)return i;
    return p[i]=root(p[i]);
  }
  void merge(U i,U j){
    i=root(i);j=root(j);
    if(i==j)return;
    if(p[i]>p[j])swap(i,j);
    p[i]+=p[j];p[j]=i;
    bad[i]+=bad[j];
  }
  bool keep(U i){return bad[root(i)]!=0;}
};

struct Residual {
  const Known& ship;
  const Layout& g;
  vector<Cell> c;
  U n;
  Components comp;
  set<U> open;
  vector<U> visit;
  U failed=0;

  Residual(const Known& s,const Layout& layout,const vector<Cell>& last):
      ship(s),g(layout),c(last),n(g.touches.size()),
      comp(n+g.scope.size(),n-2*g.width*g.geo.p,n),visit(n){
    for(U f=0;f<c.size();++f)insert(f);
  }
  void insert(U f){
    auto& q=c[f];auto& gate=*g.scope[f].table;
    U i=q.fixed*gate.states+q.index;
    U dep=gate.essential[i];
    require((!dep)==bool(gate.always[i]) && gate.possible[i],"wrong residual");
    if(q.fixed && dep)open.insert(f);
    else open.erase(f);
    for(U m=dep;m;m&=m-1){
      int id=g.scope[f].id[countr_zero(m)];
      require(id>=0,"negative free variable");
      comp.merge(n+f,id);
    }
    if(!gate.valid[q.index]){++comp.bad[comp.root(n+f)];++failed;}
  }
  void release(U id){
    for(auto [f,k]:g.touches[id]){
      auto& q=c[f];auto& gate=*g.scope[f].table;
      U before=gate.essential[q.fixed*gate.states+q.index];
      if(!gate.valid[q.index]){--comp.bad[comp.root(n+f)];--failed;}
      q.fixed^=k;q.index&=~k;
      require(!(before&~gate.essential[q.fixed*gate.states+q.index]),"nonmonotone dependency");
      insert(f);
    }
  }

  void summarize(ostream& out,ostream& plot,const vector<U>& tape,const vector<U>& steps,U m,
                 const Stats& stat){
    auto mode=policy[m];
    vector<U> recorded;
    for(U i=0;i<n;++i)if(ship.bit(i))recorded.push_back(i);
    vector<U> when(n,UINT32_MAX);
    for(U j=0;j<tape.size();++j){
      require(tape[j]<comp.tail,"unrepresented exterior interaction");
      when[tape[j]]=j;
    }
    vector<string> lines;
    U cursor=tape.size(),peak_unqueried=0;
    Stats kept;
    W source=0,broken=0;
    for(U j=steps.size();j>0;--j){
      while(cursor>steps[j-1])release(tape[--cursor]);
      source+=open.size();broken+=failed;
      U guards=0,bits=0,lo=UINT32_MAX,hi=0,empty=0,optional=0;
      for(U id:recorded)if(when[id]>=cursor&&!comp.keep(id))++optional;
      peak_unqueried=max(peak_unqueried,optional);
      for(auto f:open)if(comp.keep(n+f)){
        ++guards;lo=min(lo,f/g.span);hi=max(hi,f/g.span);empty+=!c[f].index;
        for(U k=c[f].fixed;k;k&=k-1){
          int id=g.scope[f].id[countr_zero(k)];
          if(id>=0 && visit[id]!=j){visit[id]=j;++bits;}
        }
      }
      require(guards>=failed && failed,"lost active equation");
      kept.see(failed,guards,bits,hi-lo+1,empty);
      if((j-1)%32==0){
        ostringstream row;
        csv(row,ship.name,mode,j-1,failed,open.size(),guards,bits,lo,hi,optional);
        lines.push_back(row.str());
      }
    }
    require(broken==stat.bad && source==stat.open,"forward and reverse guards differ");
    for(auto it=lines.rbegin();it!=lines.rend();++it)plot<<*it;
    csv(out,ship.name,mode,stat.samples,stat.bad,stat.open,kept.open,kept.front,kept.span,
        kept.maxopen,kept.maxfront,kept.maxspan,peak_unqueried);
  }
};

// Graph of the active residual predicates only. Protect every broken
// equation and every contact with a future equation beyond the last
// open one. Both make a connection to a virtual root. Include even
// entirely undecided factors between the two ends of the active area.
// A cut vertex left at its reference value separates entire satisfied
// branches. This is a preference for a question, not a forced answer.
struct Pressure {
  struct Node {
    U time,low,weight,degree,neighbors[10];
    bool root,priced;
  };
  vector<Node> nodes;
  vector<U> ids;
  U first=0,pick=0,benefit=0,serial=0,n;
  U calls=0,separated=0,go_live=0,retired=0,peak=0,spent=0;
  explicit Pressure(const Layout& g):nodes(g.touches.size()+g.scope.size()),n(g.touches.size()){}
  void append(U a,U b){
    auto& v=nodes[a];
    if(!v.degree)ids.push_back(a);
    require(v.degree<10,"too many contacts");
    v.neighbors[v.degree++]=b;
  }
  void visit(U i,U parent){
    auto& v=nodes[i];
    v.time=++serial;
    v.low=v.root?0:v.time;v.weight=v.priced;
    U removed=0;
    for(U j=0;j<v.degree;++j){
      U q=v.neighbors[j];
      if(q==parent)continue;
      auto& u=nodes[q];
      if(!u.time){
        visit(q,i);
        v.low=min(v.low,u.low);v.weight+=u.weight;
        if(u.low>=v.time)removed+=u.weight;
      }else v.low=min(v.low,u.time);
    }
    if(i<n && (removed>benefit || (removed==benefit && i<pick))){
      benefit=removed;pick=i;
    }
  }
  void analyze(const Layout& g,const vector<Cell>& c,const set<U>& open,U cursor){
    ++calls;
    for(U i:ids)nodes[i]={};
    ids.clear();serial=benefit=0;first=pick=n;
    U rows=1+*open.rbegin()/g.span;
    for(U f=cursor/g.width*g.span;f<rows*g.span;++f){
      auto& gate=*g.scope[f].table;
      auto& q=c[f];
      nodes[n+f].root=!gate.valid[q.index];
      nodes[n+f].priced=q.fixed!=0;
      for(U m=gate.essential[q.fixed*gate.states+q.index];m;m&=m-1){
        U id=g.scope[f].id[countr_zero(m)];
        append(n+f,id);append(id,n+f);
      }
    }
    for(U i:ids)if(i<n){
      first=min(first,i);
      auto& a=nodes[i];
      a.root=i+2*g.geo.p*g.width>=rows*g.width;
    }
    for(U i:ids)if(nodes[i].root && !nodes[i].time)visit(i,UINT32_MAX);
  }
};
constexpr U start_pressure=6;
constexpr array limits{125u,125u,150u,200u,300u,400u,800u,100u,110u,150u,175u,200u,300u,400u,800u,125u};
static_assert(limits.size()+start_pressure==policy.size());

struct Record {
  const Known& ship;
  const Layout& g;
  U method;
  bool close;
  vector<Cell> c;
  vector<uint8_t> fixed,refcount;
  vector<Contact> queue;
  vector<U> tape,steps;
  U cursor=0,ones=0,zeros=0,front=0,nobody=0,pinned=0;
  set<U> active,open;
  Stats stat;
  Pressure pressure;

  Record(const Known& s,const Layout& layout,U m,bool gac,U end=0):ship(s),g(layout),method(m),close(gac),
      c(g.scope.size()),fixed(g.touches.size()),refcount(g.touches.size()),pressure(g){
    for(U f=0;f<c.size();++f){
      auto& q=c[f];auto& a=g.scope[f];
      for(U i=0;i<a.table->k;++i){
        int id=a.id[i];
        if(id<0){
          q.fixed|=1u<<i;
          U b=id+2*g.geo.p*g.width;
          q.index|=((ship.prior[b/g.width]>>(b%g.width))&1)<<i;
        }else q.truth|=ship.bit(id)<<i;
      }
      q.truth|=q.index;
      require(a.table->valid[q.truth],"bad table on recorded ship");
      if(q.fixed)update(f);
    }
    // Anchor the leading live bit. The suffix and upper bits of the
    // same row remain free, including the recorded blank padding.
    for(U i=0;i<ship.anchor();++i)set_value(i);
    require(end<ship.length,"too many fixed rows");
    pinned=end*g.width;
    for(U i=fixed.size()-pinned;i<fixed.size();++i)set_value(i);
    propagate();
  }
  // A guard is open whenever it touches a decided input and still
  // rules out some values of the remaining inputs. A decided site
  // remains on the boundary until its last open guard goes away.
  void boundary(U f,bool plus){
    auto& a=g.scope[f];auto& q=c[f];
    if(plus){open.insert(f);nobody+=!q.index;}
    else {open.erase(f);nobody-=!q.index;}
    for(U m=q.fixed;m;m&=m-1){
      int id=a.id[countr_zero(m)];
      if(id<0)continue;
      if(plus)front+=!refcount[id]++;
      else {require(refcount[id]>0,"bad reference count");if(!--refcount[id])--front;}
    }
  }
  void update(U f){
    auto& a=g.scope[f];auto& b=*a.table;auto& q=c[f];
    if(!b.valid[q.index])active.insert(f);
    else active.erase(f);
    U j=q.fixed*b.states+q.index;
    require(b.possible[j] && (q.truth&q.fixed)==q.index,"known answer lost");
    if(b.always[j])return;
    boundary(f,true);
    if(!close)return;
    for(U m=(b.states-1)^q.fixed;m;m&=m-1){
      U k=m&-m,u=j+k*b.states;
      if(!b.possible[u]||!b.possible[u+k]){
        U value=!b.possible[u],id=a.id[countr_zero(k)];
        require(value==ship.bit(id),"implication disagrees with supplied answer");
        queue.push_back({id,value});
      }
    }
  }
  void set_value(U id){
    require(!fixed[id],"duplicate answer");
    fixed[id]=1;tape.push_back(id);
    U bit=ship.bit(id);
    ones+=bit;zeros+=!bit;
    for(auto [f,k]:g.touches[id]){
      if(open.contains(f))boundary(f,false);
      auto& q=c[f];
      q.fixed|=k;
      if(bit)q.index|=k;
      update(f);
    }
    while(cursor<fixed.size()&&fixed[cursor])++cursor;
  }
  void propagate(){
    while(!queue.empty()){
      auto [id,value]=queue.back();queue.pop_back();
      if(fixed[id])continue;
      ++stat.forced;stat.forced_live+=value;
      set_value(id);
    }
  }
  int effect(U id)const{
    int gain=0;
    for(auto [f,b]:g.touches[id]){
      auto& q=c[f];auto& gate=*g.scope[f].table;
      auto& v=gate.logmass[2];
      U j=(q.fixed|b)*gate.states+q.index;
      gain+=v[j+b]-v[j];
    }
    return gain;
  }
  U regulate(){
    if(method<start_pressure)return UINT32_MAX;
    U ends=2*g.width*g.geo.p+(method==policy.size()-1?pinned:0);
    U limit=limits[method-start_pressure]*ends/100;
    if(open.size()<=limit)return UINT32_MAX;
    auto& r=pressure;
    r.peak=max<U>(r.peak,open.size());
    if(method==start_pressure || method>=13){
      ++r.calls;++r.spent;
      return cursor;
    }
    r.analyze(g,c,open,cursor);
    // This operation is exact for existence. Check that the observed
    // target itself has no optional activity on any retired component.
    for(U i:r.ids)if(i<r.n && !r.nodes[i].time){
      require(!ship.bit(i),"target has nonessential activity");
      set_value(i);++r.retired;
    }
    U before=tape.size();
    propagate();
    require(tape.size()==before,"retired component affected the outside");
    if(open.size()<=limit)return UINT32_MAX;
    ++r.spent;
    if(!r.benefit){
      U first=r.n;
      for(auto i:r.ids)if(i<r.n && !fixed[i])first=min(first,i);
      require(first<r.n,"no live pressure contact");
      return first;
    }
    ++r.separated;r.go_live+=ship.bit(r.pick);
    return r.pick;
  }
  Selection next()const{
    U first=*active.begin();
    if(!method || (method==5 && cursor/g.width+2*g.geo.p<first/g.span))return {cursor,2};
    U width=11,f=UINT32_MAX,clause=0;
    for(U j:active){
      if((method==3||method==5) && j/g.span>=first/g.span+g.geo.p)break;
      auto& q=c[j];
      U m=g.scope[j].table->get(q.fixed,q.index);
      require(m && (m&q.truth),"impossible implication");
      if(U(popcount(m))<width){width=popcount(m);clause=m;f=j;}
      if(method==1 || width<=U(1+close))break;
    }
    int best=INT32_MIN;
    U pick=UINT32_MAX;
    for(U m=clause;m;m&=m-1){
      U id=g.scope[f].id[countr_zero(m)];
      int val=method==2?0:effect(id);
      if(val>best || (method!=2 && val==best)){best=val;pick=id;}
    }
    require(pick<fixed.size()&&!fixed[pick] && (!close||width>1),"bad disclosure");
    return {pick,width};
  }
  void disclose(ostream* trace=nullptr){
    U last=0,h=0,checkpoint=0;
    while(!active.empty()){
      U choice=regulate();
      steps.push_back(tape.size());
      auto [id,width]=choice==UINT32_MAX?next():Selection{choice,2};
      U r=id/g.width;
      U span=1+(*open.rbegin())/g.span-(*open.begin())/g.span;
      stat.see(active.size(),open.size(),front,span,nobody);
      if(trace && h>=checkpoint){
        csv(*trace,ship.name,policy[method],close,h,ones,zeros,stat.decisions,cursor/g.width,
            r,active.size(),open.size(),front,nobody,*open.begin()/g.span,*open.rbegin()/g.span);
        checkpoint=h+32;
      }
      stat.questions_back+=r<last;last=r;
      if(width==1){
        ++stat.forced;stat.forced_live+=ship.bit(id);
        require(ship.bit(id),"wrong unit edit");
      }else{
        ++stat.decisions;stat.yes+=ship.bit(id);
      }
      set_value(id);propagate();++h;
    }
    require(ones<=ship.pop && ones+zeros==
            ship.anchor()+pinned+stat.forced+stat.decisions+pressure.retired,"bad disclosure totals");
  }
  void report(ostream& out,ostream& trace,ostream& summary,ostream& plots){
    disclose(&trace);
    auto& s=stat;
    require(s.samples && ones==ship.pop,"recorded activity not completely disclosed");
    csv(out,ship.name,policy[method],close,ship.length,ship.pop,2*g.geo.p*g.width,ones,zeros,
        s.samples,s.decisions,s.yes,s.forced,s.forced_live,s.questions_back,s.bad,s.open,s.front,
        s.span,s.none,s.maxbad,s.maxopen,s.maxfront,s.maxspan,open.size(),front,cursor/g.width,
        pressure.calls,pressure.spent,pressure.separated,pressure.go_live,pressure.retired,pressure.peak);
    if(close)Residual(ship,g,c).summarize(summary,plots,tape,steps,method,stat);
  }
};
} // namespace fragments

