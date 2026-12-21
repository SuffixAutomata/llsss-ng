#include "artifact.hpp"
using namespace fragments;

struct Reader {
  vector<unsigned char> b;
  size_t pos=0;
  W checksum=14695981039346656037ULL;
  template<class T=W> T read(){
    T v;
    require(pos+sizeof(v)<=b.size(),"read outside archive");
    memcpy(&v,b.data()+pos,sizeof(v));
    pos+=sizeof(v);
    return v;
  }
  Reader(string path,Geo g,string rule){
    static_assert(endian::native==endian::little);
    ifstream f(path,ios::binary|ios::ate);
    require(f&&f.tellg()>1024,"missing or short archive");
    b.resize(f.tellg());f.seekg(0);
    require(bool(f.read((char*)b.data(),b.size())),"read failed");
    pos=b.size()-8;
    for(size_t i=0;i<pos;++i)checksum=(checksum^b[i])*1099511628211ULL;
    require(read()==checksum,"checksum mismatch");
    auto header=string_view((char*)b.data(),min(b.size(),size_t(4096)));
    const string geo=to_string(g.k)+"c"+to_string(g.p)+"-w"+
      to_string(g.mirror?2*g.w-(g.mirror==1):g.w);
    require(header.starts_with("RLIFE-LLSSS-CP") && header.substr(28,rule.size())==rule &&
      header.substr(36+rule.size(),geo.size())==geo &&
      U(header[36+rule.size()+geo.size()+11])==g.mirror,"manifest/header mismatch");
    pos=header.find("XNRF");require(pos!=string_view::npos,"missing narrow frontier");pos+=4;
  }
};

// Labeled, compact prefix tree. Keep a stable ID even when an edge
// is split by a record from an earlier depth. Expand to levels once.
struct Radix {
  struct Node {
    U parent,start,h;
    R mask;
  };
  vector<Node> nodes{{0,0,0,0}};
  unordered_map<W,U> next;
  Rows labels;
  static W key(U i,R v){return (W(i)<<16)|v;}
  U insert(Slice a,R source) {
    U pos=0,h=a.size();
    while(nodes[pos].h<h) {
      require(nodes.size()<UINT32_MAX-2,"too many nodes");
      U d=nodes[pos].h,id=nodes.size();
      auto [it,added]=next.try_emplace(key(pos,a[d]),id);
      if(added) {
        require(labels.size()+h-d<UINT32_MAX,"too many edges");
        nodes.push_back({pos,U(labels.size()),h,0});
        labels.insert(labels.end(),a.begin()+d,a.end());
        pos=id;
        break;
      }
      U child=it->second;
      auto& old=nodes[child];
      auto stop=mismatch(a.data()+d+1,a.data()+min(h,old.h),labels.data()+old.start+1).first;
      U common=stop-a.data();
      if(common==old.h)pos=child;
      else {
        Node split{pos,old.start,common,0};
        old.start+=common-d;
        it->second=old.parent=id;
        next.emplace(key(id,labels[old.start]),child);
        nodes.push_back(split);
        pos=id;
      }
    }
    nodes[pos].mask|=source;
    return pos;
  }
  void expand(Tree& t) {
    next.clear();next.rehash(0);
    vector<U> begin(nodes.size()+1),child(nodes.size()-1);
    for(U i=1;i<nodes.size();++i)++begin[nodes[i].parent+1];
    partial_sum(begin.begin(),begin.end(),begin.begin());
    vector<U> cursor=begin;
    for(U i=1;i<nodes.size();++i)child[cursor[nodes[i].parent]++]=i;
    vector<U> todo{0};
    for(size_t i=0;i<todo.size();++i){
      U n=todo[i];
      auto lo=child.begin()+begin[n],hi=child.begin()+begin[n+1];
      sort(lo,hi,[&](U a,U b){return labels[nodes[a].start]<labels[nodes[b].start];});
      todo.insert(todo.end(),lo,hi);
    }
    U depth=0;
    for(auto it=todo.rbegin();it!=todo.rend();++it){
      auto& v=nodes[*it];
      nodes[v.parent].mask|=v.mask;
      depth=max(depth,v.h);
    }
    vector<U> layer,after;
    t.edge.reserve(labels.size()+1);
    t.level={0,1};t.edge.push_back({0,0,nodes[0].mask});cursor[0]=0;
    layer.assign(child.begin(),child.begin()+begin[1]);
    for(U h=1;h<=depth;++h){
      after.clear();
      for(auto n:layer){
        const auto& x=nodes[n];
        U d=nodes[x.parent].h,par=h>d+1?cursor[n]:cursor[x.parent];
        cursor[n]=t.edge.size();
        t.edge.push_back({par,labels[x.start+h-1-d],x.mask});
        if(h<x.h)after.push_back(n);
        else after.insert(after.end(),child.begin()+begin[n],child.begin()+begin[n+1]);
      }
      layer.swap(after);
      t.level.push_back(t.edge.size());
    }
    require(t.edge.size()==1+labels.size(),"incomplete expansion");
    for(auto& tip:t.tips)tip.id=cursor[tip.id];
    sort(t.tips.begin(),t.tips.end());
  }
};

void ingest(Tree& t,Radix& rad,Intern& di,const string& file,string rule,string tag,
            R flag,ostream& out){
  auto g=t.g;
  Reader f(file,g,rule);
  f.pos+=4;
  U probe=f.read<U>();W goal=f.read();
  require(f.read()==0 && f.read<uint8_t>()==0,"expected open narrow frontier");
  f.pos+=5*4+6*8;
  W blocks=f.read(); Rows path,d;W count=t.tips.size(),words=0,bounds=0;
  U lo=UINT32_MAX,hi=0;
  for(U b=1;b<=blocks;++b) {
    W n=f.read();
    require(n>=3 && n<=1U<<26,"bad block");
    auto end=f.pos+n*8;
    U h=f.read(),m=f.read();
    require(h>=2*g.p && h<=16384 && m<=n,"bad height/count");
    lo=min(lo,h);hi=max(hi,h);
    path.resize(h);
    for(U i=0;i<m;++i) {
      W head=f.read(),shared=head&((W(1)<<56)-1);
      require(shared<h && (!shared || i),"invalid shared path");
      U bits=head>>63?(g.w==10?10:g.w<=12?12:16):16;
      U per=64/bits,j=0;
      W v=0;
      auto field=[&]()->R {
        if(j%per==0)v=f.read();
        R r=v&((1<<bits)-1);v>>=bits;++j;
        return r;
      };
      auto row=[&](){
        R r=field();
        require(r<(1u<<g.w),"too many bits in row");return r;
      };
      generate(path.begin()+shared,path.end(),ref(row));
      Tip tip{rad.insert(path,flag),b,i,flag,R((head>>56)&127),{}};
      for(U j=0;j<tip.bound;++j)row();
      bounds+=tip.bound>0;
      for(U j=0;j<g.slots();++j){
        U len=field()+(bits!=16);
        require(len && len<=1u<<g.w,"invalid domain length");
        words+=len;d.resize(len);
        generate(d.begin(),d.end(),ref(row));
        require(is_sorted(d.begin(),d.end()) && adjacent_find(d.begin(),d.end())==d.end(),
                "expected strictly increasing domain");
        tip.d[j]=di.add(d);
      }
      t.tips.push_back(tip);
    }
    require(f.pos==end,"bad packed block size");
  }
  // The queue is followed by controller data. Its bytes were checksummed too.
  require(f.pos<=f.b.size()-8,"truncated archive");
  csv(out,tag,flag,f.b.size(),f.checksum,probe,goal,lo,hi,blocks,t.tips.size()-count,bounds,words);
  out.flush();
  cerr<<tag<<" records "<<t.tips.size()-count<<" lists "<<t.dom.size()<<" trie edges "<<rad.labels.size()<<'\n';
}

void check(const Tree& t,string prefix){
  Geo g=t.g;
  ofstream out(prefix+".levels.csv");
  csv(out,"h","prefixes","tips","records","branches","max_arity");
  W invalid=0,bad_domain=0;
  size_t j=0;
  for(U h=0;h<=t.height();++h){
    U l=t.level[h],r=t.level[h+1];
    size_t z=j;
    U tips=0,branch=0,arity=0;
    while(j<t.tips.size() && t.tips[j].id<r){
      tips+=j==z||t.tips[j-1].id!=t.tips[j].id;
      ++j;
    }
    for(U i=l;i<r;){
      U k=i+1;while(k<r && t.edge[k].parent==t.edge[i].parent)++k;
      if(k<r)require(t.edge[k].parent>t.edge[i].parent,"nonmonotone parents");
      branch+=k-i>=2;arity=max(arity,k-i);i=k;
    }
    csv(out,h,r-l,tips,j-z,branch,arity);
  }
  #pragma omp parallel for schedule(static) reduction(+:invalid)
  for(U i=1;i<t.edge.size();++i){
    if(i<t.level[2*g.p]){invalid+=t.edge[i].value!=0;continue;}
    U a=t.up(i,g.p-g.k),b=t.up(a,g.k),c=t.up(b,g.p);
    invalid+=!g.valid(t.edge[c].value,t.edge[b].value,t.edge[i].value,t.edge[a].value);
  }
  #pragma omp parallel for schedule(dynamic,1024) reduction(+:bad_domain)
  for(U i=0;i<t.tips.size();++i){
    auto& tip=t.tips[i];auto v=t.window(tip.id);
    for(U j=0;j<g.slots();++j)
      for(R x:t.dom[tip.d[j]])
        bad_domain+=!g.valid(v[j],v[g.p+j],x,v[g.p+j+g.k]);
  }
  cerr<<"invalid prefix rows "<<invalid<<", invalid domain entries "<<bad_domain<<'\n';
  require(!invalid&&!bad_domain,"unexpected physical violations");
}

int main(int argc,char** argv) {
  require(argc==6,"usage: import sources.tsv archive_dir scratch_dir output_dir series");
  string series=argv[5],idx=string(argv[3])+"/"+series,out=string(argv[4])+"/"+series;
  ifstream src(argv[1]);ofstream counts(out+".sources.csv");
  csv(counts,"tag","flag","bytes","fnv64","probe","goal","lo","hi","blocks","records","bounds","values");
  Tree t;
  {
    Radix rad;Intern di(t.dom);string line;
    U flag=1;
    while(getline(src,line)){
      if(line.empty() || line[0]=='#')continue;
      istringstream in(line);
      string id,tag,mirror,rule,path;U p,k,w;
      require(bool(in>>id>>tag>>p>>k>>w>>mirror>>rule>>path),"missing source fields");
      if(id!=series)continue;
      Geo g=geom(p,k,w,mirror,rule);
      if(flag==1)t.g=g;
      require(g==t.g && flag<=UINT16_MAX,"inconsistent group");
      ingest(t,rad,di,string(argv[2])+"/"+path,rule,tag,flag,counts);
      flag*=2;
    }
    require(flag>1,"no such series");
    rad.expand(t);
  }
  check(t,out);
  t.write(idx+".bin");
  cerr<<series<<' '<<t.edge.size()-1<<" distinct prefixes, "<<t.tips.size()<<" records\n";
}
