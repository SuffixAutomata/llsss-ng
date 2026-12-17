#include "probe.hpp"
using namespace rlife::llsss;
using namespace std;
int main(int argc,char**argv){
 for(int arg=1;arg<argc;arg++){
 Options opt;opt.loadfile=argv[arg];opt.inspection_only=true;opt.worker_count=2;opt.explicitly_set.insert("threads");
 Solver s(opt);auto&t=s.slices_;int h=s.height_,n=t.size();if(n!=5)abort();
 vector<vector<vector<int>>> adj(n);
 vector<vector<vector<uint8_t>>> paths(n);
 for(int i=0;i<n;i++){
  adj[i].resize(t[i].leaf_count());
  for(auto m=t[i].leaf_begin();m<t[i].leaf_end();m++)paths[i].push_back(t[i].lineage(m));
  if(i<n-1)s.walk_current_edges(i,[&](auto l,auto r,const auto&,auto&){adj[i][l-t[i].leaf_begin()].push_back(r-t[i+1].leaf_begin());});
 }
 // Enumerate all 4 active bits of a width-6 row. The final two cells are background.
 vector<int> possible[16][16][16];
 for(int a=0;a<16;a++)for(int b=0;b<16;b++)for(int c=0;c<16;c++){
   int out=0;
   for(int i=0;i<5;i++){
    int neighbors=0;
    for(int row:{a,b,c})for(int u=i-1;u<=i+1;u++)neighbors+=row>>abs(u)&1;
    bool live=(b>>i)&1;
    if((live&&(neighbors==2||neighbors==3))||(!live&&neighbors==3))out|=1<<i;
   }
   if(out<16)possible[a][b][out].push_back(c);
 }
 map<array<int,3>,int> edges,leaves;
 int v[5]={};long long path_count=0;
 auto visit=[&](auto &self,int pos)->void{
  if(pos<n){for(int b:adj[pos-1][v[pos-1]]){v[pos]=b;self(self,pos+1);}return;}
  path_count++;
  auto row=[&](int d){int m=0;for(int x=0;x<4;x++)m|=(paths[x][v[x]][h+d]>>1)<<x;return m;};
  auto&X=possible[row(-14)][row(-7)][row(-4)];
  auto&Y=possible[row(-13)][row(-6)][row(-3)];
  bool joint=false;
  for(int x:X)for(int y:Y)for(int z:possible[row(-10)][row(-3)][x])if(!possible[row(-6)][y][z].empty())joint=true;
  int mask=joint?16:0;
  for(int j=0;j<4;j++)if(!possible[row(j-14)][row(j-7)][row(j-4)].empty())mask|=1<<j;
  for(int j=0;j<5;j++){
   leaves[{j,v[j],0}]|=mask;
   if(j<4)edges[{j,v[j],v[j+1]}]|=mask;
  }
 };
 for(int a=0;a<int(adj[0].size());a++){v[0]=a;visit(visit,1);}
 cout<<"paths "<<path_count<<endl;
 auto report=[](auto& m){int j=0,f=0,b=0;for(auto &p:m){int v=p.second;j+=v>=16;f+=(v&15)==15;b+=v==31;}cout<<m.size()<<" quartet "<<j<<" independent "<<f<<" both "<<b<<endl;};
 cout<<"edges ";report(edges);cout<<"leaves ";report(leaves);
 }}
