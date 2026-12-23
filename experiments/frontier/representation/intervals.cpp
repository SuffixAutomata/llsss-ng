// Reuse a refutation in other contexts via its local equations. An
// alphabet symbol is three masks plus two bits marking real boundaries.
#include "questions.hpp"

namespace {
using namespace repr;
struct Dictionary {
  struct Entry {U key=none;};
  const std::vector<Certificate>& clauses;
  std::vector<Entry> index;
  U mask;
  std::array<Word,12> distinct{};
  static Word update(Word hash,Row value) {return hash*0x9e3779b97f4a7c15ULL+value+1;}
  static Word add(Word x,const Letters& w,U j) {
    return update(x,w[j]+(j==0?4096:j==9?8192:j==10?12288:0));
  }
  static bool same(const Certificate& a,const Letters& w,U start,U end) {
    if(a.right-a.left!=int(end-start)) return false;
    if((!a.left)!=(!start) || ((a.right>=9 || end>=9) && a.right!=end)) return false;
    return std::equal(w.begin()+start,w.begin()+end+1,a.letters.begin()+a.left);
  }
  explicit Dictionary(const std::vector<Certificate>& src):clauses(src),
     index(std::bit_ceil(2*src.size())),mask(index.size()-1) {
    U last=0;
    for(U i=0;i<clauses.size();++i) {
      auto& k=clauses[i];
      require(k.call>=last,"unordered strip records");
      last=k.call;
      Word hash=0;
      for(U j=k.left;j<=k.right;++j) hash=add(hash,k.letters,j);
      U slot=mix(hash)&mask;
      while(index[slot].key!=none && !same(src[index[slot].key],k.letters,k.left,k.right))
        slot=(slot+1)&mask;
      if(index[slot].key==none) {
        index[slot].key=i;
        ++distinct[k.right-k.left+1];
      }
    }
  }
  // The only use of the original certificate here is to check the
  // result. Scan every possible interval until a shortest hit is known.
  U match(const Certificate& z,U until) const {
    U best=12;
    for(U l=0;l<11;++l) {
      Word hash=0;
      for(U r=l;r<11 && r+1-l<best;++r) {
        hash=add(hash,z.letters,r);
        U slot=mix(hash)&mask;
        while(index[slot].key!=none) {
          const auto& v=clauses[index[slot].key];
          if(same(v,z.letters,l,r)) {
            if(v.call<until) best=r+1-l;
            break;
          }
          slot=(slot+1)&mask;
        }
      }
    }
    require(best>=U(z.right-z.left+1),"matching interval shorter than minimum");
    return best;
  }
};
void evaluate(const std::string& a,const std::string& b,std::ostream& out) {
  auto records=load<Certificate>(scratch(a)+".strips");
  auto training=load<Certificate>(scratch(b)+".strips");
  Dictionary db(training);
  std::vector<Byte> h(records.size());
  #pragma omp parallel for schedule(static)
  for(U i=0;i<records.size();++i) h[i]=db.match(records[i],a==b?records[i].call:none);
  std::array<Word,13> hits{},complete{},pairs{};
  for(U i=0,j;i<records.size();i=j) {
    U w=0;
    for(j=i;j<records.size() && records[j].call==records[i].call;++j) {
      ++hits[h[j]];
      w=std::max<U>(w,h[j]);
    }
    ++complete[w];
    pairs[w]+=j-i;
  }
  for(U i=1;i<=12;++i)
    out<<a<<','<<b<<','<<i<<','<<(i==12?0:db.distinct[i])<<','<<hits[i]<<','<<complete[i]<<','<<pairs[i]<<'\n';
}
}
int main(int argc,char** argv) {
  require(argc==2,"intervals result_directory");
  std::ofstream out(std::string(argv[1])+"/intervals.csv");
  out<<"test,train,length_or_miss12,distinct,pair_hits,calls_covered,pairs_in_covered\n";
  for(auto f:{"A","B"}) for(auto g:{"A","B"}) evaluate(f,g,out);
}
