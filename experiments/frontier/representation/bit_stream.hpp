#pragma once
#include "queue.hpp"
#if defined(__BMI2__)
#include <immintrin.h>
#endif

namespace repr {
struct Writer {
  U shift=0;
  Word v=0;
  std::vector<Word> a;
  void put(U x,U n) {
    v|=Word(x)<<shift;
    shift+=n;
    if(shift>=64) {
      shift-=64;
      a.push_back(v);
      v=Word(x)>>(n-shift);
    }
  }
  Word bits() const {return a.size()*64+shift;}
  void finish() {
    if(shift) a.push_back(v);
    shift=0;v=0;
  }
};
struct Reader {
  const std::vector<Word>& a;
  U pos=0,shift=0;
  Word get() {
    require(!shift && pos<a.size(),"bad alignment");
    return a[pos++];
  }
  U take(U n) {
    require(pos<a.size(),"past end");
    Word value=a[pos]>>shift;
    shift+=n;
    if(shift>=64) {
      shift-=64;++pos;
      if(shift) {
        require(pos<a.size(),"short word");
        value|=a[pos]<<(n-shift);
      }
    }
    return value&((1u<<n)-1);
  }
  void finish() {pos+=shift!=0;shift=0;}
};
inline U compress(U x,U mask) {
#if defined(__BMI2__)
  return _pext_u32(x,mask);
#else
  U result=0;
  for(U i=0;mask;mask&=mask-1,++i) result|=U(bool(x&(mask&-mask)))<<i;
  return result;
#endif
}
inline U expand(U x,U mask) {
#if defined(__BMI2__)
  return _pdep_u32(x,mask);
#else
  U result=0;
  while(mask) {
    if(x&1) result|=mask&-mask;
    mask&=mask-1;x>>=1;
  }
  return result;
#endif
}
struct Recent {
  std::array<Rows,256> values{};
  static U key(Rows v) {
    return mix(v.size()|(Word(v[0])<<16)|(Word(v.back())<<32)|(Word(v[v.size()/2])<<48))&255;
  }
  void reset() {values.fill({});}
};

} // namespace repr
