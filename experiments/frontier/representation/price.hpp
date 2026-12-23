#pragma once
#include "tape.hpp"
namespace repr {
// Uncapped upper cost at a successful node. "child" includes the
// choice entering the winning child and bounds its changed continuation.
// With next=true, choose the sibling following the one now in progress.
inline U promote_price(U before,U last,U rank,U width,U child,U age,
                       U quantum,bool next,U destination) {
  U base=before+child;
  if(width==1 || base<=age) return base;
  if(next) {
    if(age<before)
      return child<=quantum && before-age<last ? age+child : base;
    return base+(rank+1<width?quantum:0);
  }
  if(!destination) return base;
  if(destination>rank) return base+quantum;
  if(destination==rank && before>age && child<=quantum) return age+child;
  return base;
}
} // namespace repr
