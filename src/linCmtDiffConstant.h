#ifndef __LINCMTDIFFCONSTANT_H__
#define __LINCMTDIFFCONSTANT_H__

#define diffKa 1
#define diffP1 2
#define diffV1 4
#define diffP2 8
#define diffP3 16
#define diffP4 32
#define diffP5 64
// Not a parameter: the model reads linCmtB() Hessians (which1 -20/-21)
#define diffHess 128
// Bits 8-14 mark the parameters that carry the second-order reads (the bit of each
// parameter above, shifted left by diffMarkShift): the jet of the Hessian pass keeps the
// pairs that have a marked parameter and drops the others.  Not marked, every pair is kept.
#define diffMarkShift 8

// Lane (bit number) of a parameter in the masks above: ka 0, p1 1 ... p5 6.
// The pair (a, b), a <= b, of two lanes is bit a * 7 + b of a pair set.
//
// The marked parameters for a set of pairs: lanes chosen one at a time, the one that
// is in the most pairs not yet covered first (ties: the lowest lane), until every
// pair has a marked lane.  Returns the marks as diffMarkShift-shifted parameter bits.
static inline int linCmtHessMarks(unsigned long long pairs) {
  int marks = 0;
  while (pairs != 0) {
    int best = 0, bestN = -1;
    for (int l = 0; l < 7; l++) {
      int n = 0;
      for (int o = 0; o < 7; o++) {
        const int a = l < o ? l : o, b = l < o ? o : l;
        n += (int)((pairs >> (a * 7 + b)) & 1ULL);
      }
      if (n > bestN) { bestN = n; best = l; }
    }
    for (int o = 0; o < 7; o++) {
      const int a = best < o ? best : o, b = best < o ? o : best;
      pairs &= ~(1ULL << (a * 7 + b));
    }
    marks |= (1 << best) << diffMarkShift;
  }
  return marks;
}

#define linCmtCentral 1
#define linCmtPeripheral1 2
#define linCmtPeripheral2 4
#define linCmtDepot 8
#define linCmtConc 16

#define linCmtNormal 0
#define linCmtSsInf8 1
#define linCmtSsInf 2
#define linCmtSsBolus 3

#endif // __LINCMTDIFFCONSTANT_H__
