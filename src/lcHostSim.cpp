// Test hook: one synthetic subject solved through the real linCmtA() /
// linCmtB(), the way rxode2's linear-only solve (ind_linSolve) drives them,
// with no rxode2.  The solver structs are local stand-ins built from the
// host field list, the host offsets point at them for the call, and the
// offsets and host functions are restored after.
#define R_NO_REMAP
#include <Rcpp.h>
#include <algorithm>
#include <vector>
#include <cstring>
#include "lcHost.h"
#include "linCmtSensType.h"
#include "linCmtTape.h"
#include "linCmtAdjApi.h"
extern "C" void linCmtTapeReplay(const void *tape, int nt, int ncmt, int oral, int trans, const double *th, int nth,
                                 double *rep);

using namespace Rcpp;

extern "C" double linCmtA(rx_solve *rx, int id, double _t, int linCmt, int ncmt,
                          int oral0, int which, int trans, double p1, double v1,
                          double p2, double p3, double p4, double p5, double ka);
extern "C" double linCmtB(rx_solve *rx, int id, double _t, int linCmt, int ncmt,
                          int oral0, int which1, int which2, int trans, double p1,
                          double v1, double p2, double p3, double p4, double p5,
                          double ka);
extern "C" void ensureLinCmtA(int nCores);
extern "C" void ensureLinCmtB(int nCores);
extern "C" void linCmtFreeInd(rx_solving_options_ind *ind);
extern "C" void linCmtBindFree(rx_solving_options_ind *ind);
extern "C" void linCmtAdjTape(rx_solving_options_ind *ind, int on);
extern "C" const void *linCmtAdjTapeRows(rx_solving_options_ind *ind, int *n);
extern "C" int linCmtAdjSweep(rx_solving_options_ind *ind, linCmtAdjArgs *a);

// One struct per host prefix, with exactly the listed fields
#define LCSIM_FLD_(s, f, t, d) LCSIM_##s(f, t, d)
#define LCSIM_rx(f, t, d) t f d;
#define LCSIM_op(f, t, d)
#define LCSIM_ind(f, t, d)
struct lcSimRx {
  RXLC_HOST_FIELDS(LCSIM_FLD_)
};
#undef LCSIM_rx
#undef LCSIM_op
#define LCSIM_rx(f, t, d)
#define LCSIM_op(f, t, d) t f d;
struct lcSimOp {
  RXLC_HOST_FIELDS(LCSIM_FLD_)
  int numLinCarry; // read through the carry accessor, not an offset
};
#undef LCSIM_op
#undef LCSIM_ind
#define LCSIM_op(f, t, d)
#define LCSIM_ind(f, t, d) t f d;
struct lcSimInd {
  RXLC_HOST_FIELDS(LCSIM_FLD_)
  int n_all_times, linCmtCarryRow; // read through the carry accessors
  double linCmtIni[RXLC_ORIGIN_MAX]; // read through the initial-amounts accessor
};
#undef LCSIM_rx
#undef LCSIM_op
#undef LCSIM_ind

#define LCSIM_T_rx lcSimRx
#define LCSIM_T_op lcSimOp
#define LCSIM_T_ind lcSimInd
#define LCSIM_OFF_(s, f, t, d) _lcOff[lcOff_##s##f] = offsetof(LCSIM_T_##s, f);

static lcSimRx *lcSimRxCur = NULL;
static std::vector<double> lcSimTimes;

// Stand-ins for rxode2's carry accessors
static int lcSimNAll(rx_solving_options_ind *ind) {
  return ((lcSimInd*)ind)->n_all_times;
}
static int lcSimNumLinCarry(rx_solving_options *op) {
  return ((lcSimOp*)op)->numLinCarry;
}
static int *lcSimCarryRow(rx_solving_options_ind *ind) {
  return &((lcSimInd*)ind)->linCmtCarryRow;
}
static double *lcSimLinCmtIni(rx_solving_options_ind *ind) {
  return ((lcSimInd*)ind)->linCmtIni;
}

static rx_solve *lcSimGetRxSolve(void) {
  return (rx_solve*)lcSimRxCur;
}

static double lcSimGetTime(int idx, rx_solving_options_ind *ind) {
  (void)ind;
  return (idx >= 0 && idx < (int)lcSimTimes.size()) ? lcSimTimes[idx] : NA_REAL;
}

// rxode2's encoded evid for a bolus or rate infusion into linCmt state cmt
static int lcSimEvid(int cmt, int infusion) {
  return (infusion ? 10000 : 0) + 100*(cmt + 1) + 1;
}

// The records, the per-record call arguments and the stand-in structs with
// the buffers they point at.
struct lcSim {
  NumericVector t, doseAmt, doseRate, ssTau, ssVar;
  IntegerVector doseCmt, ss, ssCmt;
  NumericMatrix theta;
  int n, ncmt, oral0, trans, m, neq;
  bool useB;
  int hPar;
  double hStep;
  int forwardMax;
  lcSimRx rx;
  lcSimOp op;
  lcSimInd ind;
  std::vector<double> solve, inits, ini0, opInits, opIni0, save, infRate, dose, h;
  bool hostIni = true;
  // rxode2's calc_lhs pass at each row of the solve, after the row's event
  bool lhsInSolve = false;
  std::vector<int> ix, evid, idose;
  double scale[7] = {0, 0, 0, 0, 0, 0, 0};
  int extraEvid = 0;
  double extraDose = 0.0;
  ptrdiff_t saved[lcOffN];
  lcHostFn_getTime savedGetTime;
  lcHostFn_getRxSolve savedGetRx;
  lcIndInt_t savedNAll;
  lcOpInt_t savedNCarry;
  lcIndIntP_t savedRow;
  lcIndSolveThread_t savedThread;
  lcIndDblP_t savedIni;

  // p2In: the call's p2 (the eta-carry sentinels' value), NA for the record's
  double call(int i, int which1, int which2, double p2In = NA_REAL) {
    rx_solve *prx = (rx_solve*)&rx;
    if (useB) {
      double p2 = ISNAN(p2In) ? theta(i, 2) : p2In;
      return linCmtB(prx, 0, t[i], 0, ncmt, oral0, which1, which2, trans,
                     theta(i, 0), theta(i, 1), p2, theta(i, 3),
                     theta(i, 4), theta(i, 5), theta(i, 6));
    }
    return linCmtA(prx, 0, t[i], 0, ncmt, oral0, which1, trans,
                   theta(i, 0), theta(i, 1), theta(i, 2), theta(i, 3),
                   theta(i, 4), theta(i, 5), theta(i, 6));
  }

  // the record's dose, as rxode2's handle_evid() applies it
  void applyDose(int i, double *yp, bool rateOnly) {
    if (doseCmt[i] < 0) return;
    if (doseRate[i] != 0.0) {
      infRate[doseCmt[i]] += doseRate[i];
    } else if (!rateOnly) {
      yp[doseCmt[i]] += doseAmt[i];
    }
  }

  void fillRecords() {
    ix.resize(n);
    evid.assign(n, 0);
    dose.assign(n, 0.0);
    for (int i = 0; i < n; i++) {
      ix[i] = i;
      if (doseCmt[i] >= 0) {
        int inf = doseRate[i] != 0.0;
        evid[i] = lcSimEvid(doseCmt[i], inf);
        dose[i] = inf ? doseRate[i] : doseAmt[i];
        idose.push_back(i);
      }
    }
  }

  void setupStructs(int sensType, int ndiff, int sensPhi, int lagMask, int originMask) {
    memset(&rx, 0, sizeof(rx));
    memset(&op, 0, sizeof(op));
    memset(&ind, 0, sizeof(ind));
    solve.assign((size_t)n*neq, 0.0);
    // the subject's evaluated initial amounts (ini0) start the solve and go
    // to ind->linCmtIni; op->inits is the model's (opIni0, default ini0);
    // the amounts' sensitivities start at 0
    inits.assign(neq, 0.0);
    std::copy(ini0.begin(), ini0.end(), inits.begin());
    opInits.assign(neq, 0.0);
    const std::vector<double> &opSrc = opIni0.empty() ? ini0 : opIni0;
    std::copy(opSrc.begin(), opSrc.end(), opInits.begin());
    save.assign(neq, 0.0);
    infRate.assign(neq, 0.0);
    rx.subjects = (rx_solving_options_ind*)&ind;
    rx.op = (rx_solving_options*)&op;
    rx.ndiff = ndiff;
    rx.sensType = sensType;
    rx.linCmtScale = scale;
    rx.linCmtSensPhi = sensPhi;
    rx.linCmtSuspect = 1e-6;
    rx.linCmtForwardMax = forwardMax;
    op.neq = neq;
    op.inits = opInits.data();
    std::copy(ini0.begin(), ini0.end(), ind.linCmtIni);
    op.numLin = m;
    op.linCmtLagMask = lagMask;
    op.linCmtOriginMask = originMask;
    ind.idose = idose.empty() ? NULL : idose.data();
    ind.ndoses = (int)idose.size();
    ind.InfusionRate = infRate.data();
    ind.ix = ix.data();
    ind.solve = solve.data();
    ind.neqOverride = -1;
    ind.evid = evid.data();
    ind.extraDoseEvid = &extraEvid;
    ind.dose = dose.data();
    ind.extraDoseDose = &extraDose;
    ind.linCmtSave = save.data();
    ind.linH = h.data();
    ind.linCmtHparIndex = -2;
    ind.linCmtH = NA_REAL;
    ind.linCmtCarryTlast = NA_REAL;
    ind.linCmtCarryRow = -1;
    ind.n_all_times = n;
  }

  bool bound = false;

  // Point the host table at the stand-ins.  Callers allocate every R object
  // before this: an R error longjmps past unbind() and the destructor.
  void bind() {
    lcSimTimes.assign(t.begin(), t.end());
    memcpy(saved, _lcOff, sizeof(saved));
    savedGetTime = _lcHost_getTime;
    savedGetRx = _lcHost_getRxSolve;
    savedNAll = _lcIndNAllTimes;
    savedNCarry = _lcOpNumLinCarry;
    savedRow = _lcIndLinCmtCarryRow;
    savedThread = _lcIndSolveThread;
    savedIni = _lcIndLinCmtIni;
    bound = true;
    _lcOff[lcOffIndSize] = sizeof(lcSimInd);
    _lcOff[lcOffCarryMax] = RXLC_CARRY_MAXPAIRS;
    _lcOff[lcOffOriginMax] = RXLC_ORIGIN_MAX;
    RXLC_HOST_FIELDS(LCSIM_OFF_)
    lcSimRxCur = &rx;
    _lcHost_getTime = &lcSimGetTime;
    _lcHost_getRxSolve = &lcSimGetRxSolve;
    _lcIndNAllTimes = &lcSimNAll;
    _lcOpNumLinCarry = &lcSimNumLinCarry;
    _lcIndLinCmtCarryRow = &lcSimCarryRow;
    // NULL: an rxode2 that does not send the subject's initial amounts
    _lcIndLinCmtIni = hostIni ? &lcSimLinCmtIni : NULL;
    // rxode2's thread-slot accessor would read past the stand-in subject
    _lcIndSolveThread = NULL;
    ensureLinCmtA(1);
    ensureLinCmtB(1);
  }

  void freeInd() {
    linCmtFreeInd((rx_solving_options_ind*)&ind);
    linCmtBindFree((rx_solving_options_ind*)&ind);
  }

  // A C++ exception (Rcpp::stop) while bound still restores the host table.
  ~lcSim() {
    if (bound) unbind();
  }

  void unbind() {
    bound = false;
    freeInd();
    memcpy(_lcOff, saved, sizeof(saved));
    _lcHost_getTime = savedGetTime;
    _lcHost_getRxSolve = savedGetRx;
    _lcIndNAllTimes = savedNAll;
    _lcOpNumLinCarry = savedNCarry;
    _lcIndLinCmtCarryRow = savedRow;
    _lcIndSolveThread = savedThread;
    _lcIndLinCmtIni = savedIni;
    lcSimRxCur = NULL;
  }

  // a steady-state record: rxode2 switches the record's infusion on first,
  // then solves the steady state; returns whether the infusion was applied
  bool setupSs(int i, double *yp) {
    ind.linSS = ss[i];
    ind.doSS = ss[i] != 0;
    if (ss[i] == 0) return false;
    ind.linSStau = ssTau[i];
    ind.linSSvar = ssVar[i];
    ind.linSSbolusCmt = ssCmt[i];
    bool ssInf = doseCmt[i] >= 0 && doseRate[i] != 0.0;
    if (ssInf) applyDose(i, yp, true);
    return ssInf;
  }

  // the model's value call advancing record i from the previous record
  void advance(int i, double xp, double *yp, NumericVector &val) {
    ind.linCmtAlast = yp;
    ind.tprior = xp;
    ind.tout = t[i];
    if (hPar >= 0) {
      ind.linCmtHparIndex = hPar;
      ind.linCmtH = hStep;
    }
    val[i] = call(i, -1, useB ? -1 : 0);
    ind.linCmtHparIndex = -2;
    ind.linCmtH = NA_REAL;
    std::copy(save.begin(), save.begin() + neq, yp);
  }

  // one record of the solve loop, entered from the previous record's time xp
  void solveRecord(int i, double xp, NumericVector &val) {
    double *yp = solve.data() + (size_t)i*neq;
    if (i > 0) std::copy(yp - neq, yp, yp);
    ind.idx = i;
    bool ssInf = setupSs(i, yp);
    if (t[i] != xp || ss[i] != 0) advance(i, xp, yp, val);
