#ifndef __LINCMTREVERSE_H__
#define __LINCMTREVERSE_H__
// The reverse (adjoint) sweep of the one modal kernel (linCmtKernel.h), written on the same scalar T
// (double, or jet<1, 1> for the second-order contraction by forward-over-reverse).  One interval is
// the step record {t0 = dt start, h = dt, a = amounts before it (one stage), rates}: the layout of
// rxStepRec with s = 1, so the linCmt amounts are pseudo-states of the shared step-record machinery.
// stepVjp<T> maps the costate on the amounts after an interval to the costate before it and
// accumulates the adjoints of the micro constants and the nodes (RevAcc); mapParams() turns the
// sums into the adjoint of the PK parameters with one forward jet of the dispositon per theta.
#include "linCmtKernel.h"
#include <array>
#include <vector>

namespace lck {

  // adjoints of what the kernel reads from theta: the micro constants (Micro<T> reused as the
  // container, kout kept apart), the nodes of Disp::xs (index as in Disp), the input rates
  template <class T> struct RevAcc {
    Micro<T> mb;
    T x[MS], rd, rc;
    void clear() {
      const T z = 0.0;
      mb.ka = mb.k10 = mb.k12 = mb.k21 = mb.k13 = mb.k31 = mb.kout = rd = rc = z;
      for (int i = 0; i < MS; ++i) x[i] = z;
    }
  };

  // member of Micro<T> that feeds / drains peripheral q (1: k12, k21; 2: k13, k31)
  template <class T> inline T Micro<T>::* kIn(int q) { return q == 1 ? &Micro<T>::k12 : &Micro<T>::k13; }
  template <class T> inline T Micro<T>::* kOut(int q) { return q == 1 ? &Micro<T>::k21 : &Micro<T>::k31; }

  // transpose of stepA(): (wb, ab) are the adjoints after the step and become those before it; w, a
  // are the values before it; the micro constants' and node's adjoints are added to acc / xb
  template <class T> void stepAT(const Prop<T>& p, const T& xk, const T *st, double rd, double rc, bool inf,
                                 const T *w, const T& a, T *wb, T& ab, RevAcc<T>& acc, T& xb) {
    const Micro<T>& m = *p.mc;
    Micro<T>& g = acc.mb;
    const int c = p.c;
    const T bc = wb[c], wc = w[c];
    T nc = st[0] * bc, b0 = 0.0;
    g.kout += -wc * bc;
    xb += -wc * bc;
    if (m.oral) {
      b0 = wb[0];
      g.ka += w[0] * (bc - b0);
      xb += -w[0] * b0;
      wb[0] = st[1] * b0 + m.ka * bc;
    }
    for (int q = 1; q < m.ncmt; ++q) {
      const T bq = wb[c + q];
      g.*kOut<T>(q) += w[c + q] * (bc - bq);
      g.*kIn<T>(q) += wc * bq;
      xb += -w[c + q] * bq;
      nc += m.*kIn<T>(q) * bq;
      wb[c + q] = m.*kOut<T>(q) * bc - st[1 + q] * bq;
    }
    wb[c] = nc;
    if (!inf) return;
    xb += -a * ab;
    acc.rd += b0 * a;
    acc.rc += bc * a;
    ab = -xk * ab + rc * bc + rd * b0;
  }

  // d f[x_0..x_k] / d x_i = f[x_0..x_k, x_i]: from the same ddRow on the node list with x_i repeated (it
  // stays sorted; coinciding nodes are the series).  It depends on the interval's length only, so the
  // table is kept per distinct (dt, infusion) like PropCache.
  template <class T> struct NodeTab {
    double t = -1.0;
    bool inf = false;
    T d[MS][MS];  // d[i][k] for node i of p.x
    Prop<T> pr;   // the interval's propagator (divided differences f), kept with the table
  };

  template <class T> void nodeTab(const Prop<T>& p, double t, bool inf, NodeTab<T>& nt) {
    static_assert(!InvDiv<T>::v, "node adjoints are first-order types");
    nt.t = t;
    nt.inf = inf;
    for (int i = inf ? 1 : 0; i < p.m; ++i) {  // with an infusion node 0 leads: constant
      T xs[MS + 1];
      for (int j = 0; j <= i; ++j) xs[j] = p.x[j];
      for (int j = i; j < p.m; ++j) xs[j + 1] = p.x[j];
      Prop<T> q = p;
      q.x = xs;
      q.m = p.m + 1;
      ddRow(q, t, i);
      for (int k = i; k < p.m; ++k) nt.d[i][k] = q.f[k + 1];
    }
  }

  template <class T> void fNodeBars(const Prop<T>& p, const T *fb, const NodeTab<T>& nt, RevAcc<T>& acc) {
    const int off = nt.inf ? 0 : 1;
    for (int i = nt.inf ? 1 : 0; i < p.m; ++i)
      for (int k = i; k < p.m; ++k) acc.x[i + off] += fb[k] * nt.d[i][k];
  }

  // costate y0b before one interval from the costate yb after it; acc gets the parameters' adjoints
  template <class T> void stepVjp(const Disp<T>& dp, const T *y0, double rd, double rc, double t,
                                  const T *yb, T *y0b, RevAcc<T>& acc, const NodeTab<T> *tab = nullptr) {
    Prop<T> p;
    const bool inf = rd != 0.0 || rc != 0.0;
    if (tab != nullptr) p = tab->pr;
    else makeProp(p, dp, inf, t);
    const int n = p.n, m = p.m, off = inf ? 0 : 1;
    T w[MS][MS], a[MS], fb[MS];
    a[0] = 1.0;
    for (int i = 0; i < n; ++i) w[0][i] = y0[i];
    for (int k = 1; k < m; ++k) {
      for (int i = 0; i < n; ++i) w[k][i] = w[k - 1][i];
      a[k] = a[k - 1];
      stepA(p, p.x[k - 1], p.st + 4 * (k - 1), rd, rc, inf, w[k], a[k]);
    }
    T wb[MS], ab = 0.0;
    for (int k = m - 1; k >= 0; --k) {
      if (k < m - 1) stepAT(p, p.x[k], p.st + 4 * k, rd, rc, inf, w[k], a[k], wb, ab, acc, acc.x[k + off]);
      fb[k] = 0.0;
      for (int i = 0; i < n; ++i) {
        fb[k] += yb[i] * w[k][i];
        wb[i] = (k < m - 1 ? wb[i] : T(0.0)) + p.f[k] * yb[i];
      }
    }
    NodeTab<T> loc;
    if (tab == nullptr) { nodeTab(p, t, inf, loc); tab = &loc; }
    fNodeBars(p, fb, *tab, acc);
    for (int i = 0; i < n; ++i) y0b[i] = wb[i];
  }

  // the steady states (kernel: ssBolus, ssInfusion, ssInfinite)
  // zb = M^-T yb for M = I - Phi(tau); the adjoint of every column of Phi is y_j zb
  template <class T> void ssPhiVjp(const Disp<T>& dp, double tau, const T *yb, const T *y, T *zb,
                                   RevAcc<T>& acc) {
    Prop<T> p;
    makeProp(p, dp, false, tau, true);
    const int n = p.n;
    T M[MS][MS], e[MS], col[MS], cb[MS], dummy[MS];
    for (int j = 0; j < n; ++j) {
      for (int i = 0; i < n; ++i) e[i] = (i == j) ? 1.0 : 0.0;
      applyProp(p, e, 0.0, 0.0, col);
      for (int i = 0; i < n; ++i) M[j][i] = -col[i];  // transposed
    }
    for (int i = 0; i < n; ++i) zb[i] = yb[i];
    solveSmall(M, zb, n);
    for (int j = 0; j < n; ++j) {
      for (int i = 0; i < n; ++i) { e[i] = (i == j) ? 1.0 : 0.0; cb[i] = y[j] * zb[i]; }
      stepVjp(dp, e, 0.0, 0.0, tau, cb, dummy, acc);
    }
  }

  // bolus: db = d(sum yb . y)/d(dose vector)
  template <class T> void ssBolusVjp(const Disp<T>& dp, const T *d, double tau, const T *yb, T *db,
                                     RevAcc<T>& acc) {
    T y[MS];
    ssBolus(dp, d, tau, y);
    ssPhiVjp(dp, tau, yb, y, db, acc);
  }

  template <class T> void ssInfusionVjp(const Disp<T>& dp, double rd, double rc, double dur, double tau,
                                        const T *yb, RevAcc<T>& acc) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    T zero[MS], z[MS], y1[MS], y[MS], zb[MS], zb2[MS], dummy[MS];
    for (int i = 0; i < n; ++i) zero[i] = 0.0;
    propagate(dp, zero, rd, rc, dur, z);
    propagate(dp, z, 0.0, 0.0, tau - dur, y1);
    for (int i = 0; i < n; ++i) y[i] = y1[i];
    ssSolve(dp, tau, y);
    ssPhiVjp(dp, tau, yb, y, zb, acc);
    stepVjp(dp, z, 0.0, 0.0, tau - dur, zb, zb2, acc);
    stepVjp(dp, zero, rd, rc, dur, zb2, dummy, acc);
  }

  // y = -A^-1 b: the adjoints of ka, k10 and the peripheral rates
  template <class T> void ssInfiniteVjp(const Micro<T>& m, double rd, double rc, const T *yb, RevAcc<T>& acc) {
    const int c = m.oral;
    T cb = yb[c];
    if (m.oral) acc.mb.ka += -yb[0] * rd / (m.ka * m.ka);
    for (int q = 1; q < m.ncmt; ++q) {
      const T yq = (rc + rd) / m.k10 * m.*kIn<T>(q) / m.*kOut<T>(q);
      acc.mb.*kIn<T>(q) += yb[c + q] * yq / m.*kIn<T>(q);
      acc.mb.*kOut<T>(q) += -yb[c + q] * yq / m.*kOut<T>(q);
      cb += yb[c + q] * m.*kIn<T>(q) / m.*kOut<T>(q);
    }
    acc.mb.k10 += -cb * (rc + rd) / (m.k10 * m.k10);
  }

  // ---- the record sequence ---------------------------------------------------------------
  // One record: [ss state or bolus] then the step dt with the rates.  ss: 0 none, 1 bolus at steady
  // state (amt into cmt every tau), 2 infusion at steady state (tinf, tau), 3 infinite infusion.
  struct Rec { double dt, rd, rc; int ss; double tau, tinf, amt; int cmt; };
  template <class T> using Amts = std::vector<std::array<T, MS> >;

  template <class T> void recStart(const Disp<T>& dp, const Rec& r, T *y) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    T d[MS];
    for (int i = 0; i < n; ++i) d[i] = i == r.cmt ? r.amt : 0.0;
    if (r.ss == 1) ssBolus(dp, d, r.tau, y);
    else if (r.ss == 2) ssInfusion(dp, r.rd, r.rc, r.tinf, r.tau, y);
    else if (r.ss == 3) ssInfinite(dp.mc, r.rd, r.rc, y);
    else for (int i = 0; i < n; ++i) y[i] += d[i];
  }

  // yp[k] = amounts before the step of record k (dose added), yk[k] = amounts after it
  template <class T> void recForward(const Disp<T>& dp, const std::vector<Rec>& R, Amts<T>& yp, Amts<T>& yk) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    T y[MS], z[MS];
    for (int i = 0; i < n; ++i) y[i] = 0.0;
    yp.resize(R.size());
    yk.resize(R.size());
    for (size_t k = 0; k < R.size(); ++k) {
      recStart(dp, R[k], y);
      for (int i = 0; i < n; ++i) yp[k][i] = y[i];
      propagate(dp, y, R[k].rd, R[k].rc, R[k].dt, z);
      for (int i = 0; i < n; ++i) y[i] = yk[k][i] = z[i];
    }
  }

  // costate before a record's start (dose, steady state): the ss records cut the carry
  template <class T> void recStartVjp(const Disp<T>& dp, const Rec& r, const T *yp, T *cb, T *db,
                                      RevAcc<T>& acc) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    T d[MS];
    for (int i = 0; i < n; ++i) { d[i] = i == r.cmt ? r.amt : 0.0; db[i] = cb[i]; }
    if (r.ss == 1) ssBolusVjp(dp, d, r.tau, cb, db, acc);
    else if (r.ss == 2) ssInfusionVjp(dp, r.rd, r.rc, r.tinf, r.tau, cb, acc);
    else if (r.ss == 3) ssInfiniteVjp(dp.mc, r.rd, r.rc, cb, acc);
    if (r.ss != 0) for (int i = 0; i < n; ++i) cb[i] = 0.0;
    (void)yp;
  }

  // the node table of a record's step, from the cache of this theta (built on a miss)
  template <class T> const NodeTab<T> *nodeTabFor(const Disp<T>& dp, const Rec& r, bool inf,
                                                  std::vector<NodeTab<T> >& cache) {
    for (const NodeTab<T>& e : cache) if (e.t == r.dt && e.inf == inf) return &e;
    cache.reserve(64);
    Prop<T> p;
    makeProp(p, dp, inf, r.dt);
    cache.emplace_back();
    nodeTab(p, r.dt, inf, cache.back());
    cache.back().pr = p;
    return &cache.back();
  }

  // The reverse sweep: seeds[k] = costate on the amounts after record k.  Returns the dose adjoints
  // (d objective / d dose amount of record k) and fills acc.
  template <class T> void recReverse(const Disp<T>& dp, const std::vector<Rec>& R, const Amts<T>& yp,
                                     const Amts<T>& seeds, RevAcc<T>& acc, std::vector<T>& doseBar) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    T cb[MS], g[MS], db[MS];
    for (int i = 0; i < n; ++i) cb[i] = 0.0;
    doseBar.assign(R.size(), T(0.0));
    std::vector<NodeTab<T> > cache;
    for (size_t k = R.size(); k-- > 0;) {
      for (int i = 0; i < n; ++i) g[i] = seeds[k][i] + cb[i];
      const bool inf = R[k].rd != 0.0 || R[k].rc != 0.0;
      stepVjp(dp, yp[k].data(), R[k].rd, R[k].rc, R[k].dt, g, cb, acc, nodeTabFor(dp, R[k], inf, cache));
      recStartVjp(dp, R[k], yp[k].data(), cb, db, acc);
      doseBar[k] = db[R[k].cmt];
    }
  }

  // ---- from the micro constants and nodes to the PK parameters ----------------------------
  inline double lane(double) { return 0.0; }
  inline double lane(const stan::math::jet<1, 1>& x) { return x.g_[0]; }

  // pbar_l = sum_c bar_c dc/dp_l for the micro constants and nodes c (O = 1: first derivatives, v
  // unused); lane: its derivative along v (the bar's own lane plus bar times the second derivative)
  template <int N, int O, class T> void addMap(const T& bar, const stan::math::jet<N, O>& c, const double *v,
                                              double *pv, double *pl) {
    using J = stan::math::jet<N, O>;
    for (int l = 0; l < N; ++l) {
      pv[l] += val(bar) * c.g_[l];
      pl[l] += lane(bar) * c.g_[l];
      if constexpr (O > 1) for (int m = 0; m < N; ++m) pl[l] += val(bar) * c.h_[J::at(l, m)] * v[m];
    }
  }

  template <int N, int O, class T> void mapParams(const RevAcc<T>& acc, const Disp<stan::math::jet<N, O> >& dj,
                                           const double *v, double *pv, double *pl) {
    for (int l = 0; l < N; ++l) pv[l] = pl[l] = 0.0;
    const Micro<stan::math::jet<N, O> >& m = dj.mc;
    addMap<N, O>(acc.mb.ka, m.ka, v, pv, pl);
    addMap<N, O>(acc.mb.k10 + acc.mb.kout, m.k10, v, pv, pl);
    if (m.ncmt > 1) {
      addMap<N, O>(acc.mb.k12 + acc.mb.kout, m.k12, v, pv, pl);
      addMap<N, O>(acc.mb.k21, m.k21, v, pv, pl);
    }
    if (m.ncmt > 2) {
      addMap<N, O>(acc.mb.k13 + acc.mb.kout, m.k13, v, pv, pl);
      addMap<N, O>(acc.mb.k31, m.k31, v, pv, pl);
    }
    for (int i = 1; i <= dj.m; ++i) addMap<N, O>(acc.x[i], dj.xs[i], v, pv, pl);
  }

}  // namespace lck
#endif
