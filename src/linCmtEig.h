#ifndef __LINCMTEIG_H__
#define __LINCMTEIG_H__
// Eigenbasis adjoint of the linCmt kernel.  Central block A_c = V diag(mu) V^-1 with the eigenvectors in
// closed form from the rates; the depot and a running infusion are INPUT modes (rate x_s, coupling to
// the eigenmodes), so V^-1 never carries 1/(ka - lambda).  The costate sweep accumulates
// M_ij += u_i (w_j G_ij + sum_s c_js sigma_s H^s_ij) with G = dt exp[x_i, x_j] and H^s = dt^2 exp[x_i, x_j, x_s]
// (divided differences of exp, smooth at coinciding rates), and maps ONCE: Abar = V^-T M V^T.
#include "linCmtAdjLean.h"

namespace lck {

  template <class T> inline T eigPhi(const T& d) {  // (1 - exp(-d)) / d, d >= 0
    using std::exp;
    if (val(d) < 0.1) {
      T s = 1.0;
      for (int k = 11; k >= 1; --k) s = 1.0 - (d * s) / double(k + 1);
      return s;
    }
    return (1.0 - exp(-d)) / d;
  }
  template <class T> struct Nd { T x, e; };  // node x and its exponential
  inline bool isZero(double d) { return d == 0.0; }
  template <int NM, int ORD> inline bool isZero(const stan::math::jet<NM, ORD>& d) {
    bool z = d.v_ == 0.0;
    for (int k = 0; k < NM; ++k) z = z && d.g_[k] == 0.0;
    return z;
  }
  // exp[a, b] from the nodes' exponentials: plain quotient for a gap >= 0.1, series below
  template <class T> inline T eddE(const Nd<T>& a, const Nd<T>& b) {
    const T d = a.x - b.x;
    if (isZero(d)) return a.e;
    if (std::fabs(val(d)) >= 0.1) return (a.e - b.e) / d;
    const bool f = val(a.x) >= val(b.x);
    return (f ? a.e : b.e) * eigPhi(f ? d : T(-d));
  }
  template <class T> inline T edd3E(const Nd<T>& x, const Nd<T>& y, const Nd<T>& z) {  // exp[x, y, z]
    Nd<T> a = x, b = y, c = z;
    if (val(a.x) > val(b.x)) { Nd<T> t = a; a = b; b = t; }
    if (val(b.x) > val(c.x)) { Nd<T> t = b; b = c; c = t; }
    if (val(a.x) > val(b.x)) { Nd<T> t = a; a = b; b = t; }
    const T s = c.x - a.x;
    if (val(s) >= 0.1) return (eddE(b, c) - eddE(a, b)) / s;
    const T be = b.x - a.x;
    T h = 1.0, sum = 0.5, bp = 1.0;
    double fac = 0.5;
    for (int n = 1; n <= 11; ++n) {  // s < 0.1: the terms fall by more than 10 / (n + 2) each
      bp = bp * be;
      h = s * h + bp;
      fac /= double(n + 2);
      sum += fac * h;
    }
    return a.e * sum;
  }


  // costate arithmetic: a costate C times an operator T.  C = T (double, jet<1, 1>): plain products;
  // C = Co<Q>, T = jet<Q, 1>: the one-sweep costate of linCmtAdjLean.h
  template <class T> inline void czero(T& r) { r = 0.0; }
  template <int Q> inline void czero(Co<Q>& r) { coZero(r); }
  template <class T> inline void cadd(T& r, const T& a) { r += a; }
  template <int Q> inline void cadd(Co<Q>& r, const Co<Q>& a) { coAdd(r, a); }
  template <class T> inline void csub(T& r, const T& a, const T& b) { r = a - b; }
  template <int Q> inline void csub(Co<Q>& r, const Co<Q>& a, const Co<Q>& b) { coSub(r, a, b); }
  template <class T> inline void cmul(T& r, const T& c, const T& o) { r = c * o; }
  template <int Q> inline void cmul(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) { coMul(r, c, o); }
  template <class T> inline void cmadd(T& r, const T& c, const T& o) { r += c * o; }
  template <int Q> inline void cmadd(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) { coMadd(r, c, o); }
  template <class C> inline void cneg(C& r, const C& a) { C z; czero(z); csub(r, z, a); }

  // NC (1 to 3) is the number of central modes: the loops below have a compile-time length, and for NC < 3 the
  // central row of V is exactly 1 (only the k21 == k31 eigenvector of a three-compartment model has a 0)
  template <class T> struct EigSys {
    int nc = 0, oral = 0;
    T mu[3], V[3][3], L[3][3], r[3], kr[3], ka;  // V[i][j]: component i of mode j; L = V^-1 (row j); kr = ka r
    Micro<T> mc;
  };
  // per distinct dt: the operator tables with the constant factors already in (no per-record products of them)
  template <class T> struct EigTab {
    double dt = 0;
    bool inf = false;
    T E[3], G[3][3], Ed, dtEd, KG[3], RG0[3], RGd[3], KK[3], RHd[3][3], RH0[3][3];
  };
  template <class C> struct EigBars { C ka, k10, k12, k21, k13, k31; };

  template <class T> void makeEig(const Micro<T>& mc, EigSys<T>& s) {
    T lam[3];
    s.nc = disposition(mc, lam);
    s.oral = mc.oral;
    s.ka = mc.ka;
    s.mc = mc;
    for (int j = 0; j < s.nc; ++j) {
      s.mu[j] = -lam[j];
      T v[3], l[3];
      v[0] = 1.0;
      l[0] = 1.0;
      T nrm = 1.0;
      if (s.nc > 1) {
        const T a = mc.k21 - lam[j];
        const T b = s.nc > 2 ? T(mc.k31 - lam[j]) : T(0.0);
        if (s.nc > 2 && val(a) == 0.0 && val(b) == 0.0) {  // exact k21 == k31 eigenvector (0, k13, -k12)
          v[0] = 0.0; v[1] = mc.k13; v[2] = -mc.k12;
          l[0] = 0.0; l[1] = mc.k13; l[2] = -mc.k12;
          nrm = mc.k12 * mc.k12 + mc.k13 * mc.k13;
        } else {
          v[1] = mc.k12 / a; l[1] = mc.k21 / a;
          nrm = nrm + v[1] * l[1];
          if (s.nc > 2) { v[2] = mc.k13 / b; l[2] = mc.k31 / b; nrm = nrm + v[2] * l[2]; }
        }
      }
      for (int i = 0; i < s.nc; ++i) { s.V[i][j] = v[i]; s.L[j][i] = l[i] / nrm; }
      s.r[j] = s.L[j][0];
      s.kr[j] = s.ka * s.r[j];
    }
  }

  template <class T> void eigTab(const EigSys<T>& s, double dt, bool inf, EigTab<T>& t) {
    using std::exp;
    t.dt = dt;
    t.inf = inf;
    const int nc = s.nc;
    Nd<T> n[3], nd, nz;
    for (int j = 0; j < nc; ++j) { n[j].x = s.mu[j] * dt; n[j].e = t.E[j] = exp(n[j].x); }
    nd.x = -s.ka * dt;
    nz.x = 0.0;
    nz.e = 1.0;
    if (s.oral) nd.e = t.Ed = exp(nd.x);
    if (s.oral) t.dtEd = dt * t.Ed;
    const double dt2 = dt * dt;
    for (int i = 0; i < nc; ++i) {
      for (int j = i; j < nc; ++j) t.G[i][j] = t.G[j][i] = dt * (i == j ? n[i].e : eddE(n[i], n[j]));
      if (s.oral) {
        const T gd = dt * eddE(n[i], nd);
        t.KG[i] = s.kr[i] * gd;
        t.RGd[i] = s.r[i] * gd;
        t.KK[i] = s.kr[i] * (dt2 * edd3E(n[i], nd, nd));
        for (int j = i; j < nc; ++j) {
          const T h = dt2 * edd3E(n[i], n[j], nd);
          t.RHd[i][j] = s.r[j] * h;
          t.RHd[j][i] = s.r[i] * h;
        }
      }
      if (inf) {
        t.RG0[i] = s.r[i] * (dt * eddE(n[i], nz));
        for (int j = i; j < nc; ++j) {
          const T h = dt2 * edd3E(n[i], n[j], nz);
          t.RH0[i][j] = s.r[j] * h;
          t.RH0[j][i] = s.r[i] * h;
        }
      }
    }
  }

  template <class T> struct EigCache {
    std::vector<EigTab<T> > tab;
    const EigTab<T>& get(const EigSys<T>& s, double dt, bool inf) {
      for (size_t i = 0; i < tab.size(); ++i)
        if (tab[i].dt == dt && tab[i].inf == inf) return tab[i];
      if (tab.capacity() < 32) tab.reserve(32);  // references stay valid: at most 32 distinct dt
      tab.emplace_back();
      eigTab(s, dt, inf, tab.back());
      return tab.back();
    }
  };

  // one interval: amounts (depot cur[0], modes cur[1..]) over dt, with the running central infusion rc
  template <int NC, class T> inline void eigStep(const EigSys<T>& s, const EigTab<T>& t, double rc, T *cur) {
    T nz[NC];
    for (int j = 0; j < NC; ++j) {
      nz[j] = t.E[j] * cur[1 + j];
      if (s.oral) nz[j] += t.KG[j] * cur[0];
      if (t.inf) nz[j] += rc * t.RG0[j];
    }
    if (s.oral) cur[0] = t.Ed * cur[0];
    for (int j = 0; j < NC; ++j) cur[1 + j] = nz[j];
  }

  // forward: stage amounts (depot, modes) before each interval, after the dose; yc: central amounts after
  template <int NC, class T> void eigForwardN(const EigSys<T>& s, EigCache<T>& ch, const std::vector<Rec>& R,
                                              std::vector<T>& w, std::vector<T> *yc) {
    constexpr int S = NC + 1;
    if (yc) yc->assign(R.size(), T(0.0));
    w.resize(R.size() * S);
    T cur[S];
    for (int i = 0; i < S; ++i) cur[i] = 0.0;
    for (size_t k = 0; k < R.size(); ++k) {
      const Rec& rc = R[k];
      if (rc.amt != 0.0) {
        if (s.oral && rc.cmt == 0) cur[0] += rc.amt;
        else for (int j = 0; j < NC; ++j) cur[1 + j] += s.r[j] * rc.amt;
      }
      for (int i = 0; i < S; ++i) w[k * S + i] = cur[i];
      eigStep<NC>(s, ch.get(s, rc.dt, rc.rc != 0.0), rc.rc, cur);
      if (!yc) continue;
      if constexpr (NC < 3) {
        T y = cur[1];
        if (NC > 1) y += cur[2];
        (*yc)[k] = y;
      } else {
        for (int j = 0; j < NC; ++j) (*yc)[k] += s.V[0][j] * cur[1 + j];
      }
    }
  }
  template <class T> void eigForward(const EigSys<T>& s, EigCache<T>& ch, const std::vector<Rec>& R, std::vector<T>& w,
                                    std::vector<T> *yc = nullptr) {
    if (s.nc == 1) eigForwardN<1>(s, ch, R, w, yc);
    else if (s.nc == 2) eigForwardN<2>(s, ch, R, w, yc);
    else eigForwardN<3>(s, ch, R, w, yc);
  }

  // costate arithmetic with a minus: r -= c * o
  template <class T> inline void cmsub(T& r, const T& c, const T& o) { r -= c * o; }
  template <int Q> inline void cmsub(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) { coMsub(r, c, o); }

  // the depot of one interval (amount d before it): bar of ka (bka), costate ud before it
  template <int NC, class T, class C> inline void eigDepot(const EigSys<T>& s, const EigTab<T>& t, const T& d,
                                                           const C *u, C& ud, C& bka) {
    C cs;
    cmsub(bka, ud, T(d * t.dtEd));
    for (int j = 0; j < NC; ++j) {
      cmsub(bka, u[j], T(d * t.KK[j]));
      if (j == 0) cmul(cs, u[0], t.RGd[0]);
      else cmadd(cs, u[j], t.RGd[j]);
    }
    cmadd(bka, cs, d);
    cmul(ud, ud, t.Ed);
    cmadd(ud, cs, s.ka);
  }

  // Abar = V^-T M V^T once, then the bars of the micro constants (A's structure)
  template <int NC, class T, class C> void eigMapBars(const EigSys<T>& s, const C (*M)[3], C (*Ab)[3]) {
    for (int a = 0; a < NC; ++a)
      for (int c = 0; c < NC; ++c) {
        czero(Ab[a][c]);
        for (int i = 0; i < NC; ++i) {
          C inner;
          czero(inner);
          for (int j = 0; j < NC; ++j) cmadd(inner, M[i][j], s.V[c][j]);
          cmadd(Ab[a][c], inner, s.L[i][a]);
        }
      }
  }

  // one record of the sweep: M += u_i (w_j G_ij + ...), the depot, then u -> E u
  template <int NC, class T, class C> inline void eigRecord(const EigSys<T>& s, const EigTab<T>& t, const Rec& rc,
                                                            const T *wk, C *u, C& ud, C (*M)[3], C& bka) {
    const bool inf = rc.rc != 0.0;
    const T kd = s.oral ? T(s.ka * wk[0]) : T(0.0);
    for (int i = 0; i < NC; ++i)
      for (int j = 0; j < NC; ++j) {
        T e = wk[1 + j] * t.G[i][j];
        if (s.oral) e += kd * t.RHd[i][j];
        if (inf) e += rc.rc * t.RH0[i][j];
        cmadd(M[i][j], u[i], e);
      }
    if (s.oral) eigDepot<NC>(s, t, wk[0], u, ud, bka);
    for (int j = 0; j < NC; ++j) cmul(u[j], u[j], t.E[j]);
  }

  // backward sweep: seeds sc (weight on the central amount after each record), sd (depot); micro bars
  template <int NC, class T, class C> void eigReverseN(const EigSys<T>& s, EigCache<T>& ch, const std::vector<Rec>& R,
                                                       const std::vector<T>& w, const std::vector<C>& sc,
                                                       const std::vector<C>& sd, EigBars<C>& b) {
    constexpr int S = NC + 1;
    C u[3], ud, M[3][3], bka, Ab[3][3];
    czero(ud); czero(bka);
    for (int i = 0; i < 3; ++i) { czero(u[i]); for (int j = 0; j < 3; ++j) czero(M[i][j]); }
    for (size_t k = R.size(); k-- > 0;) {
      const Rec& rc = R[k];
      for (int j = 0; j < NC; ++j) {
        if constexpr (NC < 3) cadd(u[j], sc[k]);
        else cmadd(u[j], sc[k], s.V[0][j]);
      }
      cadd(ud, sd[k]);
      eigRecord<NC>(s, ch.get(s, rc.dt, rc.rc != 0.0), rc, &w[k * S], u, ud, M, bka);
    }
    eigMapBars<NC>(s, M, Ab);
    b.ka = bka;
    cneg(b.k10, Ab[0][0]);
    czero(b.k12); czero(b.k21); czero(b.k13); czero(b.k31);
    if (NC > 1) { csub(b.k12, Ab[1][0], Ab[0][0]); csub(b.k21, Ab[0][1], Ab[1][1]); }
    if (NC > 2) { csub(b.k13, Ab[2][0], Ab[0][0]); csub(b.k31, Ab[0][2], Ab[2][2]); }
  }
  template <class T, class C> void eigReverse(const EigSys<T>& s, EigCache<T>& ch, const std::vector<Rec>& R,
                                              const std::vector<T>& w, const std::vector<C>& sc,
                                              const std::vector<C>& sd, EigBars<C>& b) {
    if (s.nc == 1) eigReverseN<1>(s, ch, R, w, sc, sd, b);
    else if (s.nc == 2) eigReverseN<2>(s, ch, R, w, sc, sd, b);
    else eigReverseN<3>(s, ch, R, w, sc, sd, b);
  }

}  // namespace lck
#endif
