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
  template <class T> inline T edd2(const T& a, const T& b) {  // exp[a, b]
    using std::exp;
    const bool f = val(a) >= val(b);
    return exp(f ? a : b) * eigPhi(f ? T(a - b) : T(b - a));
  }
  template <class T> inline T edd3(const T& x, const T& y, const T& z) {  // exp[x, y, z]
    using std::exp;
    T a = x, b = y, c = z;
    if (val(a) > val(b)) { T t = a; a = b; b = t; }
    if (val(b) > val(c)) { T t = b; b = c; c = t; }
    if (val(a) > val(b)) { T t = a; a = b; b = t; }
    const T s = c - a;
    if (val(s) >= 0.1) return (edd2(b, c) - edd2(a, b)) / s;
    const T be = b - a;
    T h = 1.0, sum = 0.5, bp = 1.0;
    double fac = 0.5;
    for (int n = 1; n <= 11; ++n) {  // s < 0.1: the terms fall by more than 10 / (n + 2) each
      bp = bp * be;
      h = s * h + bp;
      fac /= double(n + 2);
      sum += fac * h;
    }
    return exp(a) * sum;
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

  template <class T> struct EigSys {
    int nc = 0, oral = 0;
    T mu[3], V[3][3], L[3][3], r[3], ka;  // V[i][j]: component i of mode j; L = V^-1 (row j)
    Micro<T> mc;
  };
  template <class T> struct EigTab {
    double dt = 0;
    bool inf = false;
    T E[3], G[3][3], Gd[3], Hd[3][3], Kd[3], Ed, G0[3], H0[3][3];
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
    }
  }

  template <class T> void eigTab(const EigSys<T>& s, double dt, bool inf, EigTab<T>& t) {
    using std::exp;
    t.dt = dt;
    t.inf = inf;
    T x[3];
    for (int j = 0; j < s.nc; ++j) { x[j] = s.mu[j] * dt; t.E[j] = exp(x[j]); }
    const T xd = -s.ka * dt, z = T(0.0);
    if (s.oral) t.Ed = exp(xd);
    for (int i = 0; i < s.nc; ++i) {
      for (int j = i; j < s.nc; ++j) t.G[i][j] = t.G[j][i] = dt * edd2(x[i], x[j]);
      if (s.oral) {
        t.Gd[i] = dt * edd2(x[i], xd);
        t.Kd[i] = dt * dt * edd3(x[i], xd, xd);
        for (int j = i; j < s.nc; ++j) t.Hd[i][j] = t.Hd[j][i] = dt * dt * edd3(x[i], x[j], xd);
      }
      if (inf) {
        t.G0[i] = dt * edd2(x[i], z);
        for (int j = i; j < s.nc; ++j) t.H0[i][j] = t.H0[j][i] = dt * dt * edd3(x[i], x[j], z);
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
  template <class T> void eigStep(const EigSys<T>& s, const EigTab<T>& t, double rc, T *cur) {
    T nz[3];
    for (int j = 0; j < s.nc; ++j) {
      nz[j] = t.E[j] * cur[1 + j];
      if (s.oral) nz[j] += s.ka * s.r[j] * t.Gd[j] * cur[0];
      if (t.inf) nz[j] += rc * s.r[j] * t.G0[j];
    }
    if (s.oral) cur[0] = t.Ed * cur[0];
    for (int j = 0; j < s.nc; ++j) cur[1 + j] = nz[j];
  }

  // forward: stage amounts (depot, modes) before each interval, after the dose; yc: central amounts after
  template <class T> void eigForward(const EigSys<T>& s, EigCache<T>& ch, const std::vector<Rec>& R, std::vector<T>& w,
                                    std::vector<T> *yc = nullptr) {
    const int nc = s.nc, S = 4;
    if (yc) yc->assign(R.size(), T(0.0));
    w.assign(R.size() * S, T(0.0));
    T cur[S];
    for (int i = 0; i < S; ++i) cur[i] = 0.0;
    for (size_t k = 0; k < R.size(); ++k) {
      const Rec& rc = R[k];
      if (rc.amt != 0.0) {
        if (s.oral && rc.cmt == 0) cur[0] += rc.amt;
        else for (int j = 0; j < nc; ++j) cur[1 + j] += s.r[j] * rc.amt;
      }
      for (int i = 0; i < S; ++i) w[k * S + i] = cur[i];
      eigStep(s, ch.get(s, rc.dt, rc.rc != 0.0), rc.rc, cur);
      if (yc) for (int j = 0; j < nc; ++j) (*yc)[k] += s.V[0][j] * cur[1 + j];
    }
  }

  // the depot of one interval (amount d before it): bars of its rate and coupling, costate ud before it
  template <class T, class C> void eigDepot(const EigSys<T>& s, const EigTab<T>& t, const T& d, double dt, const C *u,
                                            C& ud, C& bxd, C& bcp) {
    C drv, cs, tmp;
    czero(drv); czero(cs);
    const T kd = s.ka * d;
    cmadd(drv, ud, T(d * dt * t.Ed));
    for (int j = 0; j < s.nc; ++j) {
      cmadd(drv, u[j], T(s.r[j] * kd * t.Kd[j]));
      cmadd(bcp, u[j], T(s.r[j] * d * t.Gd[j]));
      cmadd(cs, u[j], T(s.r[j] * t.Gd[j]));
    }
    cadd(bxd, drv);
    cmul(tmp, ud, t.Ed);
    cmadd(tmp, cs, s.ka);
    ud = tmp;
  }

  // Abar = V^-T M V^T once, then the bars of the micro constants (A's structure)
  template <class T, class C> void eigMapBars(const EigSys<T>& s, const C (*M)[3], C (*Ab)[3]) {
    const int nc = s.nc;
    for (int a = 0; a < nc; ++a)
      for (int c = 0; c < nc; ++c) {
        czero(Ab[a][c]);
        for (int i = 0; i < nc; ++i) {
          C inner;
          czero(inner);
          for (int j = 0; j < nc; ++j) cmadd(inner, M[i][j], s.V[c][j]);
          cmadd(Ab[a][c], inner, s.L[i][a]);
        }
      }
  }

  // backward sweep: seeds sc (weight on the central amount after each record), sd (depot); micro bars
  template <class T, class C> void eigReverse(const EigSys<T>& s, EigCache<T>& ch, const std::vector<Rec>& R,
                                              const std::vector<T>& w, const std::vector<C>& sc,
                                              const std::vector<C>& sd, EigBars<C>& b) {
    const int nc = s.nc, S = 4;
    C u[3], ud, M[3][3], bxd, bcp, Ab[3][3], tmp;
    czero(ud); czero(bxd); czero(bcp);
    for (int i = 0; i < 3; ++i) { czero(u[i]); for (int j = 0; j < 3; ++j) czero(M[i][j]); }
    for (size_t k = R.size(); k-- > 0;) {
      const Rec& rc = R[k];
      const bool inf = rc.rc != 0.0;
      const EigTab<T>& t = ch.get(s, rc.dt, inf);
      const T *wk = &w[k * S];
      for (int j = 0; j < nc; ++j) cmadd(u[j], sc[k], s.V[0][j]);
      cadd(ud, sd[k]);
      const T kd = s.oral ? T(s.ka * wk[0]) : T(0.0);
      for (int i = 0; i < nc; ++i)
        for (int j = 0; j < nc; ++j) {
          T e = wk[1 + j] * t.G[i][j];
          if (s.oral) e += kd * s.r[j] * t.Hd[i][j];
          if (inf) e += rc.rc * s.r[j] * t.H0[i][j];
          cmadd(M[i][j], u[i], e);
        }
      if (s.oral) eigDepot(s, t, wk[0], rc.dt, u, ud, bxd, bcp);
      for (int j = 0; j < nc; ++j) { cmul(tmp, u[j], t.E[j]); u[j] = tmp; }
    }
    eigMapBars(s, M, Ab);
    csub(b.ka, bcp, bxd);
    cneg(b.k10, Ab[0][0]);
    czero(b.k12); czero(b.k21); czero(b.k13); czero(b.k31);
    if (nc > 1) { csub(b.k12, Ab[1][0], Ab[0][0]); csub(b.k21, Ab[0][1], Ab[1][1]); }
    if (nc > 2) { csub(b.k13, Ab[2][0], Ab[0][0]); csub(b.k31, Ab[0][2], Ab[2][2]); }
  }

}  // namespace lck
#endif
