#ifndef __LINCMTADJLEAN_H__
#define __LINCMTADJLEAN_H__
// Lean adjoint of the linCmt kernel.  The operator side (Disp, divided differences f, node table
// d f / d x, the stage vectors w of every record = the tape) is built ONCE as J = jet<Q, 1> (Q eta
// tangents; double for a first-order contraction).  The costate of every right-hand side e is then
// a plain double (value seed) or a jet<1, 1> (value seed, lane e = derivative along v_e): the
// operator is read through its projection PJ<J, TC>.  The transposed step reuses the cached
// Prop / f and the tape; nothing is rebuilt per record or per sweep.
#include "linCmtReverse.h"

namespace lck {

  template <class J, class TC> struct PJ;
  template <> struct PJ<double, double> {
    static double get(const double& a, int) { return a; }
  };
  template <int Q> struct PJ<stan::math::jet<Q, 1>, double> {
    static double get(const stan::math::jet<Q, 1>& a, int) { return a.v_; }
  };
  template <int Q> struct PJ<stan::math::jet<Q, 1>, stan::math::jet<1, 1> > {
    static stan::math::jet<1, 1> get(const stan::math::jet<Q, 1>& a, int e) {
      stan::math::jet<1, 1> r;
      r.v_ = a.v_;
      r.g_[0] = a.g_[e];
      return r;
    }
  };

  template <class J> struct LTape {
    const Disp<J> *dp = nullptr;
    std::vector<NodeTab<J> > cache;  // per distinct (dt, infusion): f, node table
    std::vector<int> ent, off;       // per record: cache entry, offset of its stages in w
    std::vector<J> w, yk;            // stage vectors [k * n + i]; amounts after the record [rec * n + i]
  };

  // forward over the records, keeping the stage vectors of every step (the propagator's own work)
  template <class J> void fwdTape(const Disp<J>& dp, const std::vector<Rec>& R, LTape<J>& tp) {
    const int n = dp.mc.oral + dp.mc.ncmt;
    tp.dp = &dp;
    tp.cache.reserve(64);
    tp.ent.resize(R.size());
    tp.off.resize(R.size());
    tp.yk.resize(R.size() * n);
    size_t tot = 0;
    tp.w.resize(R.size() * (size_t)(dp.m + 1) * n);
    J y[MS];
    for (int i = 0; i < n; ++i) y[i] = 0.0;
    for (size_t r = 0; r < R.size(); ++r) {
      const bool inf = R[r].rd != 0.0 || R[r].rc != 0.0;
      int h = -1;
      for (size_t i = 0; i < tp.cache.size(); ++i)
        if (tp.cache[i].t == R[r].dt && tp.cache[i].inf == inf) { h = (int)i; break; }
      if (h < 0) {
        Prop<J> p;
        makeProp(p, dp, inf, R[r].dt);
        tp.cache.emplace_back();
        nodeTab(p, R[r].dt, inf, tp.cache.back());
        tp.cache.back().pr = p;
        h = (int)tp.cache.size() - 1;
      }
      const Prop<J>& p = tp.cache[h].pr;
      tp.ent[r] = h;
      tp.off[r] = (int)tot;
      tot += (size_t)p.m * n;
      recStart(dp, R[r], y);
      J *w = &tp.w[tp.off[r]];
      J a = 1.0;
      for (int i = 0; i < n; ++i) { w[i] = y[i]; y[i] = p.f[0] * y[i]; }
      for (int k = 1; k < p.m; ++k) {
        J *wk = w + k * n;
        for (int i = 0; i < n; ++i) wk[i] = wk[i - n];
        stepA(p, p.x[k - 1], p.st + 4 * (k - 1), R[r].rd, R[r].rc, inf, wk, a);
        for (int i = 0; i < n; ++i) madd(y[i], p.f[k], wk[i]);
      }
      for (int i = 0; i < n; ++i) tp.yk[r * n + i] = y[i];
    }
  }

  // the transposed step: costate yb after the record -> y0b before it, from the tape stages w
  template <class J, class TC> void stepLean(const NodeTab<TC>& nt, bool inf, double rd, double rc,
                                             const J *w, int e, const TC *yb, TC *y0b, RevAcc<TC>& acc) {
    const Prop<TC>& p = nt.pr;
    const int n = p.n, m = p.m, off = inf ? 0 : 1;
    TC wk[MS], a[MS], wb[MS], fb[MS], ab = 0.0;
    a[0] = 1.0;
    for (int k = 1; k < m; ++k) a[k] = inf ? TC(-p.x[k - 1] * a[k - 1]) : a[k - 1];
    for (int k = m - 1; k >= 0; --k) {
      for (int i = 0; i < n; ++i) wk[i] = PJ<J, TC>::get(w[k * n + i], e);
      if (k < m - 1) stepAT(p, p.x[k], p.st + 4 * k, rd, rc, inf, wk, a[k], wb, ab, acc, acc.x[k + off]);
      TC s = yb[0] * wk[0];
      for (int i = 1; i < n; ++i) madd(s, yb[i], wk[i]);
      fb[k] = s;
      for (int i = 0; i < n; ++i) wb[i] = (k < m - 1 ? TC(wb[i]) : TC(0.0)) + p.f[k] * yb[i];
    }
    fNodeBars(p, fb, nt, acc);
    for (int i = 0; i < n; ++i) y0b[i] = wb[i];
  }

  // one right-hand side e: project the operator, then sweep the records backwards
  template <class J, class TC> void revLean(const LTape<J>& tp, const std::vector<Rec>& R, int e,
                                            const Amts<TC>& seeds, RevAcc<TC>& acc) {
    const Disp<J>& dj = *tp.dp;
    const int n = dj.mc.oral + dj.mc.ncmt;
    Disp<TC> dpe;
    dpe.m = dj.m;
    dpe.mc.ncmt = dj.mc.ncmt;
    dpe.mc.oral = dj.mc.oral;
#define LCP(f) dpe.mc.f = PJ<J, TC>::get(dj.mc.f, e)
    LCP(ka); LCP(k10); LCP(k12); LCP(k21); LCP(k13); LCP(k31); LCP(kout);
#undef LCP
    for (int i = 0; i <= dj.m; ++i) dpe.xs[i] = PJ<J, TC>::get(dj.xs[i], e);
    for (int i = 0; i < 4 * (dj.m + 1); ++i) dpe.sts[i] = PJ<J, TC>::get(dj.sts[i], e);
    std::vector<NodeTab<TC> > pe(tp.cache.size());
    for (size_t c = 0; c < pe.size(); ++c) {
      const NodeTab<J>& s = tp.cache[c];
      NodeTab<TC>& d = pe[c];
      d.t = s.t;
      d.inf = s.inf;
      Prop<TC>& p = d.pr;
      p.mc = &dpe.mc; p.c = dpe.mc.oral; p.n = n;
      p.x = dpe.xs + (s.inf ? 0 : 1);
      p.ix = nullptr;
      p.st = dpe.sts + (s.inf ? 0 : 4);
      p.m = s.pr.m;
      for (int k = 0; k < p.m; ++k) p.f[k] = PJ<J, TC>::get(s.pr.f[k], e);
      for (int i = s.inf ? 1 : 0; i < p.m; ++i)
        for (int k = i; k < p.m; ++k) d.d[i][k] = PJ<J, TC>::get(s.d[i][k], e);
    }
    TC cb[MS], g[MS], db[MS];
    for (int i = 0; i < n; ++i) cb[i] = 0.0;
    for (size_t r = R.size(); r-- > 0;) {
      for (int i = 0; i < n; ++i) g[i] = seeds[r][i] + cb[i];
      const bool inf = R[r].rd != 0.0 || R[r].rc != 0.0;
      stepLean(pe[tp.ent[r]], inf, R[r].rd, R[r].rc, &tp.w[tp.off[r]], e, g, cb, acc);
      if (R[r].ss != 0) recStartVjp(dpe, R[r], g, cb, db, acc);
    }
  }

  // ---- ONE sweep for all q + 1 right-hand sides (FOCEi): costate Co<Q> -------------------------
  // v[0]: value seed fbar; v[e + 1] (e < Q): value seed of eta e; t[e]: its derivative along v_e.
  // Every product is costate x operator (J = jet<Q, 1>): lane e of the operator pairs with t[e].
  template <int Q> struct Co { double v[Q + 1], t[Q]; };
  template <int Q> inline void coZero(Co<Q>& r) { for (int e = 0; e <= Q; ++e) r.v[e] = 0.0; for (int e = 0; e < Q; ++e) r.t[e] = 0.0; }
  template <int Q> inline void coMul(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) {
    for (int e = 0; e < Q; ++e) r.t[e] = c.v[e + 1] * o.g_[e] + c.t[e] * o.v_;
    for (int e = 0; e <= Q; ++e) r.v[e] = c.v[e] * o.v_;
  }
  template <int Q> inline void coMadd(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) {
    for (int e = 0; e < Q; ++e) r.t[e] += c.v[e + 1] * o.g_[e] + c.t[e] * o.v_;
    for (int e = 0; e <= Q; ++e) r.v[e] += c.v[e] * o.v_;
  }
  template <int Q> inline void coMsub(Co<Q>& r, const Co<Q>& c, const stan::math::jet<Q, 1>& o) {
    for (int e = 0; e < Q; ++e) r.t[e] -= c.v[e + 1] * o.g_[e] + c.t[e] * o.v_;
    for (int e = 0; e <= Q; ++e) r.v[e] -= c.v[e] * o.v_;
  }
  template <int Q> inline void coAdd(Co<Q>& r, const Co<Q>& a) { for (int e = 0; e <= Q; ++e) r.v[e] += a.v[e]; for (int e = 0; e < Q; ++e) r.t[e] += a.t[e]; }
  template <int Q> inline void coSub(Co<Q>& r, const Co<Q>& a, const Co<Q>& b) {
    for (int e = 0; e <= Q; ++e) r.v[e] = a.v[e] - b.v[e];
    for (int e = 0; e < Q; ++e) r.t[e] = a.t[e] - b.t[e];
  }
  template <int Q> inline void coMaddD(Co<Q>& r, const Co<Q>& a, double s) { for (int e = 0; e <= Q; ++e) r.v[e] += s * a.v[e]; for (int e = 0; e < Q; ++e) r.t[e] += s * a.t[e]; }

  template <int Q> struct CoAcc {
    Co<Q> ka, k10, k12, k21, k13, k31, kout, rd, rc, x[MS];
    void clear() {
      coZero(ka); coZero(k10); coZero(k12); coZero(k21); coZero(k13); coZero(k31); coZero(kout); coZero(rd); coZero(rc);
      for (int i = 0; i < MS; ++i) coZero(x[i]);
    }
    Co<Q>& kin(int q) { return q == 1 ? k12 : k13; }
    Co<Q>& kou(int q) { return q == 1 ? k21 : k31; }
  };

  template <int Q> void stepCo(const LTape<stan::math::jet<Q, 1> >& tp, int ent, bool inf, double rd, double rc,
                              const stan::math::jet<Q, 1> *w, const Co<Q> *yb, Co<Q> *y0b, CoAcc<Q>& acc) {
    using J = stan::math::jet<Q, 1>;
    const NodeTab<J>& nt = tp.cache[ent];
    const Prop<J>& p = nt.pr;
    const Micro<J>& m = *p.mc;
    const int n = p.n, mm = p.m, c = p.c, off = inf ? 0 : 1;
    Co<Q> wb[MS], fb[MS], ab;
    J a[MS];
    coZero(ab);
    a[0] = 1.0;
    for (int k = 1; k < mm; ++k) a[k] = inf ? J(-p.x[k - 1] * a[k - 1]) : a[k - 1];
    for (int k = mm - 1; k >= 0; --k) {
      const J *wk = w + k * n;
      if (k < mm - 1) {
        const J *st = p.st + 4 * k;
        const Co<Q> bc = wb[c];
        Co<Q> nc, b0, d, t;
        coMul(nc, bc, st[0]);
        coZero(b0);
        coMsub(acc.kout, bc, wk[c]);
        coMsub(acc.x[k + off], bc, wk[c]);
        if (m.oral) {
          b0 = wb[0];
          coSub(d, bc, b0);
          coMadd(acc.ka, d, wk[0]);
          coMsub(acc.x[k + off], b0, wk[0]);
          coMul(t, b0, st[1]);
          coMadd(t, bc, m.ka);
          wb[0] = t;
        }
        for (int q = 1; q < m.ncmt; ++q) {
          const Co<Q> bq = wb[c + q];
          coSub(d, bc, bq);
          coMadd(acc.kou(q), d, wk[c + q]);
          coMadd(acc.kin(q), bq, wk[c]);
          coMsub(acc.x[k + off], bq, wk[c + q]);
          coMadd(nc, bq, q == 1 ? m.k12 : m.k13);
          coMul(t, bc, q == 1 ? m.k21 : m.k31);
          coMsub(t, bq, st[1 + q]);
          wb[c + q] = t;
        }
        wb[c] = nc;
        if (inf) {
          coMsub(acc.x[k + off], ab, a[k]);
          coMadd(acc.rd, b0, a[k]);
          coMadd(acc.rc, bc, a[k]);
          coMul(t, ab, p.x[k]);
          for (int e = 0; e <= Q; ++e) ab.v[e] = -t.v[e];
          for (int e = 0; e < Q; ++e) ab.t[e] = -t.t[e];
          coMaddD(ab, bc, rc);
          coMaddD(ab, b0, rd);
        }
      }
      coZero(fb[k]);
      for (int i = 0; i < n; ++i) coMadd(fb[k], yb[i], wk[i]);
      for (int i = 0; i < n; ++i) {
        if (k == mm - 1) coZero(wb[i]);
        coMadd(wb[i], yb[i], p.f[k]);
      }
    }
    for (int k = 0; k < mm; ++k)
      for (int i = nt.inf ? 1 : 0; i < mm; ++i)
        if (k >= i) coMadd(acc.x[i + (nt.inf ? 0 : 1)], fb[k], nt.d[i][k]);
    for (int i = 0; i < n; ++i) y0b[i] = wb[i];
  }

  template <int Q> void revCo(const LTape<stan::math::jet<Q, 1> >& tp, const std::vector<Rec>& R,
                              const std::vector<Co<Q> >& seeds, CoAcc<Q>& acc) {
    const int n = tp.dp->mc.oral + tp.dp->mc.ncmt;
    Co<Q> cb[MS], g[MS];
    for (int i = 0; i < n; ++i) coZero(cb[i]);
    for (size_t r = R.size(); r-- > 0;) {
      for (int i = 0; i < n; ++i) { g[i] = seeds[r * n + i]; coAdd(g[i], cb[i]); }
      const bool inf = R[r].rd != 0.0 || R[r].rc != 0.0;
      stepCo<Q>(tp, tp.ent[r], inf, R[r].rd, R[r].rc, &tp.w[tp.off[r]], g, cb, acc);
    }
  }

}  // namespace lck
#endif
