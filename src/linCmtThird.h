#ifndef __LINCMTTHIRD_H__
#define __LINCMTTHIRD_H__
// Weighted sums of the concentration of one subject, S_l = sum_o w[l][o] C(o), with every derivative in the slots up to
// the third order, from one forward run over the tape rows.
//   C(o) = 1/v sum_i alpha_i z_i(o),   z_i' = -lambda_i z_i + ka d + rc,   d' = -ka d + rd,
// alpha_i the share of mode i of a central dose.  z_i depends on the slots through lambda_i and ka only, so a row
// carries the Taylor coefficients of z_i in (lambda_i, ka), at most 10 numbers per mode, and an observation adds them
// to the sums of its weights.  The slots enter once per subject: v, alpha_i and lambda_i to the third order.
// The dosing records are the events and steps of the adjoint (DoseSeq, linCmtAdjDose.h).  An event that changes the
// disposition amounts in another ratio than a central dose does (a dose into a peripheral compartment; a replace,
// multiply or compartment off of one of several) mixes the modes: z_i then depends on every slot, and ThirdMix runs
// the subject with the amounts themselves as series in the slots.
#include "linCmtAdj.h"
#include "linCmtAdjApi.h"
#include "linCmtAdjDose.h"
#include <algorithm>
#include <cmath>

namespace lck {
  // value and derivatives to the third order in N slots: 1, N, N(N+1)/2, N(N+1)(N+2)/6 numbers (i >= j >= k)
  struct Ser3 {
    enum { MAX = 120 };
    double v[MAX];
  };
  struct Ser3Alg {
    int N, n2, n3, len;
    explicit Ser3Alg(int n) : N(n), n2(1 + n), n3(n2 + n * (n + 1) / 2), len(n3 + n * (n + 1) * (n + 2) / 6) {}
    static int tri(int i, int j) { return i * (i + 1) / 2 + j; }
    void constant(Ser3& r, double x) const { std::fill(r.v, r.v + len, 0.0); r.v[0] = x; }
    void slot(Ser3& r, double x, int lane) const { constant(r, x); if (lane >= 0) r.v[1 + lane] = 1.0; }
    void axpy(Ser3& r, double a, const Ser3& x) const { for (int i = 0; i < len; ++i) r.v[i] += a * x.v[i]; }
    void mul(Ser3& out, const Ser3& a, const Ser3& b) const {
      const double *a1 = a.v + 1, *b1 = b.v + 1, *a2 = a.v + n2, *b2 = b.v + n2, a0 = a.v[0], b0 = b.v[0];
      Ser3 r;
      r.v[0] = a0 * b0;
      for (int i = 1; i < len; ++i) r.v[i] = a0 * b.v[i] + b0 * a.v[i];
      double *h = r.v + n2, *t = r.v + n3;
      for (int i = 0; i < N; ++i) for (int j = 0; j <= i; ++j) {
        const double aij = a2[tri(i, j)], bij = b2[tri(i, j)];
        *h++ += a1[i] * b1[j] + a1[j] * b1[i];
        for (int k = 0; k <= j; ++k)
          *t++ += a1[k] * bij + b1[k] * aij + a1[i] * b2[tri(j, k)] + b1[i] * a2[tri(j, k)] +
            a1[j] * b2[tri(i, k)] + b1[j] * a2[tri(i, k)];
      }
      std::copy(r.v, r.v + len, out.v);
    }
    // 1 / x, from two Newton steps (each doubles the number of right orders)
    void inv(Ser3& out, const Ser3& x) const {
      Ser3 r, q;
      constant(r, 1.0 / x.v[0]);
      for (int it = 0; it < 2; ++it) {
        mul(q, x, r);
        for (int i = 0; i < len; ++i) q.v[i] = -q.v[i];
        q.v[0] += 2.0;
        mul(r, r, q);
      }
      std::copy(r.v, r.v + len, out.v);
    }
  };

  // one distinct (dt, rates): Taylor coefficients [a][b] of dlambda^a dka^b, total order <= 3
  struct ThirdRow {
    double dt, rd, rc;
    double el[3][4], ed[4], dd[4];         // e^(-lambda dt), e^(-ka dt), the depot rate's amount
    double w[3][4][4], z1[3][4][4];        // depot amount -> mode i; the rates -> mode i
  };

  // do the events of q mix the modes?
  inline bool thirdMixes(const DoseSeq& q, const AdjIn& in) {
    const int c = in.oral, end = in.oral + in.ncmt;
    for (const DoseEv& e : q.ev) {
      if (e.d != 0.0 && e.cmt > c) return true;
      for (int j = c + 1; j < end; ++j) if (e.drop[j] != e.drop[c]) return true;
    }
    for (const DoseSeg& a : q.seg) if (a.off) return true;
    for (const DoseSeg& a : q.seg) if (a.ss >= 0 && (*in.rec)[a.ss].ss == 1 && (*in.rec)[a.ss].cmt > c) return true;
    return false;
  }

  // the events, steady states and steps of q in order; obs(o) after the step of every observation o
  template <class Run, class Obs> void thirdWalk(Run& r, const DoseSeq& q, const std::vector<Rec>& rec,
                                                 const std::vector<int>& at, Obs obs) {
    const size_t nObs = at.size();
    size_t o = 0;
    while (o < nObs && at[o] < 0) ++o;     // nothing dosed yet
    for (size_t k = 0; k < q.seg.size() && o < nObs; ++k) {
      const DoseSeg& a = q.seg[k];
      for (int e = a.e0; e < a.e1; ++e) r.jump(q.ev[e]);
      if (a.ss >= 0) r.steadyAt(rec[a.ss]);
      const double *b = q.rate(a.b);
      if (a.dt != 0.0) r.step(a.dt, b[0], b[1], a.off);
      for (; o < nObs && at[o] == (int)k; ++o) obs(o);
    }
  }

  class ThirdRun {
    friend class ThirdMix;
    template <class Run, class Obs> friend void thirdWalk(Run&, const DoseSeq&, const std::vector<Rec>&,
                                                          const std::vector<int>&, Obs);
    const AdjIn& in;
    const int n, nb;                       // modes; orders of ka in use (1 without a ka slot)
    double lam[3], ka;
    std::vector<ThirdRow>& rows;
    double z[3][4][4], d[4];

    // t[a][b]: the divided difference of nu -> e^(nu dt) at a times x and b times y, a + b <= 5
    static void grid(double x, double y, double dt, double (*t)[6]) {
      const double ex = std::exp(x * dt), ey = std::exp(y * dt), del = y - x;
      double f = 1.0;
      t[0][0] = 0.0;
      for (int a = 1; a < 6; ++a) {
        t[a][0] = ex * f; t[0][a] = ey * f;
        f *= dt / a;
      }
      if (std::fabs(del * dt) >= 1.0) {
        for (int s = 2; s < 6; ++s) for (int a = 1; a < s; ++a) t[a][s - a] = (t[a - 1][s - a] - t[a][s - a - 1]) / del;
        return;
      }
      for (int a = 1; a < 5; ++a) t[a][5 - a] = near(ex, del * dt, dt, 5, 5 - a);
      for (int s = 4; s > 1; --s) for (int a = 1; a < s; ++a) t[a][s - a] = t[a - 1][s - a + 1] - del * t[a][s - a + 1];
    }
    // k nodes, m of them u / dt above the others: dt^(k-1) e^x sum_p C(p + m - 1, p) u^p / (p + k - 1)!
    static double near(double ex, double u, double dt, int k, int m) {
      double v = 0.0, term = ex;
      for (int j = 1; j < k; ++j) term *= dt / j;
      for (int p = 0; p < 24; ++p) {
        v += term;
        term *= u * (p + m) / ((p + 1.0) * (p + k));
        if (std::fabs(term) <= 1e-17 * std::fabs(v)) break;
      }
      return v;
    }
    static double sign(int k) { return k % 2 ? -1.0 : 1.0; }
    void rowDepot(ThirdRow& r, int i) const {
      double t[6][6];
      grid(-lam[i], -ka, r.dt, t);
      for (int a = 0; a < 4; ++a) for (int b = 0; b < nb && a + b < 4; ++b)
        // ka times the difference: its own derivative moves an order of ka
        r.w[i][a][b] = sign(a + b) * (ka * t[a + 1][b + 1] - (b > 0 ? t[a + 1][b] : 0.0));
    }
    // a rate into the central compartment: E = int e^(-lambda u) du; one into the depot: E less the difference at
    // (lambda, ka)
    void rowRates(ThirdRow& r, int i) const {
      double t[6][6];
      grid(-lam[i], 0.0, r.dt, t);
      for (int a = 0; a < 4; ++a) r.z1[i][a][0] = sign(a) * (r.rc + r.rd) * t[a + 1][1];
      if (r.rd == 0.0) return;
      grid(-lam[i], -ka, r.dt, t);
      for (int a = 0; a < 4; ++a) for (int b = 0; b < nb && a + b < 4; ++b)
        r.z1[i][a][b] -= r.rd * sign(a + b) * t[a + 1][b + 1];
    }
    void rowDepotOwn(ThirdRow& r) const {
      double t[6][6];
      r.ed[0] = std::exp(-ka * r.dt);
      for (int b = 1; b < nb; ++b) r.ed[b] = r.ed[b - 1] * -r.dt / b;
      if (r.rd == 0.0) return;
      grid(-ka, 0.0, r.dt, t);
      for (int b = 0; b < nb; ++b) r.dd[b] = sign(b) * r.rd * t[b + 1][1];
    }
    const ThirdRow& row(double dt, double rd, double rc) {
      for (const ThirdRow& r : rows) if (r.dt == dt && r.rd == rd && r.rc == rc) return r;
      rows.push_back(ThirdRow());
      ThirdRow& r = rows.back();
      r.dt = dt; r.rd = rd; r.rc = rc;
      for (int i = 0; i < n; ++i) {
        r.el[i][0] = std::exp(-lam[i] * dt);
        for (int a = 1; a < 4; ++a) r.el[i][a] = r.el[i][a - 1] * -dt / a;
        if (in.oral) rowDepot(r, i);
        if (rd != 0.0 || rc != 0.0) rowRates(r, i);
      }
      if (in.oral) rowDepotOwn(r);
      return r;
    }
    // x = e o x in one of the rates, the highest order first
    static void shift(const double *e, double *x, int step, int k) {
      for (int a = k; a-- > 0;) {
        double s = 0.0;
        for (int l = 0; l <= a; ++l) s += e[a - l] * x[l * step];
        x[a * step] = s;
      }
    }
    void feed(const double (*w)[4], int i) {
      for (int a = 0; a < 4; ++a) for (int b = 0; b < nb && a + b < 4; ++b)
        for (int l = 0; l <= b; ++l) z[i][a][b] += w[a][b - l] * d[l];
    }
    void advance(const ThirdRow& r) {
      for (int i = 0; i < n; ++i) {
        for (int b = 0; b < nb; ++b) shift(r.el[i], &z[i][0][b], 4, 4 - b);
        if (in.oral) feed(r.w[i], i);
        if (r.rd == 0.0 && r.rc == 0.0) continue;
        for (int a = 0; a < 4; ++a) for (int b = 0; b < nb; ++b) z[i][a][b] += r.z1[i][a][b];
      }
      if (!in.oral) return;
      shift(r.ed, d, 1, nb);
      for (int b = 0; b < nb; ++b) d[b] += r.dd[b];
    }
    void step(double dt, double rd, double rc, int) { advance(row(dt, rd, rc)); }  // never one turned off: it mixes
    void dose(int cmt, double amt) {
      if (in.oral && cmt == 0) d[0] += amt;
      else for (int i = 0; i < n; ++i) z[i][0][0] += amt;
    }
    // x+ = (1 - drop) x- + d e_cmt, with one share for all disposition amounts
    void jump(const DoseEv& e) {
      if (e.drops) {
        for (int j = 0; j < n * 16; ++j) (&z[0][0][0])[j] *= 1.0 - e.drop[in.oral];
        for (int b = 0; in.oral && b < 4; ++b) d[b] *= 1.0 - e.drop[0];
      }
      if (e.d != 0.0) dose(e.cmt, e.d);
    }
    void clear() { std::fill(&z[0][0][0], &z[0][0][0] + 48, 0.0); std::fill(d, d + 4, 0.0); }
    // x = x / (1 - e), e the coefficients of e^(-x0) over a cycle
    static void cycle(const double *e, double x0, double *x, int step, int k) {
      const double p = -1.0 / std::expm1(-x0);
      for (int a = 0; a < k; ++a) {
        double s = x[a * step];
        for (int l = 0; l < a; ++l) s += e[a - l] * x[l * step];
        x[a * step] = s * p;
      }
    }
    // the fixed point of a cycle that ends in the present state when it starts from nothing
    void fixedPoint(double tau) {
      const ThirdRow& r = row(tau, 0.0, 0.0);
      if (in.oral) cycle(r.ed, ka * tau, d, 1, nb);
      for (int i = 0; i < n; ++i) {
        if (in.oral) feed(r.w[i], i);
        for (int b = 0; b < nb; ++b) cycle(r.el[i], lam[i] * tau, &z[i][0][b], 4, 4 - b);
      }
    }
    // an infinite infusion: d = rd / ka, z = (rc + rd) / lambda
    void plateau(const Rec& k) {
      for (int b = 0; in.oral && b < nb; ++b) d[b] = sign(b) * k.rd / std::pow(ka, b + 1);
      for (int i = 0; i < n; ++i) for (int a = 0; a < 4; ++a)
        z[i][a][0] = sign(a) * (k.rc + k.rd) / std::pow(lam[i], a + 1);
    }
    void steady(const Rec& k) {
      clear();
      if (k.ss == 3) { plateau(k); return; }
      if (k.ss == 1) {
        dose(k.cmt, k.amt);
        fixedPoint(k.tau);
        return;
      }
      // tinf = nr tau + rest, as ssInfusion(): the nr that always overlap are an infinite infusion, the rest repeats
      const double nr = k.tau > 0.0 && k.tinf > k.tau ? std::floor(k.tinf / k.tau) : 0.0, rest = k.tinf - nr * k.tau;
      advance(row(rest, k.rd, k.rc));
      if (k.tau > rest) advance(row(k.tau - rest, 0.0, 0.0));
      fixedPoint(k.tau);
      if (nr > 0.0) addPlateau(k, nr);
    }
    void addPlateau(const Rec& k, double nr) {
      double z0[48], d0[4];
      std::copy(&z[0][0][0], &z[0][0][0] + 48, z0); std::copy(d, d + 4, d0);
      Rec all = k;
      all.rd *= nr; all.rc *= nr;
      clear();
      plateau(all);
      for (int j = 0; j < 48; ++j) (&z[0][0][0])[j] += z0[j];
      for (int b = 0; b < 4; ++b) d[b] += d0[b];
    }
    // a steady state found while central is off: nothing but the depot
    void emptyHeld(const Rec& k) {
      if (k.off == OFF_SS) std::fill(&z[0][0][0], &z[0][0][0] + 48, 0.0);
    }
    // a carried steady state (rxode2 ss = 2) is added to the amounts
    void steadyAt(const Rec& k) {
      double z0[48], d0[4];
      std::copy(&z[0][0][0], &z[0][0][0] + 48, z0); std::copy(d, d + 4, d0);
      steady(k);
      emptyHeld(k);
      if (!k.carry) return;
      for (int j = 0; j < 48; ++j) (&z[0][0][0])[j] += z0[j];
      for (int b = 0; b < 4; ++b) d[b] += d0[b];
    }

  public:
    ThirdRun(const AdjIn& i, const double *l, double k, bool kaSlot, std::vector<ThirdRow>& r)
      : in(i), n(i.ncmt), nb(kaSlot ? 4 : 1), ka(k), rows(r) {
      std::copy(l, l + n, lam);
      rows.clear();
      clear();
    }
    // M[(l * n + i) * 16 + a * 4 + b] = sum_o w[l][o] z_i(o), coefficient (a, b)
    void run(const DoseSeq& q, const std::vector<int>& at, const double *w, int nW, double *M) {
      const size_t nObs = at.size();
      thirdWalk(*this, q, *in.rec, at, [&](size_t o) { add(w + o, nObs, nW, M); });
    }

  private:
    void add(const double *w, size_t step, int nW, double *M) const {
      const double *zz = &z[0][0][0];
      for (int l = 0; l < nW; ++l, M += n * 16) {
        const double u = w[l * step];
        for (int j = 0; j < n * 16; ++j) M[j] += u * zz[j];
      }
    }
  };

  // the slots of a subject: 1/v alpha_i dlambda_i^a dka^b to the third order
  class ThirdMap {
    friend class ThirdMix;
    const AdjIn& in;
    Ser3Alg g;
    int laneOf[7], n;
    Ser3 s[7], k10, k12, k21, k13, k31, lam[3], vi;

    void micro() {
      Ser3 q;
      g.inv(vi, s[1]);
      g.mul(k10, s[0], vi);
      if (n > 1) { g.mul(k12, s[2], vi); g.inv(q, s[3]); g.mul(k21, s[2], q); }
      if (n > 2) { g.mul(k13, s[4], vi); g.inv(q, s[5]); g.mul(k31, s[4], q); }
    }
    // the characteristic polynomial x^n - c[0] x^(n-1) + c[1] x^(n-2) - ...
    void charPoly(Ser3 *c) const {
      Ser3 q, u;
      c[0] = k10;
      if (n > 1) { g.axpy(c[0], 1.0, k12); g.axpy(c[0], 1.0, k21); g.mul(c[1], k10, k21); }
      if (n < 3) return;
      g.mul(c[2], c[1], k31);
      g.mul(q, c[0], k31); g.axpy(c[1], 1.0, q);
      g.mul(q, k13, k21); g.axpy(c[1], 1.0, q);
      u = k13; g.axpy(u, 1.0, k31);
      g.axpy(c[0], 1.0, u);
    }
    // lambda_i by Newton from its value l0
    void root(const Ser3 *c, double l0, Ser3& x) const {
      g.constant(x, l0);
      for (int it = 0; it < 2; ++it) {
        Ser3 p, dp, q;
        g.constant(p, 1.0); g.constant(dp, 0.0);
        for (int k = 0; k < n; ++k) {
          g.mul(q, dp, x); g.axpy(q, 1.0, p); dp = q;
          g.mul(q, p, x); g.axpy(q, k % 2 ? 1.0 : -1.0, c[k]); p = q;
        }
        g.inv(q, dp);
        g.mul(p, p, q);
        g.axpy(x, -1.0, p);
        x.v[0] = l0;                       // the value is the eigenvalue already
      }
    }
    // alpha_i = prod_c (k_c - lambda_i) / prod_j (lambda_j - lambda_i); per >= 0: the same of a dose into that
    // peripheral compartment, k_per in the place of its factor
    void share(int i, Ser3& r, int per = -1) const {
      const Ser3 *kp[2] = {&k21, &k31};
      Ser3 den, q;
      g.constant(r, 1.0); g.constant(den, 1.0);
      for (int j = 0; j < n - 1; ++j) {
        q = *kp[j];
        if (j != per) g.axpy(q, -1.0, lam[i]);
        g.mul(r, r, q);
        q = lam[j < i ? j : j + 1]; g.axpy(q, -1.0, lam[i]); g.mul(den, den, q);
      }
      g.inv(q, den);
      g.mul(r, r, q);
    }
    // out[l] += M[l][at] x
    void put(const double *M, int at, int nW, const Ser3& x, double *out) const {
      for (int l = 0; l < nW; ++l, out += g.len) {
        const double m = M[l * n * 16 + at];
        for (int k = 0; k < g.len; ++k) out[k] += m * x.v[k];
      }
    }

  public:
    ThirdMap(const AdjIn& i, const double *l0) : in(i), g(i.nLane), n(i.ncmt) {
      std::fill(laneOf, laneOf + 7, -1);
      for (int e = 0; e < in.nLane; ++e) laneOf[in.lane[e]] = e;
      for (int k = 0; k < 2 * n + in.oral; ++k) g.slot(s[k], in.th[k], laneOf[k]);
      micro();
      Ser3 c[3];
      charPoly(c);
      for (int k = 0; k < n; ++k) root(c, l0[k], lam[k]);
    }
    // out[l][.] = sum_i sum_ab M[l][i][a][b] alpha_i / v dlambda_i^a dka^b
    void apply(const double *M, int nW, double *out) const {
      const int kaLane = in.oral ? laneOf[2 * n] : -1, nb = kaLane >= 0 ? 4 : 1;
      std::fill(out, out + (size_t)nW * g.len, 0.0);
      Ser3 pa, pb, dl, dk;
      g.slot(dk, 0.0, kaLane);
      for (int i = 0; i < n; ++i) {
        dl = lam[i]; dl.v[0] = 0.0;
        share(i, pa);
        g.mul(pa, pa, vi);
        for (int a = 0; a < 4; ++a) {
          pb = pa;
          for (int b = 0; b < nb && a + b < 4; ++b) {
            if (b > 0) g.mul(pb, pb, dk);
            put(M, i * 16 + a * 4 + b, nW, pb, out);
          }
          if (a < 3) g.mul(pa, pa, dl);
        }
      }
    }
  };

  // The run whose events mix the modes: y_i = alpha_i z_i, the part of mode i in the central amount, and the depot as
  // series in the slots.  A step is y_i = e_i y_i + alpha_i (w_i d + u_i), its coefficients those of ThirdRun::row.
  class ThirdMix {
    template <class Run, class Obs> friend void thirdWalk(Run&, const DoseSeq&, const std::vector<Rec>&,
                                                          const std::vector<int>&, Obs);
    struct Step { Ser3 e[3], w[3], u[3], ed, dd; };
    ThirdRun& r;
    const ThirdMap& m;
    const Ser3Alg& g;
    const int n, oral, nb;
    Ser3 mono[3][4][4], al[3], y[3], d;    // mono: dlambda_i^a dka^b
    std::vector<Step> steps;               // of r.rows
    bool ok = true;

    void lift(const double (*c)[4], int i, Ser3& x) const {
      g.constant(x, 0.0);
      for (int a = 0; a < 4; ++a) for (int b = 0; b < nb && a + b < 4; ++b) g.axpy(x, c[a][b], mono[i][a][b]);
    }
    void liftKa(const double *c, Ser3& x) const {
      g.constant(x, 0.0);
      for (int b = 0; b < nb; ++b) g.axpy(x, c[b], mono[0][0][b]);
    }
    void liftLam(const double *c, int i, Ser3& x) const {
      g.constant(x, 0.0);
      for (int a = 0; a < 4; ++a) g.axpy(x, c[a], mono[i][a][0]);
    }
    const Step& stepOf(double dt, double rd, double rc) {
      const ThirdRow& k = r.row(dt, rd, rc);
      const size_t at = &k - r.rows.data();
      if (at < steps.size()) return steps[at];
      size_t j = steps.size();
      steps.resize(at + 1);                // with the rows of a steady state's cycle in between, which are not read
      for (; j <= at; ++j) fill(r.rows[j], steps[j]);
      return steps[at];
    }
    void fill(const ThirdRow& k, Step& s) const {
      for (int i = 0; i < n; ++i) {
        liftLam(k.el[i], i, s.e[i]);
        if (oral) { lift(k.w[i], i, s.w[i]); g.mul(s.w[i], s.w[i], al[i]); }
        lift(k.z1[i], i, s.u[i]); g.mul(s.u[i], s.u[i], al[i]);
      }
      if (oral) { liftKa(k.ed, s.ed); liftKa(k.dd, s.dd); }
    }
    // x = f(k) for the series k, f^(a)(k.v) / a! = c[a]
    void compose(const double *c, const Ser3& k, Ser3& x) const {
      Ser3 u = k;
      u.v[0] = 0.0;
      g.constant(x, c[3]);
      for (int a = 3; a-- > 0;) { g.mul(x, x, u); x.v[0] += c[a]; }
    }
    // e = exp(-k dt) and h = (1 - e) / k of the rate k
    void decay(const Ser3& k, double dt, Ser3& e, Ser3& h) const {
      double t[6][6], ce[4], ch[4];
      ThirdRun::grid(-k.v[0], 0.0, dt, t);
      ce[0] = std::exp(-k.v[0] * dt);
      for (int a = 1; a < 4; ++a) ce[a] = ce[a - 1] * -dt / a;
      for (int a = 0; a < 4; ++a) ch[a] = ThirdRun::sign(a) * t[a + 1][1];
      compose(ce, k, e);
      compose(ch, k, h);
    }
    // A step with compartments turned off (off: bit 0 depot, bit 1 central), whose rows of the system are zero
    void held(double dt, double rd, double rc, int off) {
      const bool depot = oral && (off & 1), central = (off & 2) != 0;
      Ser3 ka, q, e, h;
      g.slot(ka, r.ka, oral ? m.laneOf[2 * n] : -1);
      Ser3 in;                             // what enters central per time from a held depot and the rate
      g.constant(in, rc);
      if (depot) { g.mul(q, ka, d); g.axpy(in, 1.0, q); }
      if (central) {
        heldCentral(dt);
      } else {                             // then the depot is the held one
        for (int i = 0; i < n; ++i) {
          decay(m.lam[i], dt, e, h);
          g.mul(y[i], y[i], e);
          g.mul(h, h, al[i]);
          g.mul(q, h, in); g.axpy(y[i], 1.0, q);
        }
      }
      if (oral && !depot) { decay(ka, dt, e, h); g.mul(d, d, e); g.axpy(d, rd, h); }
    }
    // central held at c: peripheral p' = k1c c - kc1 p, then the amounts back into the modes
    void heldCentral(double dt) {
      Ser3 c, p[2], e, h, q;
      central(c);
      for (int j = 0; j < n - 1; ++j) {
        peripheral(j, p[j]);
        decay(j == 0 ? m.k21 : m.k31, dt, e, h);
        g.mul(p[j], p[j], e);
        g.mul(q, c, j == 0 ? m.k12 : m.k13); g.mul(q, q, h); g.axpy(p[j], 1.0, q);
      }
      for (int i = 0; i < n; ++i) g.constant(y[i], 0.0);
      add(0, 1.0, &c);
      for (int j = 0; j < n - 1; ++j) add(j + 1, 1.0, &p[j]);
    }
    void step(double dt, double rd, double rc, int off) {
      if (off) { held(dt, rd, rc, off); return; }
      const Step& s = stepOf(dt, rd, rc);
      Ser3 q;
      for (int i = 0; i < n; ++i) {
        g.mul(y[i], y[i], s.e[i]);
        g.axpy(y[i], 1.0, s.u[i]);
        if (oral) { g.mul(q, s.w[i], d); g.axpy(y[i], 1.0, q); }
      }
      if (oral) { g.mul(d, d, s.ed); g.axpy(d, 1.0, s.dd); }
    }
    void central(Ser3& x) const {
      x = y[0];
      for (int i = 1; i < n; ++i) g.axpy(x, 1.0, y[i]);
    }
    // the amount of peripheral compartment c (0, 1): sum_i y_i k1c / (kc1 - lambda_i)
    void peripheral(int c, Ser3& x) {
      const Ser3 &out = c == 0 ? m.k21 : m.k31, &into = c == 0 ? m.k12 : m.k13;
      g.constant(x, 0.0);
      for (int i = 0; i < n; ++i) {
        Ser3 q = out;
        g.axpy(q, -1.0, m.lam[i]);
        if (std::fabs(q.v[0]) < 0.01 * out.v[0]) { ok = false; return; }   // as in thirdRates
        g.inv(q, q);
        g.mul(q, q, y[i]);
        g.axpy(x, 1.0, q);
      }
      g.mul(x, x, into);
    }
    // the response of the modes to a dose into disposition compartment c (0: central)
    void into(int c, int i, Ser3& x) const { if (c == 0) x = al[i]; else m.share(i, x, c - 1); }
    // y += f x0 e_c, x0 (NULL: 1) an amount
    void add(int c, double f, const Ser3 *x0) {
      Ser3 q;
      for (int i = 0; i < n; ++i) {
        into(c, i, q);
        if (x0) g.mul(q, q, *x0);
        g.axpy(y[i], f, q);
      }
    }
    void scale(Ser3& x, double f) const { for (int k = 0; k < g.len; ++k) x.v[k] *= f; }
    void drop(const DoseEv& e) {
      if (oral) scale(d, 1.0 - e.drop[0]);
      const double *share = e.drop + oral;
      if (std::count(share, share + n, share[0]) == n) {
        for (int i = 0; i < n; ++i) scale(y[i], 1.0 - share[0]);
        return;
      }
      Ser3 x[3];                           // the amounts before the event
      for (int c = 0; c < n; ++c) if (share[c] != 0.0) { if (c == 0) central(x[0]); else peripheral(c - 1, x[c]); }
      for (int c = 0; c < n; ++c) if (share[c] != 0.0) add(c, -share[c], &x[c]);
    }
    void jump(const DoseEv& e) {
      if (e.drops) drop(e);
      if (e.d == 0.0) return;
      if (oral && e.cmt == 0) d.v[0] += e.d;
      else add(e.cmt - oral, e.d, nullptr);
    }
    // the steady state of ThirdRun; the cycle of a peripheral dose is that of a central one, but for the first share
    void steadyAt(Rec k) {
      const int c = k.ss == 1 && k.cmt > oral ? k.cmt - oral : 0;
      if (c > 0) k.cmt = oral;
      r.steady(k);
      r.emptyHeld(k);
      for (int i = 0; i < n; ++i) {
        Ser3 q, s;
        lift(r.z[i], i, q);
        into(c, i, s);
        g.mul(q, q, s);
        if (k.carry) g.axpy(y[i], 1.0, q); else y[i] = q;
      }
      Ser3 q;
      liftKa(r.d, q);
      if (k.carry) g.axpy(d, 1.0, q); else d = q;
    }

  public:
    ThirdMix(ThirdRun& run, const ThirdMap& map)
      : r(run), m(map), g(map.g), n(run.n), oral(run.in.oral), nb(run.nb) {
      Ser3 dl, dk;
      g.slot(dk, 0.0, oral ? m.laneOf[2 * n] : -1);
      g.constant(d, 0.0);
      for (int i = 0; i < n; ++i) {
        g.constant(y[i], 0.0);
        m.share(i, al[i]);
        dl = m.lam[i]; dl.v[0] = 0.0;
        for (int a = 0; a < 4; ++a) for (int b = 0; b < nb && a + b < 4; ++b) {
          if (a + b == 0) g.constant(mono[i][0][0], 1.0);
          else if (b > 0) g.mul(mono[i][a][b], mono[i][a][b - 1], dk);
          else g.mul(mono[i][a][0], mono[i][a - 1][0], dl);
        }
      }
    }
    // out[l][.] = sum_o w[l][o] C(o) with its derivatives; false: an amount that is not smooth here
    bool run(const DoseSeq& q, const std::vector<int>& at, const double *w, int nW, double *out) {
      const size_t nObs = at.size();
      std::vector<Ser3> sum(nW);
      for (Ser3& s : sum) g.constant(s, 0.0);
      thirdWalk(*this, q, *r.in.rec, at, [&](size_t o) {
        for (int l = 0; l < nW; ++l) for (int i = 0; i < n; ++i) g.axpy(sum[l], w[l * nObs + o], y[i]);
      });
      for (int l = 0; l < nW; ++l) {
        g.mul(sum[l], sum[l], m.vi);
        std::copy(sum[l].v, sum[l].v + g.len, out + (size_t)l * g.len);
      }
      return ok;
    }
  };

  // the rates of the subject; false: two of the disposition within 1 % of each other (the shares are not smooth there)
  inline bool thirdRates(const AdjIn& in, double *lam, double& ka) {
    EigSys<double> s;
    makeEig(adjMicroD(in.ncmt, in.oral, in.trans, in.th), s);
    ka = in.oral ? in.th[2 * in.ncmt] : 0.0;
    for (int i = 0; i < in.ncmt; ++i) {
      lam[i] = -s.mu[i];
      if (!(lam[i] > 0.0)) return false;
      for (int j = 0; j < i; ++j) if (std::fabs(lam[i] - lam[j]) < 0.01 * std::max(lam[i], lam[j])) return false;
    }
    return !in.oral || ka > 0.0;
  }
}  // namespace lck
#endif
