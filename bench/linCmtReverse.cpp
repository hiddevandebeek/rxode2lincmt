// check of the reverse sweep (linCmtReverse.h) against the forward lanes of the same kernel
#include <Eigen/Core>
#include "linCmtJet.h"
#include "linCmtReverse.h"
#include "linCmtAdjLean.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
using namespace stan::math;
using namespace lck;

template <class T> Micro<T> mkMicro(int ncmt, int oral, const T *p) {
  Micro<T> mc;
  mc.ncmt = ncmt; mc.oral = oral;
  mc.ka = oral ? p[2 * ncmt] : T(0.0);
  mc.k10 = p[0] / p[1];
  mc.k12 = ncmt > 1 ? p[2] / p[1] : T(0.0);
  mc.k21 = ncmt > 1 ? p[2] / p[3] : T(0.0);
  mc.k13 = ncmt > 2 ? p[4] / p[1] : T(0.0);
  mc.k31 = ncmt > 2 ? p[4] / p[5] : T(0.0);
  return mc;
}
template <int N, int O> jet<N, O> pj(double v, int j) { return jet<N, O>::seed(v, j); }
inline jet<1, 1> pd(double v, double d) { jet<1, 1> x(v); x.g_[0] = d; return x; }

// records: doses at 0, 24, 48, 72, 96 (bolus into the depot), observations between
static std::vector<Rec> mkRecs(int scen, int oral) {
  const double ev[] = {0, 1, 3, 6, 24, 25, 27, 30, 48, 49, 52, 72, 73, 76, 96, 97, 100};
  const bool dose[] = {1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0};
  std::vector<Rec> R;
  for (int k = 0; k < 16; ++k) {
    Rec r = {ev[k + 1] - ev[k], 0, 0, 0, 24, 0, dose[k] ? 500.0 : 0.0, 0};
    if (scen >= 1 && k >= 4 && k < 8) { (oral ? r.rd : r.rc) = 40.0; }   // infusion running over a few intervals
    if (scen >= 2 && k == 0) { r.ss = 1; r.tau = 24; }                       // ss bolus
    if (scen >= 2 && k == 8) { r.ss = 2; r.tau = 24; r.tinf = 2.0; r.rc = 250.0; r.rd = 0; r.dt = 1.0; }
    if (scen >= 3 && k == 11) { r.ss = 3; r.rc = 20.0; r.rd = 0; }
    R.push_back(r);
  }
  return R;
}

template <class T> Amts<T> weights(int n, int oral, double s, int k0, const T *scale) {
  Amts<T> w(16);
  for (int k = 0; k < 16; ++k) for (int i = 0; i < MS; ++i) w[k][i] = 0.0;
  for (int k = 0; k < 16; ++k) if (k % 3 != 0 || k == 3) {
    w[k][oral] = scale ? T(s * (1.0 + 0.1 * k + 0.05 * k0) * 1.0) * scale[0] : T(s * (1.0 + 0.1 * k + 0.05 * k0));
  }
  (void)n;
  return w;
}

template <int N> struct Model {
  int ncmt, oral; double p[N];
  Disp<jet<N, 1> > d1; Disp<jet<N, 2> > d2;
  void build() {
    jet<N, 1> a[N]; jet<N, 2> b[N];
    for (int l = 0; l < N; ++l) { a[l] = pj<N, 1>(p[l], l); b[l] = pj<N, 2>(p[l], l); }
    makeDisp(d1, mkMicro<jet<N, 1> >(ncmt, oral, a));
    makeDisp(d2, mkMicro<jet<N, 2> >(ncmt, oral, b));
  }
};

static int g_part = 0;  // 1: forward only, 2: reverse only (for callgrind)
template <int N> double testA(Model<N>& M, int scen, double *errOut) {
  M.build();
  if (g_part == 3) return 0;
  std::vector<Rec> R = mkRecs(scen, M.oral);
  // (a): seeds on the amounts (central), forward lanes contracted with the same weights
  Amts<jet<N, 1> > yp, yk;
  if (g_part != 2) recForward(M.d1, R, yp, yk);
  Amts<double> wt = weights<double>(0, M.oral, 1.0, 0, nullptr);
  double ref[N] = {0}, pv[N], pl[N], sc = 0;
  if (g_part != 2) for (int k = 0; k < 16; ++k) for (int i = 0; i < MS; ++i) for (int l = 0; l < N; ++l) ref[l] += wt[k][i] * yk[k][i].g_[l];
  if (g_part == 1) return ref[0];
  // reverse
  Disp<double> dd; double pd_[N]; for (int l = 0; l < N; ++l) pd_[l] = M.p[l];
  makeDisp(dd, mkMicro<double>(M.ncmt, M.oral, pd_));
  Amts<double> ypd, ykd; recForward(dd, R, ypd, ykd);
  RevAcc<double> acc; acc.clear(); std::vector<double> db;
  recReverse(dd, R, ypd, wt, acc, db);
  double v0[N] = {0};
  mapParams<N>(acc, M.d1, v0, pv, pl);
  double e = 0;
  for (int l = 0; l < N; ++l) { e = std::fmax(e, std::fabs(pv[l] - ref[l]) / (1e-300 + std::fmax(1.0, std::fabs(ref[l])))); sc += std::fabs(ref[l]); }
  *errOut = e;
  return sc;
}

// (b): S = sum_j fbar_j C_j + sum_jk abar_jk D_vk C_j for C = A_c / V (FOCEi-like), v_k = p_k e_k (log eta)
template <int N> double testB(Model<N>& M, int scen, int q, const int *etaIdx) {
  M.build();
  if (g_part == 3) return 0;
  std::vector<Rec> R = mkRecs(scen, M.oral);
  const int c = M.oral;
  double fbar[16], abar[3][16];
  for (int k = 0; k < 16; ++k) { fbar[k] = (k % 3 != 0) ? 1.0 + 0.1 * k : 0.0; for (int e = 0; e < q; ++e) abar[e][k] = (k % 3 != 0) ? 0.3 - 0.05 * k + 0.1 * e : 0.0; }
  // reference: forward jet2
  jet<N, 2> pp[N]; for (int l = 0; l < N; ++l) pp[l] = pj<N, 2>(M.p[l], l);
  Amts<jet<N, 2> > yp2, yk2; if (g_part != 2) recForward(M.d2, R, yp2, yk2);
  double ref[N] = {0};
  for (int k = 0; k < 16 && g_part != 2; ++k) {
    jet<N, 2> C = yk2[k][c] / pp[1];
    for (int l = 0; l < N; ++l) {
      ref[l] += fbar[k] * C.g_[l];
      for (int e = 0; e < q; ++e) ref[l] += abar[e][k] * C.h_[jet<N, 2>::at(l, etaIdx[e])] * M.p[etaIdx[e]];
    }
  }
  if (g_part == 1) return ref[0];
  // reverse: f sweep (double)
  double pv[N], pl[N], tot[N] = {0}, v0[N] = {0};
  double pdv[N]; for (int l = 0; l < N; ++l) pdv[l] = M.p[l];
  Disp<double> dd; makeDisp(dd, mkMicro<double>(M.ncmt, M.oral, pdv));
  Amts<double> ypd, ykd; recForward(dd, R, ypd, ykd);
  Amts<double> sd(16); double expl = 0;
  for (int k = 0; k < 16; ++k) { for (int i = 0; i < MS; ++i) sd[k][i] = 0; sd[k][c] = fbar[k] / M.p[1]; expl += -fbar[k] * ykd[k][c] / (M.p[1] * M.p[1]); }
  RevAcc<double> acc; acc.clear(); std::vector<double> db;
  recReverse(dd, R, ypd, sd, acc, db);
  mapParams<N>(acc, M.d2, v0, pv, pl);
  for (int l = 0; l < N; ++l) tot[l] += pv[l];
  tot[1] += expl;
  // a sweeps: dual<1> along v_e
  for (int e = 0; e < q; ++e) {
    double v[N] = {0}; v[etaIdx[e]] = M.p[etaIdx[e]];
    jet<1, 1> pt[N]; for (int l = 0; l < N; ++l) pt[l] = pd(M.p[l], v[l]);
    Disp<jet<1, 1> > dt; makeDisp(dt, mkMicro<jet<1, 1> >(M.ncmt, M.oral, pt));
    Amts<jet<1, 1> > ypt, ykt; recForward(dt, R, ypt, ykt);
    Amts<jet<1, 1> > st(16); jet<1, 1> exT = 0.0;
    for (int k = 0; k < 16; ++k) {
      for (int i = 0; i < MS; ++i) st[k][i] = jet<1, 1>(0.0);
      st[k][c] = abar[e][k] / pt[1];
      exT = exT + (-abar[e][k]) * ykt[k][c] / (pt[1] * pt[1]);
    }
    RevAcc<jet<1, 1> > accT; accT.clear(); std::vector<jet<1, 1> > dbT;
    recReverse(dt, R, ypt, st, accT, dbT);
    mapParams<N>(accT, M.d2, v, pv, pl);
    for (int l = 0; l < N; ++l) tot[l] += pl[l];
    tot[1] += exT.g_[0];
  }
  double err = 0;
  for (int l = 0; l < N; ++l) err = std::fmax(err, std::fabs(tot[l] - ref[l]) / std::fmax(1.0, std::fabs(ref[l])));
  return err;
}

// ---- lean: operator built once as jet<Q,1> (or double), costates projected ----
template <int N> double testAL(Model<N>& M, int scen) {
  M.build();
  if (g_part == 3) return 0;
  std::vector<Rec> R = mkRecs(scen, M.oral);
  Amts<jet<N, 1> > yp, yk;
  if (g_part != 2) recForward(M.d1, R, yp, yk);
  Amts<double> wt = weights<double>(0, M.oral, 1.0, 0, nullptr);
  double ref[N] = {0}, pv[N], pl[N];
  if (g_part != 2) for (int k = 0; k < 16; ++k) for (int i = 0; i < MS; ++i) for (int l = 0; l < N; ++l) ref[l] += wt[k][i] * yk[k][i].g_[l];
  if (g_part == 1) return ref[0];
  Disp<double> dd; double pd_[N]; for (int l = 0; l < N; ++l) pd_[l] = M.p[l];
  makeDisp(dd, mkMicro<double>(M.ncmt, M.oral, pd_));
  LTape<double> tp; fwdTape(dd, R, tp);
  RevAcc<double> acc; acc.clear();
  revLean<double, double>(tp, R, 0, wt, acc);
  double v0[N] = {0};
  mapParams<N>(acc, M.d1, v0, pv, pl);
  double e = 0;
  for (int l = 0; l < N; ++l) e = std::fmax(e, std::fabs(pv[l] - ref[l]) / std::fmax(1.0, std::fabs(ref[l])));
  return e;
}

template <int N> double testBL(Model<N>& M, int scen, int q, const int *etaIdx) {
  using J = jet<3, 1>;
  M.build();
  if (g_part == 3) return 0;
  std::vector<Rec> R = mkRecs(scen, M.oral);
  const int c = M.oral, n = M.oral + M.ncmt;
  double fbar[16], abar[3][16];
  for (int k = 0; k < 16; ++k) { fbar[k] = (k % 3 != 0) ? 1.0 + 0.1 * k : 0.0; for (int e = 0; e < q; ++e) abar[e][k] = (k % 3 != 0) ? 0.3 - 0.05 * k + 0.1 * e : 0.0; }
  jet<N, 2> pp[N]; for (int l = 0; l < N; ++l) pp[l] = pj<N, 2>(M.p[l], l);
  Amts<jet<N, 2> > yp2, yk2; if (g_part != 2) recForward(M.d2, R, yp2, yk2);
  double ref[N] = {0};
  for (int k = 0; k < 16 && g_part != 2; ++k) {
    jet<N, 2> C = yk2[k][c] / pp[1];
    for (int l = 0; l < N; ++l) {
      ref[l] += fbar[k] * C.g_[l];
      for (int e = 0; e < q; ++e) ref[l] += abar[e][k] * C.h_[jet<N, 2>::at(l, etaIdx[e])] * M.p[etaIdx[e]];
    }
  }
  if (g_part == 1) return ref[0];
  J pt[N];
  for (int l = 0; l < N; ++l) { pt[l] = J(M.p[l]); for (int e = 0; e < q; ++e) if (etaIdx[e] == l) pt[l].g_[e] = M.p[l]; }
  Disp<J> dj; makeDisp(dj, mkMicro<J>(M.ncmt, M.oral, pt));
  LTape<J> tp; fwdTape(dj, R, tp);
  double pv[N], pl[N], tot[N] = {0}, v0[N] = {0};
  Amts<double> sd(16); double expl = 0;
  for (int k = 0; k < 16; ++k) { for (int i = 0; i < MS; ++i) sd[k][i] = 0; sd[k][c] = fbar[k] / M.p[1]; expl += -fbar[k] * tp.yk[k * n + c].v_ / (M.p[1] * M.p[1]); }
  RevAcc<double> acc; acc.clear();
  revLean<J, double>(tp, R, 0, sd, acc);
  mapParams<N>(acc, M.d2, v0, pv, pl);
  for (int l = 0; l < N; ++l) tot[l] += pv[l];
  tot[1] += expl;
  for (int e = 0; e < q; ++e) {
    double v[N] = {0}; v[etaIdx[e]] = M.p[etaIdx[e]];
    const jet<1, 1> p1 = PJ<J, jet<1, 1> >::get(pt[1], e);
    Amts<jet<1, 1> > st(16); jet<1, 1> exT = 0.0;
    for (int k = 0; k < 16; ++k) {
      for (int i = 0; i < MS; ++i) st[k][i] = jet<1, 1>(0.0);
      st[k][c] = abar[e][k] / p1;
      exT = exT + (-abar[e][k]) * PJ<J, jet<1, 1> >::get(tp.yk[k * n + c], e) / (p1 * p1);
    }
    RevAcc<jet<1, 1> > accT; accT.clear();
    revLean<J, jet<1, 1> >(tp, R, e, st, accT);
    mapParams<N>(accT, M.d2, v, pv, pl);
    for (int l = 0; l < N; ++l) tot[l] += pl[l];
    tot[1] += exT.g_[0];
  }
  double err = 0;
  for (int l = 0; l < N; ++l) err = std::fmax(err, std::fabs(tot[l] - ref[l]) / std::fmax(1.0, std::fabs(ref[l])));
  return err;
}

template <int Q, int N> void addCo(const Co<Q>& bar, const jet<N, 2>& c, const int *ei, const double *pp, double *tot) {
  for (int l = 0; l < N; ++l) {
    tot[l] += bar.v[0] * c.g_[l];
    for (int e = 0; e < Q; ++e) tot[l] += bar.t[e] * c.g_[l] + bar.v[e + 1] * c.h_[jet<N, 2>::at(l, ei[e])] * pp[ei[e]];
  }
}
template <int N> double testBC(Model<N>& M, int scen, int q, const int *etaIdx) {
  using J = jet<3, 1>;
  M.build();
  if (g_part == 3) return 0;
  std::vector<Rec> R = mkRecs(scen, M.oral);
  const int c = M.oral, n = M.oral + M.ncmt;
  double fbar[16], abar[3][16];
  for (int k = 0; k < 16; ++k) { fbar[k] = (k % 3 != 0) ? 1.0 + 0.1 * k : 0.0; for (int e = 0; e < q; ++e) abar[e][k] = (k % 3 != 0) ? 0.3 - 0.05 * k + 0.1 * e : 0.0; }
  jet<N, 2> pp[N]; for (int l = 0; l < N; ++l) pp[l] = pj<N, 2>(M.p[l], l);
  Amts<jet<N, 2> > yp2, yk2; if (g_part != 2) recForward(M.d2, R, yp2, yk2);
  double ref[N] = {0};
  for (int k = 0; k < 16 && g_part != 2; ++k) {
    jet<N, 2> C = yk2[k][c] / pp[1];
    for (int l = 0; l < N; ++l) {
      ref[l] += fbar[k] * C.g_[l];
      for (int e = 0; e < q; ++e) ref[l] += abar[e][k] * C.h_[jet<N, 2>::at(l, etaIdx[e])] * M.p[etaIdx[e]];
    }
  }
  if (g_part == 1) return ref[0];
  J pt[N];
  for (int l = 0; l < N; ++l) { pt[l] = J(M.p[l]); for (int e = 0; e < q; ++e) if (etaIdx[e] == l) pt[l].g_[e] = M.p[l]; }
  Disp<J> dj; makeDisp(dj, mkMicro<J>(M.ncmt, M.oral, pt));
  LTape<J> tp; fwdTape(dj, R, tp);
  std::vector<Co<3> > sd(16 * n); const double p1 = M.p[1];
  for (auto& x : sd) coZero(x);
  for (int k = 0; k < 16; ++k) { Co<3>& x = sd[k * n + c]; x.v[0] = fbar[k] / p1;
    for (int e = 0; e < 3; ++e) { x.v[e + 1] = abar[e][k] / p1; x.t[e] = -abar[e][k] * pt[1].g_[e] / (p1 * p1); } }
  CoAcc<3> acc; acc.clear();
  revCo<3>(tp, R, sd, acc);
  double tot[N] = {0};
  const Micro<jet<N, 2> >& m = M.d2.mc;
  Co<3> t;
  addCo<3, N>(acc.ka, m.ka, etaIdx, M.p, tot);
  t = acc.k10; coAdd(t, acc.kout); addCo<3, N>(t, m.k10, etaIdx, M.p, tot);
  if (m.ncmt > 1) { t = acc.k12; coAdd(t, acc.kout); addCo<3, N>(t, m.k12, etaIdx, M.p, tot); addCo<3, N>(acc.k21, m.k21, etaIdx, M.p, tot); }
  if (m.ncmt > 2) { t = acc.k13; coAdd(t, acc.kout); addCo<3, N>(t, m.k13, etaIdx, M.p, tot); addCo<3, N>(acc.k31, m.k31, etaIdx, M.p, tot); }
  for (int i = 1; i <= M.d2.m; ++i) addCo<3, N>(acc.x[i], M.d2.xs[i], etaIdx, M.p, tot);
  double expl = 0;
  for (int k = 0; k < 16; ++k) expl += -fbar[k] * tp.yk[k * n + c].v_ / (p1 * p1);
  tot[1] += expl;
  for (int e = 0; e < 3; ++e) { J S = 0.0; for (int k = 0; k < 16; ++k) S = S + (-abar[e][k]) * tp.yk[k * n + c] / (pt[1] * pt[1]); tot[1] += S.g_[e]; }
  double err = 0;
  for (int l = 0; l < N; ++l) err = std::fmax(err, std::fabs(tot[l] - ref[l]) / std::fmax(1.0, std::fabs(ref[l])));
  return err;
}

// ---- Abar design (orchestrator addendum), P1 oral 1-cmt, first-order contraction, eigenbasis closed form ----
// forward and backward diagonal in the eigenbasis; per interval Abar_eig += (u w') o G(dt); mapped ONCE.
static double abarP1(const double *p, const std::vector<Rec>& R, const Amts<double>& wt, double *g) {
  const double ka = p[2], k = p[0] / p[1], r = ka / (k - ka);
  const double l[2] = {-ka, -k};
  const int NR = (int)R.size();
  double w[17][2], E[16][2], Gm[16][2][2];
  double cache_t[16]; int nc = 0, ci[16]; double cE[16][2], cG[16][2][2];
  w[0][0] = w[0][1] = 0;
  for (int i = 0; i < NR; ++i) {                      // forward (tape: w before each interval, dose added)
    int h = -1; for (int j = 0; j < nc; ++j) if (cache_t[j] == R[i].dt) { h = j; break; }
    if (h < 0) { h = nc++; cache_t[h] = R[i].dt;
      for (int a = 0; a < 2; ++a) cE[h][a] = std::exp(l[a] * R[i].dt);
      for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b)
        cG[h][a][b] = a == b ? R[i].dt * cE[h][a] : (cE[h][a] - cE[h][b]) / (l[a] - l[b]); }
    ci[i] = h;
    w[i][0] += R[i].amt; w[i][1] -= r * R[i].amt;     // dose into the depot: V^-1 e_0 = (1, -r)
    w[i + 1][0] = cE[h][0] * w[i][0]; w[i + 1][1] = cE[h][1] * w[i][1];
  }
  double M[2][2] = {{0, 0}, {0, 0}}, u[2] = {0, 0};
  for (int i = NR - 1; i >= 0; --i) {                 // backward
    const double s = wt[i][1];
    u[0] += r * s; u[1] += s;                         // V^T e_c = (r, 1)
    const int h = ci[i];
    for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) M[a][b] += u[a] * w[i][b] * cG[h][a][b];
    u[0] *= cE[h][0]; u[1] *= cE[h][1];
  }
  // Abar = Vinv^T M V^T, V = [[1,0],[r,1]], Vinv = [[1,0],[-r,1]]
  double Ab[2][2], Vi[2][2] = {{1, 0}, {-r, 1}}, V[2][2] = {{1, 0}, {r, 1}};
  for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) { double t = 0;
    for (int i = 0; i < 2; ++i) for (int j = 0; j < 2; ++j) t += Vi[i][a] * M[i][j] * V[b][j];
    Ab[a][b] = t; }
  const double dka = -Ab[0][0] + Ab[1][0], dk = -Ab[1][1];
  g[0] = dk / p[1]; g[1] = -dk * p[0] / (p[1] * p[1]); g[2] = dka;
  return g[0];
}
static double testAbar(Model<3>& M, int scen, double *errOut) {
  M.build();
  if (g_part == 3) return 0;
  std::vector<Rec> R = mkRecs(scen, M.oral);
  Amts<double> wt = weights<double>(0, M.oral, 1.0, 0, nullptr);
  double g[3] = {0, 0, 0};
  if (g_part != 1) abarP1(M.p, R, wt, g);
  if (g_part == 2) return g[0];
  Amts<jet<3, 1> > yp, yk;
  recForward(M.d1, R, yp, yk);
  double ref[3] = {0, 0, 0}, e = 0;
  for (int k = 0; k < 16; ++k) for (int l = 0; l < 3; ++l) ref[l] += wt[k][1] * yk[k][1].g_[l];
  for (int l = 0; l < 3; ++l) e = std::fmax(e, std::fabs(g[l] - ref[l]) / std::fmax(1.0, std::fabs(ref[l])));
  *errOut = e;
  return e;
}

int main(int argc, char **argv) {
  int which = argc > 1 ? atoi(argv[1]) : 0;
  if (which == 4 && argc <= 4) { Model<3> M = {1, 1, {0.2, 10, 1.5}}; double e; testAbar(M, 0, &e); printf("Abar P1 rel err %.2e\n", e); return 0; }
  if (which == 4) { double s = 0, e; for (int r = 0; r < atoi(argv[4]); ++r) { g_part = atoi(argv[3]); Model<3> M = {1, 1, {0.2, 10, 1.5}}; s += testAbar(M, 0, &e); } printf("%g\n", s); return 0; }
  const int lean = argc > 6 ? atoi(argv[6]) : 0;
  if (argc > 4) { g_part = atoi(argv[3]); int reps = atoi(argv[4]), sc = argc > 5 ? atoi(argv[5]) : 0; double s = 0, e;
    const int eta1[3] = {0, 1, 2}, eta2[3] = {0, 1, 4}, eta3[3] = {0, 1, 6};
    for (int r = 0; r < reps; ++r) {
      if (which == 0) { Model<3> M = {1, 1, {0.2, 10, 1.5}}; s += lean ? (atoi(argv[2]) ? (lean == 2 ? testBC<3>(M, sc, 3, eta1) : testBL<3>(M, sc, 3, eta1)) : testAL<3>(M, sc)) : (atoi(argv[2]) ? testB<3>(M, sc, 3, eta1) : testA<3>(M, sc, &e)); }
      else if (which == 3) { Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, 1}}; s += lean ? (atoi(argv[2]) ? (lean == 2 ? testBC<7>(M, sc, 3, eta3) : testBL<7>(M, sc, 3, eta3)) : testAL<7>(M, sc)) : (atoi(argv[2]) ? testB<7>(M, sc, 3, eta3) : testA<7>(M, sc, &e)); }
      else { Model<5> M = {2, 1, {4, 40, 8, 80, 1}}; s += lean ? (atoi(argv[2]) ? (lean == 2 ? testBC<5>(M, sc, 3, eta2) : testBL<5>(M, sc, 3, eta2)) : testAL<5>(M, sc)) : (atoi(argv[2]) ? testB<5>(M, sc, 3, eta2) : testA<5>(M, sc, &e)); }
    }
    printf("%g\n", s); return 0; }
  const int eta1[3] = {0, 1, 2}, eta2[3] = {0, 1, 4}, eta3[3] = {0, 1, 6};
  for (int scen = 0; scen < 4; ++scen) {
    double e;
    if (which == 0 || which == 2) {
      Model<3> M = {1, 1, {0.2, 10, which == 2 ? 0.02 : 1.5}}; double sc = testA<3>(M, scen, &e);
      printf("P1%s scen %d |ref| %.3g (a) rel err %.2e", which == 2 ? " ka==k10" : "", scen, sc, e);
      printf("  (b) rel err %.2e", testB<3>(M, scen, 3, eta1)); if (scen < 2) printf("  LEAN (a) %.2e (b) %.2e CO (b) %.2e", testAL<3>(M, scen), testBL<3>(M, scen, 3, eta1), testBC<3>(M, scen, 3, eta1)); printf("\n");
    } else if (which == 3) {
      Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, 1}}; testA<7>(M, scen, &e);
      printf("P3 scen %d (a) rel err %.2e", scen, e);
      printf("  (b) rel err %.2e", testB<7>(M, scen, 3, eta3)); if (scen < 2) printf("  LEAN (a) %.2e (b) %.2e CO (b) %.2e", testAL<7>(M, scen), testBL<7>(M, scen, 3, eta3), testBC<7>(M, scen, 3, eta3)); printf("\n");
    } else {
      Model<5> M = {2, 1, {4, 40, 8, 80, 1}}; testA<5>(M, scen, &e);
      printf("P2 scen %d (a) rel err %.2e", scen, e);
      printf("  (b) rel err %.2e", testB<5>(M, scen, 3, eta2)); if (scen < 2) printf("  LEAN (a) %.2e (b) %.2e CO (b) %.2e", testAL<5>(M, scen), testBL<5>(M, scen, 3, eta2), testBC<5>(M, scen, 3, eta2)); printf("\n");
    }
  }
  return 0;
}
