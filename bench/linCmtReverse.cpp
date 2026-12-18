// check of the reverse sweep (linCmtReverse.h) against the forward lanes of the same kernel
#include <Eigen/Core>
#include "linCmtJet.h"
#include "linCmtReverse.h"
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

int main(int argc, char **argv) {
  int which = argc > 1 ? atoi(argv[1]) : 0;
  if (argc > 4) { g_part = atoi(argv[3]); int reps = atoi(argv[4]), sc = argc > 5 ? atoi(argv[5]) : 0; double s = 0, e;
    const int eta1[3] = {0, 1, 2}, eta2[3] = {0, 1, 4}, eta3[3] = {0, 1, 6};
    for (int r = 0; r < reps; ++r) {
      if (which == 0) { Model<3> M = {1, 1, {0.2, 10, 1.5}}; s += atoi(argv[2]) ? testB<3>(M, sc, 3, eta1) : testA<3>(M, sc, &e); }
      else if (which == 3) { Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, 1}}; s += atoi(argv[2]) ? testB<7>(M, sc, 3, eta3) : testA<7>(M, sc, &e); }
      else { Model<5> M = {2, 1, {4, 40, 8, 80, 1}}; s += atoi(argv[2]) ? testB<5>(M, sc, 3, eta2) : testA<5>(M, sc, &e); }
    }
    printf("%g\n", s); return 0; }
  const int eta1[3] = {0, 1, 2}, eta2[3] = {0, 1, 4}, eta3[3] = {0, 1, 6};
  for (int scen = 0; scen < 4; ++scen) {
    double e;
    if (which == 0 || which == 2) {
      Model<3> M = {1, 1, {0.2, 10, which == 2 ? 0.02 : 1.5}}; double sc = testA<3>(M, scen, &e);
      printf("P1%s scen %d |ref| %.3g (a) rel err %.2e", which == 2 ? " ka==k10" : "", scen, sc, e);
      printf("  (b) rel err %.2e\n", testB<3>(M, scen, 3, eta1));
    } else if (which == 3) {
      Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, 1}}; testA<7>(M, scen, &e);
      printf("P3 scen %d (a) rel err %.2e", scen, e);
      printf("  (b) rel err %.2e\n", testB<7>(M, scen, 3, eta3));
    } else {
      Model<5> M = {2, 1, {4, 40, 8, 80, 1}}; testA<5>(M, scen, &e);
      printf("P2 scen %d (a) rel err %.2e", scen, e);
      printf("  (b) rel err %.2e\n", testB<5>(M, scen, 3, eta2));
    }
  }
  return 0;
}
