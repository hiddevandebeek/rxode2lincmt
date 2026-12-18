// Abar sweep (linCmtAbar.h) against the forward lanes: gradient (a) and FOCEi (b), coinciding rates
#define main revMain
#include "linCmtReverse.cpp"
#undef main
#include "linCmtAbar.h"

static void aSetup(ASys& s, const Disp<double>& dd, int q) {
  s.n = dd.mc.oral + dd.mc.ncmt; s.q = q; s.rep = q ? 2 : 1; s.oral = dd.mc.oral;
  std::memset(s.A, 0, sizeof(s.A)); std::memset(s.B, 0, sizeof(s.B));
  microFill(dd.mc, s.A);
}
template <int N, class J> double mapMicro(const Micro<J>& m, const Micro<double>& md, const AOut& o, int q, const int *ei,
                                          const double *pp, double *tot) {
  double g[6], gE[AQ][6];
  microPair(md, const_cast<double (*)[AN]>(o.Ab), g);
  for (int e = 0; e < q; ++e) microPair(md, const_cast<double (*)[AN]>(o.AE[e]), gE[e]);
  for (int mu = 0; mu < 6; ++mu) {
    if (!microOn(mu, md)) continue;
    const J& c = *microVal(m, mu);
    for (int l = 0; l < N; ++l) {
      tot[l] += g[mu] * c.g_[l];
      for (int e = 0; e < q; ++e) tot[l] += gE[e][mu] * c.h_[J::at(l, ei[e])] * pp[ei[e]];
    }
  }
  return 0;
}
static std::vector<Rec> aRecs(int scen, int oral) { return mkRecs(scen, oral); }

// (a) first order, q = 0, seeds wt on the central state
template <int N> double testAA(Model<N>& M, int scen) {
  M.build();
  if (g_part == 3) return 0;
  std::vector<Rec> R = aRecs(scen, M.oral);
  Amts<jet<N, 1> > yp, yk;
  if (g_part != 2) recForward(M.d1, R, yp, yk);
  Amts<double> wt = weights<double>(0, M.oral, 1.0, 0, nullptr);
  double ref[N] = {0}, tot[N] = {0};
  if (g_part != 2) for (int k = 0; k < 16; ++k) for (int i = 0; i < MS; ++i) for (int l = 0; l < N; ++l) ref[l] += wt[k][i] * yk[k][i].g_[l];
  if (g_part == 1) return ref[0];
  double pd_[N]; for (int l = 0; l < N; ++l) pd_[l] = M.p[l];
  Disp<double> dd; makeDisp(dd, mkMicro<double>(M.ncmt, M.oral, pd_));
  ASys s; aSetup(s, dd, 0);
  ATape tp; aForward(s, dd, R, tp);
  double seed[16][AQ + 1] = {{0}};
  for (int k = 0; k < 16; ++k) seed[k][0] = wt[k][M.oral];
  AOut o; aBackward(s, dd, R, tp, M.oral, seed, o);
  const int ei[1] = {0};
  mapMicro<N>(M.d2.mc, dd.mc, o, 0, ei, M.p, tot);
  if (g_part == 2) return tot[0];
  double e = 0;
  for (int l = 0; l < N; ++l) e = std::fmax(e, std::fabs(tot[l] - ref[l]) / std::fmax(1.0, std::fabs(ref[l])));
  return e;
}

// (b) FOCEi: S = sum_k fbar C_k + abar_e D_(v_e) C_k, C = A_c / V, q etas (log-eta on parameter etaIdx[e])
template <int N> double testAB(Model<N>& M, int scen, int q, const int *etaIdx) {
  M.build();
  if (g_part == 3) return 0;
  std::vector<Rec> R = aRecs(scen, M.oral);
  const int c = M.oral;
  double fbar[16], abar[3][16];
  for (int k = 0; k < 16; ++k) { fbar[k] = (k % 3 != 0) ? 1.0 + 0.1 * k : 0.0; for (int e = 0; e < q; ++e) abar[e][k] = (k % 3 != 0) ? 0.3 - 0.05 * k + 0.1 * e : 0.0; }
  jet<N, 2> pp[N]; for (int l = 0; l < N; ++l) pp[l] = pj<N, 2>(M.p[l], l);
  Amts<jet<N, 2> > yp2, yk2; if (g_part != 2) recForward(M.d2, R, yp2, yk2);
  double ref[N] = {0}, tot[N] = {0};
  for (int k = 0; k < 16 && g_part != 2; ++k) {
    jet<N, 2> C = yk2[k][c] / pp[1];
    for (int l = 0; l < N; ++l) {
      ref[l] += fbar[k] * C.g_[l];
      for (int e = 0; e < q; ++e) ref[l] += abar[e][k] * C.h_[jet<N, 2>::at(l, etaIdx[e])] * M.p[etaIdx[e]];
    }
  }
  if (g_part == 1) return ref[0];
  double pd_[N]; for (int l = 0; l < N; ++l) pd_[l] = M.p[l];
  Disp<double> dd; makeDisp(dd, mkMicro<double>(M.ncmt, M.oral, pd_));
  ASys s; aSetup(s, dd, q);
  const double p1 = M.p[1];
  double v1[AQ];
  for (int e = 0; e < q; ++e) {
    Micro<double> dm = dd.mc; double *mv[6] = {&dm.ka, &dm.k10, &dm.k12, &dm.k21, &dm.k13, &dm.k31};
    for (int mu = 0; mu < 6; ++mu) if (microOn(mu, dd.mc)) *mv[mu] = M.p[etaIdx[e]] * microVal(M.d2.mc, mu)->g_[etaIdx[e]];
    microFill(dm, s.B[e]);
    v1[e] = etaIdx[e] == 1 ? p1 : 0.0;
  }
  ATape tp; aForward(s, dd, R, tp);
  double seed[16][AQ + 1] = {{0}}, expl = 0;
  for (int k = 0; k < 16; ++k) {
    seed[k][0] = fbar[k] / p1;
    const double xc = tp.yk[(k * (AQ + 1)) * AN + c];
    expl += -fbar[k] * xc / (p1 * p1);
    for (int e = 0; e < q; ++e) {
      seed[k][0] -= abar[e][k] * v1[e] / (p1 * p1);
      seed[k][e + 1] = abar[e][k] / p1;
      expl += abar[e][k] * (-tp.yk[(k * (AQ + 1) + e + 1) * AN + c] / (p1 * p1) + 2 * xc * v1[e] / (p1 * p1 * p1));
    }
  }
  AOut o; aBackward(s, dd, R, tp, c, seed, o);
  mapMicro<N>(M.d2.mc, dd.mc, o, q, etaIdx, M.p, tot);
  tot[1] += expl;
  if (g_part == 2) return tot[0];
  double err = 0;
  for (int l = 0; l < N; ++l) err = std::fmax(err, std::fabs(tot[l] - ref[l]) / std::fmax(1.0, std::fabs(ref[l])));
  return err;
}

// <E, Abar(w = e_c)> against <w, jvp(E) x0> on one record (P2), to 1e-14
static double identityTest() {
  Model<5> M = {2, 1, {4, 40, 8, 80, 1}};
  double pd_[5]; for (int l = 0; l < 5; ++l) pd_[l] = M.p[l];
  Disp<double> dd; makeDisp(dd, mkMicro<double>(2, 1, pd_));
  ASys s; aSetup(s, dd, 0);
  std::vector<Rec> R(1); R[0] = {5.0, 0, 0, 0, 24, 0, 100.0, 0};
  ATape tp; aForward(s, dd, R, tp);
  double seed[1][AQ + 1] = {{0}}; seed[0][0] = 1.0;
  AOut o; aBackward(s, dd, R, tp, 1, seed, o);
  double E[AN][AN] = {{0}}, x0[AD] = {0}, y[AN], ab = 0, N[AL];
  for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) E[i + 1 - 1][k] = 0.1 * (1 + i) - 0.07 * k;
  for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) ab += E[i][k] * o.Ab[i][k];
  x0[0] = 100.0; for (int i = 0; i < 3; ++i) N[i] = dd.xs[1 + i];
  aJvp(s, N, tp.tabs[0], E, x0, y);
  return std::fabs(ab - y[1]) / std::fabs(y[1]);
}

int main(int argc, char **argv) {
  const int eta1[3] = {0, 1, 2}, eta2[3] = {0, 1, 4}, eta3[3] = {0, 1, 6};
  if (argc > 4) {  // callgrind: model(1,2,3) q part reps scen
    const int which = atoi(argv[1]), q = atoi(argv[2]);
    g_part = atoi(argv[3]); const int reps = atoi(argv[4]), sc = argc > 5 ? atoi(argv[5]) : 0;
    double s = 0;
    for (int r = 0; r < reps; ++r) {
      if (which == 1) { Model<3> M = {1, 1, {0.2, 10, 1.5}}; s += q ? testAB<3>(M, sc, q, eta1) : testAA<3>(M, sc); }
      else if (which == 2) { Model<5> M = {2, 1, {4, 40, 8, 80, 1}}; s += q ? testAB<5>(M, sc, q, eta2) : testAA<5>(M, sc); }
      else { Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, 1}}; s += q ? testAB<7>(M, sc, q, eta3) : testAA<7>(M, sc); }
    }
    printf("%g\n", s); return 0;
  }
  // exactness: generic, ka == k10, relative gap 1e-8 (ka above and below), k21 == k31
  printf("identity <E,Abar> vs <w,jvp(E)>: %.1e\n", identityTest());
  const double gaps[4] = {0, 1e-8, -1e-8, 0};
  for (int scen = 0; scen < 2; ++scen) for (int cs = 0; cs < 5; ++cs) {
    const double ka = cs == 0 || cs == 4 ? 1.5 : 0.02 * (1 + gaps[cs - 1]);
    Model<3> M1 = {1, 1, {0.2, 10, ka}}; Model<5> M2 = {2, 1, {4, 40, 8, 80, cs == 0 || cs == 4 ? 1.0 : 0.1 * (1 + gaps[cs - 1])}};
    Model<7> M3 = {3, 1, {4, 40, 8, 80, 3, cs == 4 ? 30.0 : 200.0, cs == 0 ? 1.0 : (cs == 4 ? 1.0 : 0.1 * (1 + gaps[cs - 1]))}};
    printf("scen %d case %d | P1 a %.1e b %.1e | P2 a %.1e b %.1e | P3 a %.1e b %.1e\n", scen, cs, testAA<3>(M1, scen), testAB<3>(M1, scen, 3, eta1),
           testAA<5>(M2, scen), testAB<5>(M2, scen, 3, eta2), testAA<7>(M3, scen), testAB<7>(M3, scen, 3, eta3));
  }
  return 0;
}
