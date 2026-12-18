// z1 FOCEi sweep (linCmtEigZ1.h) against the forward lanes; tables against closed forms; timing
#define main revMain
#include "linCmtReverse.cpp"
#undef main
#include "linCmtEigZ1.h"

static double relErr(double a, double b) { return std::fabs(a - b) / std::fmax(1.0, std::fabs(b)); }

template <int N, int NC> double runZ(Model<N>& M, int scen, const int *ei, const double *lam, int part, double *err1) {
  using J = jet<N, 2>;
  M.build();
  const int q = 3;
  std::vector<Rec> R = mkRecs(scen, M.oral);
  const int c = M.oral;
  double fbar[16], abar[3][16], f2[16], a2[16];
  for (int k = 0; k < 16; ++k) {
    const bool o = k % 3 != 0;
    fbar[k] = o ? 1.0 + 0.1 * k : 0.0; f2[k] = o ? 0.7 - 0.03 * k : 0.0; a2[k] = o ? -0.4 + 0.02 * k : 0.0;
    for (int e = 0; e < q; ++e) abar[e][k] = o ? 0.3 - 0.05 * k + 0.1 * e : 0.0;
  }
  J pp[N]; for (int l = 0; l < N; ++l) pp[l] = pj<N, 2>(M.p[l], l);
  Amts<J> yp2, yk2; if (part < 2) recForward(M.d2, R, yp2, yk2);
  double ref[N] = {0};
  for (int k = 0; k < 16 && part < 2; ++k) {
    J C = yk2[k][c] / pp[1];
    for (int l = 0; l < N; ++l) {
      ref[l] += fbar[k] * C.g_[l] + f2[k] * C.g_[l];
      for (int e = 0; e < q; ++e) ref[l] += abar[e][k] * C.h_[J::at(l, ei[e])] * M.p[ei[e]];
      for (int e = 0; e < q; ++e) ref[l] += a2[k] * lam[e] * C.h_[J::at(l, ei[e])] * M.p[ei[e]];
    }
  }
  if (part == 1) return ref[0];
  if (part == 4) return 0;
  double pdv[N]; for (int l = 0; l < N; ++l) pdv[l] = M.p[l];
  Micro<double> mc = mkMicro<double>(M.ncmt, M.oral, pdv);
  const J *cc[6] = {&M.d2.mc.ka, &M.d2.mc.k10, &M.d2.mc.k12, &M.d2.mc.k21, &M.d2.mc.k13, &M.d2.mc.k31};
  double dk[3][6];
  for (int e = 0; e < q; ++e) for (int k = 0; k < 6; ++k) dk[e][k] = cc[k]->g_[ei[e]] * M.p[ei[e]];
  using JJ = jet<3, 1>;
  JJ pt[N];
  for (int l = 0; l < N; ++l) { pt[l] = JJ(M.p[l]); for (int e = 0; e < 3; ++e) if (ei[e] == l) pt[l].g_[e] = M.p[l]; }
  EigSys<JJ> esj; makeEig(mkMicro<JJ>(M.ncmt, M.oral, pt), esj);
  Z1Sys<NC> sy; typename Z1Sys<NC>::template Per<3> pe;
  zSetup<NC, 3>(esj, sy, pe);
  (void)mc; (void)dk;
  ZCache ch; Z1Tape<NC, 3> tp; zForward<NC, 3>(sy, pe, ch, R, tp);
  const double p1 = M.p[1];
  std::vector<double> sY(16), sU[3];
  for (int e = 0; e < q; ++e) sU[e].assign(16, 0.0);
  for (int k = 0; k < 16; ++k) {
    sY[k] = fbar[k] / p1;
    for (int e = 0; e < q; ++e) { sU[e][k] = abar[e][k] / p1; sY[k] += -abar[e][k] * (ei[e] == 1 ? p1 : 0.0) / (p1 * p1); }
  }
  EigBars<double> bars[4];
  zReverse<NC, 3>(sy, pe, R, tp, sY, sU, bars);
  double tot[N] = {0};
  for (int l = 0; l < N; ++l) for (int k = 0; k < 6; ++k) {
    const double *b0 = &bars[0].ka;
    tot[l] += b0[k] * cc[k]->g_[l];
    for (int e = 0; e < q; ++e) tot[l] += (&bars[1 + e].ka)[k] * cc[k]->h_[J::at(l, ei[e])] * M.p[ei[e]];
  }
  double expl = 0;
  const double ip = 1.0 / (p1 * p1);
  for (int k = 0; k < 16; ++k) expl += -fbar[k] * tp.yc[k] * ip;
  for (int e = 0; e < q; ++e) {
    double Sv = 0, Sg = 0;
    for (int k = 0; k < 16; ++k) { Sv += -abar[e][k] * tp.yc[k]; Sg += -abar[e][k] * tp.uc[k * 3 + e]; }
    expl += Sg * ip + Sv * (-2.0 * (ei[e] == 1 ? p1 : 0.0) / (p1 * p1 * p1));
  }
  tot[1] += expl;
  *err1 = 0;
  if (part == 5) return tot[0];
  // sweep 2 along lam: Q = 1 with E = sum lam E_e, U = sum lam U_e
  Z1Sys<NC> s2 = sy; typename Z1Sys<NC>::template Per<1> p2;
  for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) { p2.E[0][i][j] = 0; for (int e = 0; e < q; ++e) p2.E[0][i][j] += lam[e] * pe.E[e][i][j]; }
  Z1Tape<NC, 1> t2; t2.z = tp.z; t2.yc = tp.yc; t2.tb = tp.tb; t2.u.assign(16 * (NC + 1), 0.0); t2.uc.assign(16, 0.0);
  for (int k = 0; k < 16; ++k) { for (int i = 0; i <= NC; ++i) for (int e = 0; e < q; ++e) t2.u[k * (NC + 1) + i] += lam[e] * tp.u[(k * 3 + e) * (NC + 1) + i];
    for (int e = 0; e < q; ++e) t2.uc[k] += lam[e] * tp.uc[k * 3 + e]; }
  double g1l = 0; for (int e = 0; e < q; ++e) g1l += lam[e] * (ei[e] == 1 ? p1 : 0.0);
  std::vector<double> sY2(16), sU2[1]; sU2[0].assign(16, 0.0);
  for (int k = 0; k < 16; ++k) { sY2[k] = f2[k] / p1 - a2[k] * g1l / (p1 * p1); sU2[0][k] = a2[k] / p1; }
  EigBars<double> b2[2];
  zReverse<NC, 1>(s2, p2, R, t2, sY2, sU2, b2);
  double hl[N][6];
  for (int l = 0; l < N; ++l) for (int k = 0; k < 6; ++k) { hl[l][k] = 0; for (int e = 0; e < q; ++e) hl[l][k] += lam[e] * cc[k]->h_[J::at(l, ei[e])] * M.p[ei[e]]; }
  double tot1[N]; for (int l = 0; l < N; ++l) tot1[l] = tot[l];
  for (int l = 0; l < N; ++l) for (int k = 0; k < 6; ++k)
    tot[l] += (&b2[0].ka)[k] * cc[k]->g_[l] + (&b2[1].ka)[k] * hl[l][k];
  double e2 = 0;
  for (int k = 0; k < 16; ++k) e2 += -f2[k] * tp.yc[k] * ip - a2[k] * t2.uc[k] * ip + a2[k] * tp.yc[k] * (-1.0) * (-2.0 * g1l / (p1 * p1 * p1));
  tot[1] += e2;
  if (part == 2) return tot[0];
  double err = 0, err0 = 0;
  // sweep 1 alone against its own reference
  double r1[N] = {0};
  for (int k = 0; k < 16; ++k) { J C = yk2[k][c] / pp[1];
    for (int l = 0; l < N; ++l) { r1[l] += fbar[k] * C.g_[l]; for (int e = 0; e < q; ++e) r1[l] += abar[e][k] * C.h_[J::at(l, ei[e])] * M.p[ei[e]]; } }
  for (int l = 0; l < N; ++l) { err = std::fmax(err, relErr(tot[l], ref[l])); err0 = std::fmax(err0, relErr(tot1[l], r1[l])); }
  *err1 = err0;
  return err;
}

template <int N, int NC> void one(const char *nm, Model<N>& M, const int *ei, int scen) {
  const double lam[3] = {0.3, -0.5, 0.2};
  double e1, e12 = runZ<N, NC>(M, scen, ei, lam, 0, &e1);
  printf("%-14s scen %d  sweep1 %.2e  sweep1+2 %.2e\n", nm, scen, e1, e12);
}

int main(int argc, char **argv) {
  g_infC = 1;
  const int eta1[3] = {0, 1, 2}, eta2[3] = {0, 1, 4}, eta3[3] = {0, 1, 6};
  if (argc > 4) {  // timing: which part reps scen   (part 1 = fwd lanes only, 2 = z1 only is not separable: run all)
    const int which = atoi(argv[1]); g_part = atoi(argv[2]); int reps = atoi(argv[3]), sc = atoi(argv[4]); double s = 0, e1; const double lam[3] = {0.3, -0.5, 0.2};
    for (int r = 0; r < reps; ++r) {
      if (which == 1) { Model<3> M = {1, 1, {0.2, 10, 1.5}}; s += runZ<3, 1>(M, sc, eta1, lam, g_part, &e1); }
      else if (which == 2) { Model<5> M = {2, 1, {4, 40, 8, 80, 1}}; s += runZ<5, 2>(M, sc, eta2, lam, g_part, &e1); }
      else { Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, 1}}; s += runZ<7, 3>(M, sc, eta3, lam, g_part, &e1); }
    }
    printf("%g\n", s); return 0;
  }
  const double gaps[] = {0, 1e-8, 1e-4, 1e-1};
  for (int scen = 0; scen < 2; ++scen) {
    { Model<3> M = {1, 1, {0.2, 10, 0.03}}; one<3, 1>("P1 generic", M, eta1, scen); }
    { Model<5> M = {2, 1, {4, 40, 8, 80, 1}}; one<5, 2>("P2 generic", M, eta2, scen); }
    { Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, 1}}; one<7, 3>("P3 generic", M, eta3, scen); }
    for (double g : gaps) { Model<3> M = {1, 1, {0.2, 10, 0.02 * (1 + g)}}; one<3, 1>("P1 ka~k10", M, eta1, scen); }
    for (double g : gaps) { Model<7> M = {3, 1, {4, 40, 8, 80, 3, 3 / (0.1 * (1 + g)), 1}}; one<7, 3>("P3 k21~k31", M, eta3, scen); }
    for (double g : gaps) {
      double pp[7] = {4, 40, 8, 80, 1, 0, 0}; Micro<double> m0 = mkMicro<double>(2, 1, pp); double lam[3]; disposition(m0, lam);
      Model<5> M = {2, 1, {4, 40, 8, 80, lam[0] * (1 + g)}}; one<5, 2>("P2 ka=lam1", M, eta2, scen);
    }
    for (double g : gaps) {
      double pp[7] = {4, 40, 8, 80, 3, 200, 1}; Micro<double> m0 = mkMicro<double>(3, 1, pp); double lam[3]; disposition(m0, lam);
      Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, lam[1] * (1 + g)}}; one<7, 3>("P3 ka=lam2", M, eta3, scen);
    }
  }
  return 0;
}
