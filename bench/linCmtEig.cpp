// Eigenbasis Abar (linCmtEig.h) against the forward lanes of the kernel: gradient (a), FOCEi (b), ties
#define main revMain
#include "linCmtReverse.cpp"
#undef main
#include "linCmtEig.h"

template <int N, class J> void mapB(const EigBars<double>& b, const Micro<J>& m, double *pv) {
  const double bb[6] = {b.ka, b.k10, b.k12, b.k21, b.k13, b.k31};
  const J *c[6] = {&m.ka, &m.k10, &m.k12, &m.k21, &m.k13, &m.k31};
  for (int l = 0; l < N; ++l) { pv[l] = 0; for (int k = 0; k < 6; ++k) pv[l] += bb[k] * c[k]->g_[l]; }
}
template <int N> void mapT(const EigBars<jet<1, 1> >& b, const Micro<jet<N, 2> >& m, const int *ei, int e, const double *pp, double *tot) {
  const jet<1, 1> bb[6] = {b.ka, b.k10, b.k12, b.k21, b.k13, b.k31};
  const jet<N, 2> *c[6] = {&m.ka, &m.k10, &m.k12, &m.k21, &m.k13, &m.k31};
  for (int l = 0; l < N; ++l) for (int k = 0; k < 6; ++k)
    tot[l] += bb[k].g_[0] * c[k]->g_[l] + bb[k].v_ * c[k]->h_[jet<N, 2>::at(l, ei[e])] * pp[ei[e]];
}
template <int N> void mapV(const EigBars<jet<1, 1> >& b, const Micro<jet<N, 2> >& m, double *tot) {
  const jet<1, 1> bb[6] = {b.ka, b.k10, b.k12, b.k21, b.k13, b.k31};
  const jet<N, 2> *c[6] = {&m.ka, &m.k10, &m.k12, &m.k21, &m.k13, &m.k31};
  for (int l = 0; l < N; ++l) for (int k = 0; k < 6; ++k) tot[l] += bb[k].v_ * c[k]->g_[l];
}

// (a) first order: seeds on the central amounts
template <int N> double testEA(Model<N>& M, int scen) {
  M.build();
  if (g_part == 3) return 0;
  std::vector<Rec> R = mkRecs(scen, M.oral);
  Amts<jet<N, 1> > yp, yk;
  if (g_part != 2) recForward(M.d1, R, yp, yk);
  Amts<double> wt = weights<double>(0, M.oral, 1.0, 0, nullptr);
  double ref[N] = {0};
  if (g_part != 2) for (int k = 0; k < 16; ++k) for (int i = 0; i < MS; ++i) for (int l = 0; l < N; ++l) ref[l] += wt[k][i] * yk[k][i].g_[l];
  if (g_part == 1) return ref[0];
  double pd_[N]; for (int l = 0; l < N; ++l) pd_[l] = M.p[l];
  Micro<double> mc = mkMicro<double>(M.ncmt, M.oral, pd_);
  EigSys<double> es; makeEig(mc, es);
  EigCache<double> ch; std::vector<double> w, sc(16), sd(16, 0.0);
  for (int k = 0; k < 16; ++k) sc[k] = wt[k][M.oral];
  eigForward(es, ch, R, w);
  EigBars<double> b; eigReverse(es, ch, R, w, sc, sd, b);
  double pv[N]; mapB<N>(b, M.d1.mc, pv);
  double e = 0;
  for (int l = 0; l < N; ++l) e = std::fmax(e, std::fabs(pv[l] - ref[l]) / std::fmax(1.0, std::fabs(ref[l])));
  return e;
}

// (b) FOCEi: f sweep (double) + one jet<1,1> sweep per eta (eigenbasis everywhere)
template <int N> double testEB(Model<N>& M, int scen, int q, const int *etaIdx) {
  M.build();
  if (g_part == 3) return 0;
  std::vector<Rec> R = mkRecs(scen, M.oral);
  const int c = M.oral;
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
  double tot[N] = {0}, pdv[N]; for (int l = 0; l < N; ++l) pdv[l] = M.p[l];
  Micro<double> mc = mkMicro<double>(M.ncmt, M.oral, pdv);
  EigSys<double> es; makeEig(mc, es);
  EigCache<double> ch; std::vector<double> w, sc(16), sd(16, 0.0);
  std::vector<double> yc0;
  eigForward(es, ch, R, w, &yc0);
  double expl = 0;
  for (int k = 0; k < 16; ++k) { sc[k] = fbar[k] / M.p[1]; expl += -fbar[k] * 0.0; }
  for (int k = 0; k < 16; ++k) expl += -fbar[k] * yc0[k] / (M.p[1] * M.p[1]);
  EigBars<double> b0; eigReverse(es, ch, R, w, sc, sd, b0);
  double pv[N]; mapB<N>(b0, M.d1.mc, pv);
  for (int l = 0; l < N; ++l) tot[l] += pv[l];
  tot[1] += expl;
  for (int e = 0; e < q; ++e) {
    jet<1, 1> pt[N]; for (int l = 0; l < N; ++l) pt[l] = pd(M.p[l], l == etaIdx[e] ? M.p[l] : 0.0);
    Micro<jet<1, 1> > mt = mkMicro<jet<1, 1> >(M.ncmt, M.oral, pt);
    EigSys<jet<1, 1> > et; makeEig(mt, et);
    EigCache<jet<1, 1> > cht; std::vector<jet<1, 1> > wt, st(16), sdt(16, jet<1, 1>(0.0));
    std::vector<jet<1, 1> > ykt;
    eigForward(et, cht, R, wt, &ykt);
    jet<1, 1> exT = 0.0;
    for (int k = 0; k < 16; ++k) { st[k] = abar[e][k] / pt[1]; exT = exT + (-abar[e][k]) * ykt[k] / (pt[1] * pt[1]); }
    EigBars<jet<1, 1> > bt; eigReverse(et, cht, R, wt, st, sdt, bt);
    mapT<N>(bt, M.d2.mc, etaIdx, e, M.p, tot);
    tot[1] += exT.g_[0];
  }
  double err = 0;
  for (int l = 0; l < N; ++l) err = std::fmax(err, std::fabs(tot[l] - ref[l]) / std::fmax(1.0, std::fabs(ref[l])));
  return err;
}


// (b) FOCEi in ONE sweep: operator tables once as jet<3,1>, costate Co<3> (linCmtAdjLean.h)
template <int N> double testEC(Model<N>& M, int scen, const int *etaIdx) {
  using J = jet<3, 1>;
  M.build();
  if (g_part == 3) return 0;
  const int q = 3;
  std::vector<Rec> R = mkRecs(scen, M.oral);
  const int c = M.oral;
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
  EigSys<J> es; makeEig(mkMicro<J>(M.ncmt, M.oral, pt), es);
  EigCache<J> ch; std::vector<J> w, yc;
  eigForward(es, ch, R, w, &yc);
  std::vector<Co<3> > sc(16), sd(16); const double p1 = M.p[1];
  for (int k = 0; k < 16; ++k) { coZero(sd[k]); Co<3>& x = sc[k]; coZero(x); x.v[0] = fbar[k] / p1;
    for (int e = 0; e < 3; ++e) { x.v[e + 1] = abar[e][k] / p1; x.t[e] = -abar[e][k] * pt[1].g_[e] / (p1 * p1); } }
  EigBars<Co<3> > b; eigReverse(es, ch, R, w, sc, sd, b);
  double tot[N] = {0};
  const Co<3> *bb[6] = {&b.ka, &b.k10, &b.k12, &b.k21, &b.k13, &b.k31};
  const jet<N, 2> *cc[6] = {&M.d2.mc.ka, &M.d2.mc.k10, &M.d2.mc.k12, &M.d2.mc.k21, &M.d2.mc.k13, &M.d2.mc.k31};
  for (int k = 0; k < 6; ++k) addCo<3, N>(*bb[k], *cc[k], etaIdx, M.p, tot);
  double expl = 0;
  for (int k = 0; k < 16; ++k) expl += -fbar[k] * yc[k].v_ / (p1 * p1);
  tot[1] += expl;
  const J ip = 1.0 / (pt[1] * pt[1]);
  for (int e = 0; e < 3; ++e) { J S = 0.0; for (int k = 0; k < 16; ++k) S = S + (-abar[e][k]) * yc[k]; tot[1] += (S * ip).g_[e]; }
  double err = 0;
  for (int l = 0; l < N; ++l) err = std::fmax(err, std::fabs(tot[l] - ref[l]) / std::fmax(1.0, std::fabs(ref[l])));
  return err;
}

static void runCase(const char *nm, int which, double gap, int scen) {
  const int eta1[3] = {0, 1, 2}, eta2[3] = {0, 1, 4}, eta3[3] = {0, 1, 6};
  if (which == 0) { Model<3> M = {1, 1, {0.2, 10, 0.02 * (1 + gap)}}; printf("%-14s gap %.0e scen %d (a) %.2e (b) %.2e (Co) %.2e\n", nm, gap, scen, testEA<3>(M, scen), testEB<3>(M, scen, 3, eta1), testEC<3>(M, scen, eta1)); }
  else if (which == 2) { Model<5> M = {2, 1, {4, 40, 8, 80, 1}}; printf("%-14s gap %.0e scen %d (a) %.2e (b) %.2e (Co) %.2e\n", nm, gap, scen, testEA<5>(M, scen), testEB<5>(M, scen, 3, eta2), testEC<5>(M, scen, eta2)); }
  else if (which == 3) { Model<7> M = {3, 1, {4, 40, 8, 80, 3, 3 / (0.1 * (1 + gap)), 1}}; printf("%-14s gap %.0e scen %d (a) %.2e (b) %.2e (Co) %.2e\n", nm, gap, scen, testEA<7>(M, scen), testEB<7>(M, scen, 3, eta3), testEC<7>(M, scen, eta3)); }
  else if (which == 5 || which == 6) {  // ka coincides with an elimination rate (P2: the slow one, P3: the middle one)
    const int n = which == 5 ? 5 : 7; double pp[7] = {4, 40, 8, 80, 1, 0, 0};
    if (which == 6) { pp[4] = 3; pp[5] = 200; pp[6] = 1; }
    Micro<double> m0 = mkMicro<double>(which == 5 ? 2 : 3, 1, pp); double lam[3]; disposition(m0, lam);
    const double ka = lam[which == 5 ? 0 : 1] * (1 + gap); pp[n - 1] = ka;
    if (which == 5) { Model<5> M = {2, 1, {4, 40, 8, 80, ka}}; printf("%-14s gap %.0e scen %d (a) %.2e (b) %.2e (Co) %.2e\n", nm, gap, scen, testEA<5>(M, scen), testEB<5>(M, scen, 3, eta2), testEC<5>(M, scen, eta2)); }
    else { Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, ka}}; printf("%-14s gap %.0e scen %d (a) %.2e (b) %.2e (Co) %.2e\n", nm, gap, scen, testEA<7>(M, scen), testEB<7>(M, scen, 3, eta3), testEC<7>(M, scen, eta3)); }
  }
  else if (which == 4) { Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, 0.1 * (1 + gap)}}; printf("%-14s gap %.0e scen %d (a) %.2e (b) %.2e (Co) %.2e\n", nm, gap, scen, testEA<7>(M, scen), testEB<7>(M, scen, 3, eta3), testEC<7>(M, scen, eta3)); }
}
int main(int argc, char **argv) {
  g_infC = 1;
  if (argc > 4) {  // timing: which q part reps scen
    const int which = atoi(argv[1]), q = atoi(argv[2]); g_part = atoi(argv[3]); int reps = atoi(argv[4]), sc = argc > 5 ? atoi(argv[5]) : 0; double s = 0;
    const int eta1[3] = {0, 1, 2}, eta2[3] = {0, 1, 4}, eta3[3] = {0, 1, 6};
    for (int r = 0; r < reps; ++r) {
      if (which == 1) { Model<3> M = {1, 1, {0.2, 10, 1.5}}; s += q ? (q == 2 ? testEC<3>(M, sc, eta1) : testEB<3>(M, sc, 3, eta1)) : testEA<3>(M, sc); }
      else if (which == 2) { Model<5> M = {2, 1, {4, 40, 8, 80, 1}}; s += q ? (q == 2 ? testEC<5>(M, sc, eta2) : testEB<5>(M, sc, 3, eta2)) : testEA<5>(M, sc); }
      else { Model<7> M = {3, 1, {4, 40, 8, 80, 3, 200, 1}}; s += q ? (q == 2 ? testEC<7>(M, sc, eta3) : testEB<7>(M, sc, 3, eta3)) : testEA<7>(M, sc); }
    }
    printf("%g\n", s); return 0;
  }
  const double gaps[] = {0, 1e-8, 1e-6, 1e-4, 1e-1};
  for (int scen = 0; scen < 2; ++scen) {
    runCase("P1 generic", 0, 0.5, scen); runCase("P2 generic", 2, 0, scen);
    for (double g : gaps) runCase("P1 ka~k10", 0, g, scen);
    for (double g : gaps) runCase("P3 k21~k31", 3, g, scen);
    for (double g : gaps) runCase("P2 ka=lam1", 5, g, scen);
    for (double g : gaps) runCase("P3 ka=lam2", 6, g, scen);
  }
  return 0;
}
