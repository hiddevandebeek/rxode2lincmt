// Coverage of the eigenbasis operator (linCmtEig.h): depot infusion, ss records, dose / rate / event-time bars,
// IV-only models; every number against the forward lanes of the kernel (linCmtReverse.h)
#define main revMain
#include "linCmtReverse.cpp"
#undef main
#include "linCmtEig.h"

static double g_worst = 0;
static int g_failCount = 0;
static double relE(double a, double b) { return std::fabs(a - b) / std::fmax(1e-3, std::fabs(b)); }

template <int N, class J> void mapB(const EigBars<double>& b, const Micro<J>& m, double *pv) {
  const double bb[6] = {b.ka, b.k10, b.k12, b.k21, b.k13, b.k31};
  const J *c[6] = {&m.ka, &m.k10, &m.k12, &m.k21, &m.k13, &m.k31};
  for (int l = 0; l < N; ++l) { pv[l] = 0; for (int k = 0; k < 6; ++k) pv[l] += bb[k] * c[k]->g_[l]; }
}
// seeds (central amount after record k): none where an event (dose, infusion start / stop) sits at the record end
static std::vector<double> mkSeeds(const std::vector<Rec>& R, int q, int e) {
  std::vector<double> s(R.size(), 0.0);
  for (size_t k = 0; k < R.size(); ++k) {
    bool ev = k + 1 < R.size() && (R[k + 1].amt != 0.0 || R[k + 1].ss != 0 ||
              ((R[k + 1].rd + R[k + 1].rc != 0.0) != (R[k].rd + R[k].rc != 0.0)));
    if (!ev && k % 3 != 0) s[k] = q == 0 ? 1.0 + 0.1 * k : (0.3 - 0.05 * k + 0.1 * e);
  }
  return s;
}
// scenarios
static std::vector<Rec> mkR(int sc, int oral) {
  const double ev[] = {0, 1, 3, 6, 24, 25, 27, 30, 48, 49, 52, 72, 73, 76, 96, 97, 100};
  const bool dose[] = {1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0};
  std::vector<Rec> R;
  for (int k = 0; k < 16; ++k) {
    Rec r = {ev[k + 1] - ev[k], 0, 0, 0, 24, 0, dose[k] ? 500.0 : 0.0, 0};
    if (sc == 0 && oral && (k == 4 || k == 11)) r.cmt = 1;                        // bolus: depot and central
    if (sc == 1 && k >= 4 && k < 8) (oral ? r.rd : r.rc) = 40.0;                // infusion into the depot
    if (sc == 1 && k == 9) { r.rc = 30.0; if (oral) r.rd = 12.0; }                // both at once
    if (sc == 2 && k >= 4 && k < 7) r.rc = 25.0;                                 // central infusion
    if (sc == 3 && k == 0) { r.ss = 1; r.tau = 24; r.cmt = 0; }                  // ss bolus
    if (sc == 3 && k == 8) { r.ss = 1; r.tau = 12; r.cmt = oral ? 1 : 0; }
    if (sc == 4 && k == 0) { r.ss = 2; r.tau = 24; r.tinf = 2; r.dt = 1; (oral ? r.rd : r.rc) = 60; r.amt = 0; }
    if (sc == 4 && k == 8) { r.ss = 2; r.tau = 24; r.tinf = 3; r.dt = 1; r.rc = 20; if (oral) r.rd = 15; r.amt = 0; }
    if (sc == 5 && k == 0) { r.ss = 3; (oral ? r.rd : r.rc) = 20; r.amt = 0; }
    if (sc == 5 && k == 11) { r.ss = 3; r.rc = 7; if (oral) r.rd = 5; r.amt = 0; }
    R.push_back(r);
  }
  return R;
}
static const char *scn[] = {"bolus", "inf depot", "inf cent", "ss bolus", "ss inf", "ss inf-inf"};

template <int N> struct Cs { int ncmt, oral; double p[N]; };

template <class J> static void ad(const Micro<J>& m, int cmt, double a, double *v) {   // A d in the amounts (depot, central, p2, p3)
  for (int i = 0; i < 4; ++i) v[i] = 0;
  const int c = m.oral;
  if (m.oral && cmt == 0) { v[0] = -val(m.ka) * a; v[1] = val(m.ka) * a; return; }
  v[c] = -(val(m.k10) + val(m.k12) + val(m.k13)) * a;
  if (m.ncmt > 1) v[c + 1] = val(m.k12) * a;
  if (m.ncmt > 2) v[c + 2] = val(m.k13) * a;
}
// objective of the records with an injected amount vector at the start of record k0 (forward lane, double)
static double objInj(const Disp<double>& dd, std::vector<Rec> R, const std::vector<double>& sd, int k0, const double *vec) {
  const int n = dd.mc.oral + dd.mc.ncmt, c = dd.mc.oral;
  double y[MS], z[MS], o = 0;
  for (int i = 0; i < n; ++i) y[i] = 0;
  for (size_t k = 0; k < R.size(); ++k) {
    recStart(dd, R[k], y);
    if ((int)k == k0) for (int i = 0; i < n; ++i) y[i] += vec[i];
    propagate(dd, y, R[k].rd, R[k].rc, R[k].dt, z);
    for (int i = 0; i < n; ++i) y[i] = z[i];
    o += sd[k] * y[c];
  }
  return o;
}
static std::vector<Rec> only(const std::vector<Rec>& R, int k, int what) {  // 0 amt, 1 rc, 2 rd of record k alone
  std::vector<Rec> Q = R;
  for (size_t i = 0; i < Q.size(); ++i) {
    if ((int)i != k) { Q[i].amt = 0; Q[i].rd = Q[i].rc = 0; }
    else { if (what != 0) Q[i].amt = 0; if (what != 1) Q[i].rc = 0; if (what != 2) Q[i].rd = 0; }
  }
  return Q;
}

template <int N> void cov(const char *nm, Cs<N> cs, int sc, const int *eta) {
  Model<N> M = {cs.ncmt, cs.oral, {0}};
  for (int l = 0; l < N; ++l) M.p[l] = cs.p[l];
  M.build();
  const int c = M.oral;
  std::vector<Rec> R = mkR(sc, M.oral);
  const int nr = R.size();
  std::vector<double> sd0 = mkSeeds(R, 0, 0);
  // (a) first order gradient
  Amts<jet<N, 1> > yp, yk; recForward(M.d1, R, yp, yk);
  double ref[N] = {0};
  for (int k = 0; k < nr; ++k) for (int l = 0; l < N; ++l) ref[l] += sd0[k] * yk[k][c].g_[l];
  Micro<double> mc = mkMicro<double>(M.ncmt, M.oral, M.p);
  EigSys<double> es; makeEig(mc, es);
  EigCache<double> ch; std::vector<double> w, sdz(nr, 0.0);
  eigForward(es, ch, R, w);
  EigBars<double> b; std::vector<EigRecBar<double, double> > rb;
  eigReverse(es, ch, R, w, sd0, sdz, b, &rb);
  double pv[N]; mapB<N>(b, M.d1.mc, pv);
  double eA = 0; for (int l = 0; l < N; ++l) eA = std::fmax(eA, relE(pv[l], ref[l]) * (std::fabs(ref[l]) > 1e-9 * std::fabs(ref[0]) + 1e-300));
  // dose, rate bars against the isolated records
  Disp<double> dd; makeDisp(dd, mc);
  double eD = 0, eR = 0, eE = 0;
  const std::vector<double> sdr = sd0;
  for (int k = 0; k < nr; ++k) {
    Amts<double> a1, a2;
    auto obj = [&](const std::vector<Rec>& Q) { recForward(dd, Q, a1, a2); double o = 0; for (int i = 0; i < nr; ++i) o += sdr[i] * a2[i][c]; return o; };
    if (R[k].amt != 0) eD = std::fmax(eD, relE(rb[k].dose * R[k].amt, obj(only(R, k, 0)) / 1.0 * (1.0)) ) , (void)0;
    if (R[k].rc != 0) eR = std::fmax(eR, relE(rb[k].rc * R[k].rc, obj(only(R, k, 1))));
    if (R[k].rd != 0) eR = std::fmax(eR, relE(rb[k].rd * R[k].rd, obj(only(R, k, 2))));
  }
  // event-time bars: lag of a bolus, infusion start / stop (injection of -A d, -b, +b)
  std::vector<Rec> R0 = R; for (auto& r : R0) { r.amt = 0; r.rd = r.rc = 0; }
  for (int k = 0; k < nr; ++k) {
    double v[4];
    if (R[k].ss == 0 && R[k].amt != 0) {
      ad(mc, R[k].cmt, R[k].amt, v); for (int i = 0; i < 4; ++i) v[i] = -v[i];
      eE = std::fmax(eE, relE(rb[k].lag, objInj(dd, R0, sd0, k, v)));
    }
    if (R[k].ss == 0 && (R[k].rd != 0 || R[k].rc != 0) && k > 0 && R[k - 1].rd == 0 && R[k - 1].rc == 0) {
      for (int i = 0; i < 4; ++i) v[i] = 0; if (M.oral) v[0] = -R[k].rd; v[c] = -R[k].rc;
      eE = std::fmax(eE, relE(rb[k].start, objInj(dd, R0, sd0, k, v)));
    }
    if ((R[k].rd != 0 || R[k].rc != 0) && R[k].ss == 0 && k + 1 < nr && R[k + 1].rd == 0 && R[k + 1].rc == 0) {
      for (int i = 0; i < 4; ++i) v[i] = 0; if (M.oral) v[0] = R[k].rd; v[c] = R[k].rc;
      eE = std::fmax(eE, relE(rb[k].stop, objInj(dd, R0, sd0, k + 1, v)));
    }
  }
  // (Co) FOCEi in one sweep, with the lag / start / stop bars (second-order reads)
  using J = jet<3, 1>;
  jet<N, 2> pp[N]; for (int l = 0; l < N; ++l) pp[l] = pj<N, 2>(M.p[l], l);
  Amts<jet<N, 2> > yp2, yk2; recForward(M.d2, R, yp2, yk2);
  std::vector<double> fb = mkSeeds(R, 0, 0); std::vector<double> ab[3]; for (int e = 0; e < 3; ++e) ab[e] = mkSeeds(R, 1, e);
  double ref2[N] = {0};
  for (int k = 0; k < nr; ++k) for (int l = 0; l < N; ++l) {
    ref2[l] += fb[k] * yk2[k][c].g_[l];
    for (int e = 0; e < 3; ++e) ref2[l] += ab[e][k] * yk2[k][c].h_[jet<N, 2>::at(l, eta[e])] * M.p[eta[e]];
  }
  J pt[N]; for (int l = 0; l < N; ++l) { pt[l] = J(M.p[l]); for (int e = 0; e < 3; ++e) if (eta[e] == l) pt[l].g_[e] = M.p[l]; }
  EigSys<J> ej; makeEig(mkMicro<J>(M.ncmt, M.oral, pt), ej);
  EigCache<J> chj; std::vector<J> wj;
  eigForward(ej, chj, R, wj);
  std::vector<Co<3> > scs(nr), sds(nr);
  for (int k = 0; k < nr; ++k) { coZero(sds[k]); coZero(scs[k]); scs[k].v[0] = fb[k]; for (int e = 0; e < 3; ++e) scs[k].v[e + 1] = ab[e][k]; }
  EigBars<Co<3> > bc; std::vector<EigRecBar<J, Co<3> > > rbc;
  eigReverse(ej, chj, R, wj, scs, sds, bc, &rbc);
  double tot[N] = {0};
  const Co<3> *bb[6] = {&bc.ka, &bc.k10, &bc.k12, &bc.k21, &bc.k13, &bc.k31};
  const jet<N, 2> *cc[6] = {&M.d2.mc.ka, &M.d2.mc.k10, &M.d2.mc.k12, &M.d2.mc.k21, &M.d2.mc.k13, &M.d2.mc.k31};
  for (int k = 0; k < 6; ++k) addCo<3, N>(*bb[k], *cc[k], eta, M.p, tot);
  double eC = 0; for (int l = 0; l < N; ++l) eC = std::fmax(eC, relE(tot[l], ref2[l]) * (std::fabs(ref2[l]) > 1e-9 * std::fabs(ref2[0]) + 1e-300));
  // second-order lag read: jet response of the injected -A d
  double eL = 0;
  Disp<jet<N, 2> > &d2 = M.d2;
  for (int k = 0; k < nr; ++k) if (R[k].ss == 0 && R[k].amt != 0) {
    double v[4]; ad(M.d2.mc, R[k].cmt, R[k].amt, v);   // value part only; the jet part below
    jet<N, 2> a = R[k].amt; (void)a; (void)d2; (void)v;
    const jet<N, 2>& ka = M.d2.mc.ka;
    jet<N, 2> vj[4]; for (int i = 0; i < 4; ++i) vj[i] = 0.0;
    const jet<N, 2> am = jet<N, 2>(R[k].amt);
    if (M.oral && R[k].cmt == 0) { vj[0] = ka * am; vj[1] = -(ka * am); }
    else { vj[c] = (M.d2.mc.k10 + M.d2.mc.k12 + M.d2.mc.k13) * am; if (M.ncmt > 1) vj[c + 1] = -(M.d2.mc.k12 * am); if (M.ncmt > 2) vj[c + 2] = -(M.d2.mc.k13 * am); }
    std::vector<Rec> Z = R0; Amts<jet<N, 2> > a1, a2;
    // forward lane of the injected vector: the same propagation, jets
    jet<N, 2> y[MS], z[MS]; double lr = 0, lr2 = 0;
    const int n = M.oral + M.ncmt;
    for (int i = 0; i < n; ++i) y[i] = 0.0;
    for (int kk = 0; kk < nr; ++kk) {
      if (R[kk].ss != 0) for (int i = 0; i < n; ++i) y[i] = 0.0;
      if (kk == k) for (int i = 0; i < n; ++i) y[i] += vj[i];
      propagate(M.d2, y, 0.0, 0.0, Z[kk].dt, z);
      for (int i = 0; i < n; ++i) y[i] = z[i];
      lr += fb[kk] * y[c].v_;
      for (int e = 0; e < 3; ++e) lr += ab[e][kk] * y[c].g_[eta[e]] * M.p[eta[e]];
    }
    (void)lr2;
    const Co<3>& L = rbc[k].lag; double rd = L.v[0]; for (int e = 0; e < 3; ++e) rd += L.t[e];
    eL = std::fmax(eL, relE(rd, lr));
  }
  const double worst = std::fmax(std::fmax(eA, eC), std::fmax(std::fmax(eD, eR), std::fmax(eE, eL)));
  g_worst = std::fmax(g_worst, worst);
  if (worst > 1e-13) ++g_failCount;
  printf("%-10s %-10s grad %.1e FOCEi-Co %.1e dose %.1e rate %.1e event %.1e lag-Co %.1e\n", nm, scn[sc], eA, eC, eD, eR, eE, eL);
}

#ifndef COV_NO_MAIN
int main(int argc, char **argv) {
  (void)argc; (void)argv;
  const int e1[3] = {0, 1, 2}, e2[3] = {0, 1, 4}, e3[3] = {0, 1, 6}, i1[3] = {0, 1, 1}, i2[3] = {0, 1, 2}, i3[3] = {0, 1, 4};
  for (int sc = 0; sc < 6; ++sc) {
    cov<3>("P1", {1, 1, {2, 10, 1.5}}, sc, e1);
    cov<5>("P2", {2, 1, {4, 40, 8, 80, 1}}, sc, e2);
    cov<7>("P3", {3, 1, {4, 40, 8, 80, 3, 200, 1}}, sc, e3);
    cov<2>("IV P1", {1, 0, {2, 10}}, sc, i1);
    cov<4>("IV P2", {2, 0, {4, 40, 8, 80}}, sc, i2);
    cov<6>("IV P3", {3, 0, {4, 40, 8, 80, 3, 200}}, sc, i3);
    cov<3>("P1 ka=k10", {1, 1, {2, 10, 0.2}}, sc, e1);
    cov<7>("P3 k21=k31", {3, 1, {4, 40, 8, 80, 3, 30, 1}}, sc, e3);
    { double pp[5] = {4, 40, 8, 80, 1}; Micro<double> m0 = mkMicro<double>(2, 1, pp); double lam[3]; disposition(m0, lam);
      cov<5>("P2 ka=lam1", {2, 1, {4, 40, 8, 80, lam[0]}}, sc, e2); }
  }
  printf("worst %.2e cases above 1e-13: %d\n", g_worst, g_failCount);
  return 0;
}
#endif
