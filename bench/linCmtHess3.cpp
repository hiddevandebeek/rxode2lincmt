// third-order reads of the one modal kernel: jet<N, 3, NE> (third order only where a direction is one of the
// NE eta-dependent parameters) against central differences of the second-order jet; instruction cost against
// today's jet<N, 2>.  usage: linCmtHess3 [model 1|2|3] ; or  linCmtHess3 model scen part reps (callgrind)
#include <Eigen/Core>
#include "linCmtJet.h"
#include "linCmtKernel.h"
#include <array>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <cmath>
using namespace stan::math;
using namespace lck;

struct Rec { double dt, rd, rc; int ss; double tau, tinf, amt; int cmt; };
template <class T> using Amts = std::vector<std::array<T, MS> >;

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
template <class T> void recStart(const Disp<T>& dp, const Rec& r, T *y) {
  const int n = dp.mc.oral + dp.mc.ncmt;
  T d[MS];
  for (int i = 0; i < n; ++i) d[i] = i == r.cmt ? r.amt : 0.0;
  if (r.ss == 1) ssBolus(dp, d, r.tau, y);
  else if (r.ss == 2) ssInfusion(dp, r.rd, r.rc, r.tinf, r.tau, y);
  else if (r.ss == 3) ssInfinite(dp.mc, r.rd, r.rc, y);
  else for (int i = 0; i < n; ++i) y[i] += d[i];
}
template <class T> void recForward(const Disp<T>& dp, const std::vector<Rec>& R, Amts<T>& yk) {
  const int n = dp.mc.oral + dp.mc.ncmt;
  T y[MS], z[MS];
  for (int i = 0; i < n; ++i) y[i] = 0.0;
  yk.resize(R.size());
  for (size_t k = 0; k < R.size(); ++k) {
    recStart(dp, R[k], y);
    propagate(dp, y, R[k].rd, R[k].rc, R[k].dt, z);
    for (int i = 0; i < n; ++i) y[i] = yk[k][i] = z[i];
  }
}
static std::vector<Rec> mkRecs(int scen, int oral) {
  const double ev[] = {0, 1, 3, 6, 24, 25, 27, 30, 48, 49, 52, 72, 73, 76, 96, 97, 100};
  const bool dose[] = {1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0};
  std::vector<Rec> R;
  for (int k = 0; k < 16; ++k) {
    Rec r = {ev[k + 1] - ev[k], 0, 0, 0, 24, 0, dose[k] ? 500.0 : 0.0, 0};
    if (scen >= 1 && k >= 4 && k < 8) { (oral ? r.rd : r.rc) = 40.0; }
    if (scen >= 2 && k == 0) { r.ss = 1; r.tau = 24; }
    if (scen >= 2 && k == 8) { r.ss = 2; r.tau = 24; r.tinf = 2.0; r.rc = 250.0; r.rd = 0; r.dt = 1.0; }
    if (scen >= 3 && k == 11) { r.ss = 3; r.rc = 20.0; r.rd = 0; }
    R.push_back(r);
  }
  return R;
}

// lane of parameter l: the NE eta-dependent ones first
template <int N, int NE> struct Lanes {
  int lane[N];
  Lanes(const int *eta) {
    int c = 0;
    for (int e = 0; e < NE; ++e) lane[eta[e]] = c++;
    for (int l = 0; l < N; ++l) { bool isE = false; for (int e = 0; e < NE; ++e) isE |= eta[e] == l; if (!isE) lane[l] = c++; }
  }
};
template <int N, int O, int NE, class L> Disp<jet<N, O, NE> > build(int ncmt, int oral, const double *p, const L& ln, const double *shift = nullptr) {
  jet<N, O, NE> a[N];
  for (int l = 0; l < N; ++l) { a[l] = jet<N, O, NE>(p[l] + (shift ? shift[l] : 0.0)); a[l].g_[ln.lane[l]] = 1.0; }
  Disp<jet<N, O, NE> > d;
  makeDisp(d, mkMicro<jet<N, O, NE> >(ncmt, oral, a));
  return d;
}
// the observed value of one record: the amounts and the central concentration
template <class J> static J obs(const std::array<J, MS>& y, int i, const J& V) { return i < 0 ? y[0] / V : y[i]; }

struct Err { double e3 = 0, e2 = 0, e1 = 0, scale = 0; int n = 0, pruned = 0; };

template <int N, int NE> Err check(int ncmt, int oral, const double *p, const int *eta, int scen) {
  Lanes<N, NE> ln(eta);
  std::vector<Rec> R = mkRecs(scen, oral);
  Amts<jet<N, 3, NE> > y3; Amts<jet<N, 2> > y2;
  Disp<jet<N, 3, NE> > d3 = build<N, 3, NE>(ncmt, oral, p, ln);
  Disp<jet<N, 2> > d2 = build<N, 2, 0>(ncmt, oral, p, ln);
  recForward(d3, R, y3); recForward(d2, R, y2);
  const int nam = oral + ncmt;
  Err E;
  // first/second order against jet2 (same lanes)
  for (int i = 0; i < nam; ++i) {  // errors relative to the largest value of the amount over the records
    double sv = 0, sg = 0, sh = 0;
    for (size_t k = 0; k < R.size(); ++k) {
      sv = std::fmax(sv, std::fabs(y2[k][i].v_));
      for (int l = 0; l < N; ++l) sg = std::fmax(sg, std::fabs(y2[k][i].g_[l]));
      for (int l = 0; l < jet<N, 2>::NH; ++l) sh = std::fmax(sh, std::fabs(y2[k][i].h_[l]));
    }
    for (size_t k = 0; k < R.size(); ++k) {
      const auto& a = y3[k][i]; const auto& b = y2[k][i];
      E.e1 = std::fmax(E.e1, std::fabs(a.v_ - b.v_) / sv);
      for (int l = 0; l < N; ++l) E.e1 = std::fmax(E.e1, std::fabs(a.g_[l] - b.g_[l]) / sg);
      for (int l = 0; l < jet<N, 2>::NH; ++l) E.e2 = std::fmax(E.e2, std::fabs(a.h_[l] - b.h_[l]) / sh);
    }
  }
  // the pruned second-order jet: the kept slots are bit for bit the full jet's
  Amts<jet<N, 2, NE> > yq;
  Disp<jet<N, 2, NE> > dq = build<N, 2, NE>(ncmt, oral, p, ln);
  recForward(dq, R, yq);
  E.pruned = 0;
  for (size_t k = 0; k < R.size(); ++k) for (int i = 0; i < nam; ++i) {
    const auto& a = yq[k][i]; const auto& b = y2[k][i];
    if (a.v_ != b.v_) E.pruned++;
    for (int l = 0; l < N; ++l) E.pruned += a.g_[l] != b.g_[l];
    for (int l = 0; l < jet<N, 2, NE>::NH; ++l) E.pruned += a.h_[l] != b.h_[l];
  }
  // third order: central differences (Richardson) of the jet2 Hessian along each eta-dependent parameter
  const double hf[2] = {2e-3, 1e-3};
  for (int e = 0; e < NE; ++e) {
    const int c = eta[e];
    std::vector<Amts<jet<N, 2> > > dif(2);
    for (int r = 0; r < 2; ++r) {
      double sh[N] = {0}; sh[c] = hf[r] * p[c];
      Amts<jet<N, 2> > yp, ym;
      sh[c] = hf[r] * p[c]; Disp<jet<N, 2> > dp = build<N, 2, 0>(ncmt, oral, p, ln, sh); recForward(dp, R, yp);
      sh[c] = -hf[r] * p[c]; Disp<jet<N, 2> > dm = build<N, 2, 0>(ncmt, oral, p, ln, sh); recForward(dm, R, ym);
      dif[r].resize(R.size());
      for (size_t k = 0; k < R.size(); ++k) for (int i = 0; i < nam; ++i) {
        jet<N, 2> t = yp[k][i]; // (H(+h) - H(-h)) / 2h stored in h_
        for (int l = 0; l < jet<N, 2>::NH; ++l) t.h_[l] = (yp[k][i].h_[l] - ym[k][i].h_[l]) / (2 * hf[r] * p[c]);
        dif[r][k][i] = t;
      }
    }
    double S[MS] = {0};  // scale of each amount's third derivatives over all records
    for (size_t k = 0; k < R.size(); ++k) for (int i = 0; i < nam; ++i)
      for (int l = 0; l < jet<N, 3, NE>::NT; ++l) S[i] = std::fmax(S[i], std::fabs(y3[k][i].t_[l]));
    for (size_t k = 0; k < R.size(); ++k) for (int i = 0; i < nam; ++i) {
      const double smax = S[i];
      for (int a = 0; a < N; ++a) for (int b = a; b < N; ++b) {
        const int s = Tri3<N, NE>::find(ln.lane[a], ln.lane[b], ln.lane[c]);
        const double t = y3[k][i].t_[s];
        const int at = jet<N, 2>::at(ln.lane[a], ln.lane[b]);
        const double ref = (4 * dif[1][k][i].h_[at] - dif[0][k][i].h_[at]) / 3;
        const double er = std::fabs(t - ref) / (smax + 1e-300);
        if (er > E.e3 && getenv("H3DBG")) fprintf(stderr, "rec %d amt %d eta %d (%d,%d): t %.8g ref %.8g\n", (int)k, i, c, a, b, t, ref);
        E.e3 = std::fmax(E.e3, er);
        E.scale = std::fmax(E.scale, std::fabs(t)); E.n++;
      }
    }
  }
  return E;
}

static int g_part = 0;
template <int N, int NE> double cost(int ncmt, int oral, const double *p, const int *eta, int scen, int part, int reps) {
  Lanes<N, NE> ln(eta);
  std::vector<Rec> R = mkRecs(scen, oral);
  double s = 0;
  Disp<jet<N, 2, NE> > d2p; Disp<jet<N, 3, NE> > d3; Disp<jet<N, 2> > d2; Disp<jet<N, 3, N> > d3f; Disp<jet<N, 1> > d1;
  if (part == 2) d3 = build<N, 3, NE>(ncmt, oral, p, ln);
  if (part == 1) d2 = build<N, 2, 0>(ncmt, oral, p, ln);
  if (part == 4) d3f = build<N, 3, N>(ncmt, oral, p, ln);
  if (part == 5) d1 = build<N, 1, 0>(ncmt, oral, p, ln);
  if (part == 6) d2p = build<N, 2, NE>(ncmt, oral, p, ln);
  for (int r = 0; r < reps; ++r) {
    if (part == 1) { Amts<jet<N, 2> > y; recForward(d2, R, y); s += y[15][0].v_; }
    if (part == 2) { Amts<jet<N, 3, NE> > y; recForward(d3, R, y); s += y[15][0].v_; }
    if (part == 4) { Amts<jet<N, 3, N> > y; recForward(d3f, R, y); s += y[15][0].v_; }
    if (part == 6) { Amts<jet<N, 2, NE> > y; recForward(d2p, R, y); s += y[15][0].v_; }
    if (part == 5) { Amts<jet<N, 1> > y; recForward(d1, R, y); s += y[15][0].v_; }
  }
  return s;
}

template <int N, int NE> void run(const char *nm, int ncmt, const double *p, const int *eta, int mode, int scen, int part, int reps) {
  if (mode == 0) {
    for (int sc = 0; sc < 4; ++sc) {
      Err e = check<N, NE>(ncmt, 1, p, eta, sc);
      printf("%s scen %d: jet3 slots %d  v/g err %.1e  hess err %.1e  third vs central diff err %.1e  (max|third| %.3g, %d reads)  pruned jet2 (%d slots of %d) mismatches vs full: %d\n",
             nm, sc, 1 + N + N * (N + 1) / 2 + jet<N, 3, NE>::NT, e.e1, e.e2, e.e3, e.scale, e.n, jet<N, 2, NE>::NH, jet<N, 2>::NH, e.pruned);
    }
  } else printf("%g\n", cost<N, NE>(ncmt, 1, p, eta, scen, part, reps));
}

int main(int argc, char **argv) {
  const int which = argc > 1 ? atoi(argv[1]) : 0;
  const int mode = argc > 4 ? 1 : 0, scen = argc > 2 ? atoi(argv[2]) : 0, part = argc > 3 ? atoi(argv[3]) : 0, reps = argc > 4 ? atoi(argv[4]) : 0;
  static const double p1[3] = {0.2, 10, 1.5}, p2[5] = {4, 40, 8, 80, 1}, p3[7] = {4, 40, 8, 80, 3, 200, 1};
  static const int e1[3] = {0, 1, 2}, e2[3] = {0, 1, 4}, e3[3] = {0, 1, 6};
  if (which == 1 || which == 0) run<3, 3>("P1", 1, p1, e1, mode, scen, part, reps);
  if (which == 2 || which == 0) run<5, 3>("P2", 2, p2, e2, mode, scen, part, reps);
  if (which == 3 || which == 0) run<7, 3>("P3", 3, p3, e3, mode, scen, part, reps);
  // coinciding rates: k21 == k31 (P3) and ka == k10 (P2): the divided differences go through the series
  static const double p3q[7] = {4, 40, 8, 80, 20, 200, 1}, p2q[5] = {4, 40, 8, 80, 0.1};
  if (which == 4 && mode == 0) run<7, 3>("P3 k21==k31", 3, p3q, e3, mode, scen, part, reps);
  if (which == 5 && mode == 0) run<5, 3>("P2 ka==k10", 2, p2q, e2, mode, scen, part, reps);
  return 0;
}
