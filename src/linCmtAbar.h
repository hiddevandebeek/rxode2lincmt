#ifndef __LINCMTABAR_H__
#define __LINCMTABAR_H__
// Abar sweep of the linCmt() kernel: a linear system z' = M z (+ constant infusion through the node 0), M
// constant within a subject, has dL/dp = <dM/dp, Mbar>, Mbar = sum_records int nu(s) z(s)' ds.  Per record the
// integral is the Frechet derivative of exp(M dt), written in the Newton basis N_a(M) = prod_{j<a} (M - x_j)
// of the nodes x (eigenvalues; each repeated twice for the block system z1 = (x, dx/deta_k)):
//     Mbar_rec = sum_ab H_ab(dt) (N_a(M)' nu_end) (N_b(M) z_0)',  H_ab = f[x_0,x_0..x_m,x_m,x_(m+1)..x_M](dt)
// so no eigenvectors are needed: coinciding rates (ka == k10, k21 == k31) are the confluent divided differences
// of the kernel (ddSeries).  H and f are cached per distinct (dt, infusion); Mbar is mapped to the micro
// constants and the parameters ONCE per subject.
#include "linCmtReverse.h"
#include <cstring>

namespace lck {

  constexpr int AN = 5;               // states + the infusion slot
  constexpr int AQ = 3;               // etas
  constexpr int AD = (AQ + 1) * AN;   // block system dimension
  constexpr int AL = 2 * AN;          // Newton nodes

  // divided differences f[x_0..x_k](t) of exp over a descending node list, all prefixes
  inline void ddList(const double *x, int m, double t, double *f) {
    double cur[2 * AL];
    for (int i = 0; i < m; ++i) cur[i] = std::exp(x[i] * t);
    f[0] = cur[0];
    for (int len = 1; len < m; ++len) {
      for (int i = 0; i + len < m; ++i) {
        const double sv = x[i] - x[i + len];
        cur[i] = sv * t < ZTH ? ddSeries(x, i, i + len, t) : (cur[i] - cur[i + 1]) / sv;
      }
      f[len] = cur[0];
    }
  }

  // c_a = f[N_0..N_a], H_ab for the node list N (descending, L nodes)
  struct Frech { int L; double c[AL], H[AL][AL]; };
  inline void frechTable(const double *N, int L, double t, Frech& F) {
    F.L = L;
    ddList(N, L, t, F.c);
    double S[2 * AL], f[2 * AL];
    for (int a = 0; a < L; ++a) {
      int m = 0;
      for (int j = 0; j <= a; ++j) { S[m++] = N[j]; S[m++] = N[j]; }
      for (int j = a + 1; j < L; ++j) S[m++] = N[j];
      ddList(S, m, t, f);
      for (int b = a; b < L; ++b) F.H[a][b] = F.H[b][a] = f[a + b + 1];
    }
  }

  // entries (row, col, sign) of the micro constant mu (0 ka, 1 k10, 2 k12, 3 k21, 4 k13, 5 k31) in A
  inline bool microOn(int mu, const Micro<double>& m) {
    return mu == 0 ? m.oral != 0 : (mu < 2 ? true : (mu < 4 ? m.ncmt > 1 : m.ncmt > 2));
  }
  inline int microEnt(int mu, int c, int (*e)[3]) {  // symbols: -1 depot, 0 central, 1 and 2 the peripherals
    static const int tab[6][2][3] = {{{-1, -1, -1}, {0, -1, 1}}, {{0, 0, -1}, {9, 0, 0}}, {{0, 0, -1}, {1, 0, 1}},
                                     {{1, 1, -1}, {0, 1, 1}}, {{0, 0, -1}, {2, 0, 1}}, {{2, 2, -1}, {0, 2, 1}}};
    int k = 0;
    for (int q = 0; q < 2; ++q) {
      if (tab[mu][q][0] == 9) continue;
      for (int u = 0; u < 2; ++u) e[k][u] = tab[mu][q][u] < 0 ? 0 : c + tab[mu][q][u];
      e[k++][2] = tab[mu][q][2];
    }
    return k;
  }
  template <class T> const T *microVal(const Micro<T>& m, int mu) {
    const T *v[6] = {&m.ka, &m.k10, &m.k12, &m.k21, &m.k13, &m.k31};
    return v[mu];
  }
  inline void microFill(const Micro<double>& m, double (*A)[AN]) {
    for (int mu = 0; mu < 6; ++mu) {
      int e[2][3], k = microEnt(mu, m.oral, e);
      if (!microOn(mu, m)) continue;
      for (int q = 0; q < k; ++q) A[e[q][0]][e[q][1]] += e[q][2] * *microVal(m, mu);
    }
  }
  // g_mu = <P_mu, Abar>
  inline void microPair(const Micro<double>& m, double (*Ab)[AN], double *g) {
    for (int mu = 0; mu < 6; ++mu) {
      int e[2][3], k = microEnt(mu, m.oral, e);
      g[mu] = 0;
      if (!microOn(mu, m)) continue;
      for (int q = 0; q < k; ++q) g[mu] += e[q][2] * Ab[e[q][0]][e[q][1]];
    }
  }

  // the system: n states, q etas, na = n + inf; M = blockdiag(Abar) + lower blocks B_k on the top n of block 0
  struct ASys {
    int n, q, rep, oral;
    double A[AN][AN], B[AQ][AN][AN], b[AN];
    int dim(int na) const { return (q + 1) * na; }
  };
  inline void aApply(const ASys& s, int na, bool tr, const double *v, double *o) {
    const int D = (s.q + 1) * na;
    for (int i = 0; i < D; ++i) o[i] = 0.0;
    for (int j = 0; j <= s.q; ++j) {
      const double *vj = v + j * na;
      double *oj = o + j * na;
      for (int r = 0; r < s.n; ++r) for (int k = 0; k < s.n; ++k) oj[tr ? k : r] += s.A[r][k] * vj[tr ? r : k];
      for (int r = 0; r < s.n && na > s.n; ++r) {
        if (tr) oj[s.n] += s.b[r] * vj[r]; else oj[r] += s.b[r] * vj[s.n];
      }
      if (j == 0) continue;
      const double *v0 = v;
      for (int r = 0; r < s.n; ++r) for (int k = 0; k < s.n; ++k) {
        if (tr) o[k] += s.B[j - 1][r][k] * vj[r]; else oj[r] += s.B[j - 1][r][k] * v0[k];
      }
    }
  }
  // Newton chain W_0 = w, W_(a+1) = (M - N_a) W_a  (or M')
  inline void aChain(const ASys& s, int na, bool tr, const double *N, int L, const double *w, double *W) {
    const int D = (s.q + 1) * na;
    for (int i = 0; i < D; ++i) W[i] = w[i];
    for (int a = 0; a + 1 < L; ++a) {
      aApply(s, na, tr, W + a * D, W + (a + 1) * D);
      for (int i = 0; i < D; ++i) W[(a + 1) * D + i] -= N[a] * W[a * D + i];
    }
  }

  struct ARec { int na, L, tab; double V[AL * AD]; };
  struct AOut { double Ab[AN][AN], AE[AQ][AN][AN]; };
  struct ATape {
    std::vector<ARec> rec;
    std::vector<Frech> tabs;
    std::vector<double> key;  // (dt, na) of each table
    std::vector<double> yk;   // [(record * (AQ + 1) + block) * AN + i]: the states after each step
  };

  inline int aTable(ATape& tp, const Disp<double>& dp, int rep, double dt, int na) {
    for (size_t t = 0; t < tp.tabs.size(); ++t) if (tp.key[2 * t] == dt && tp.key[2 * t + 1] == na) return (int)t;
    double N[AL];
    for (int i = 0; i < na; ++i) for (int k = 0; k < rep; ++k) N[rep * i + k] = dp.xs[dp.m + 1 - na + i];
    tp.tabs.push_back(Frech());
    tp.key.push_back(dt); tp.key.push_back(na);
    frechTable(N, rep * na, dt, tp.tabs.back());
    return (int)tp.tabs.size() - 1;
  }
  inline void aNodes(const Disp<double>& dp, int rep, int na, double *N) {
    for (int i = 0; i < na; ++i) for (int k = 0; k < rep; ++k) N[rep * i + k] = dp.xs[dp.m + 1 - na + i];
  }

  // forward over the records, Newton chain taped per record
  inline void aRates(ASys& s, const Rec& r) {
    for (int i = 0; i < AN; ++i) s.b[i] = 0.0;
    if (s.oral) s.b[0] = r.rd;
    s.b[s.oral] += r.rc;
  }

  inline void aForward(ASys& s, const Disp<double>& dp, const std::vector<Rec>& R, ATape& tp) {
    const int n = s.n;
    double z[AQ + 1][AN] = {{0}};
    tp.rec.resize(R.size());
    tp.yk.assign(R.size() * (AQ + 1) * AN, 0.0);
    for (size_t r = 0; r < R.size(); ++r) {
      ARec& a = tp.rec[r];
      aRates(s, R[r]);
      a.na = n + (R[r].rd != 0.0 || R[r].rc != 0.0 ? 1 : 0);
      a.L = s.rep * a.na;
      a.tab = aTable(tp, dp, s.rep, R[r].dt, a.na);
      const Frech& F = tp.tabs[a.tab];
      const int D = s.dim(a.na);
      double N[AL], v0[AD] = {0};
      aNodes(dp, s.rep, a.na, N);
      z[0][R[r].cmt] += R[r].amt;
      for (int j = 0; j <= s.q; ++j) for (int i = 0; i < n; ++i) v0[j * a.na + i] = z[j][i];
      if (a.na > n) v0[n] = 1.0;
      aChain(s, a.na, false, N, a.L, v0, a.V);
      for (int j = 0; j <= s.q; ++j) for (int i = 0; i < n; ++i) {
        double t = 0;
        for (int b = 0; b < a.L; ++b) t += F.c[b] * a.V[b * D + j * a.na + i];
        z[j][i] = tp.yk[(r * (AQ + 1) + j) * AN + i] = t;
      }
    }
  }

  // backward: seeds[r][j] on state sc after record r (block j), Mbar by the Frechet contraction
  inline void aBackward(ASys& s, const Disp<double>& dp, const std::vector<Rec>& R, const ATape& tp, int sc,
                        const double (*seed)[AQ + 1], AOut& out) {
    const int n = s.n;
    double nu[AQ + 1][AN] = {{0}};
    std::memset(&out, 0, sizeof(out));
    for (int r = (int)R.size() - 1; r >= 0; --r) {
      const ARec& a = tp.rec[r];
      aRates(s, R[r]);
      const Frech& F = tp.tabs[a.tab];
      const int D = s.dim(a.na), na = a.na;
      double N[AL], u0[AD] = {0}, U[AL * AD], w[AL][AD];
      aNodes(dp, s.rep, na, N);
      for (int j = 0; j <= s.q; ++j) nu[j][sc] += seed[r][j];
      for (int j = 0; j <= s.q; ++j) for (int i = 0; i < n; ++i) u0[j * na + i] = nu[j][i];
      aChain(s, na, true, N, a.L, u0, U);
      for (int x = 0; x < a.L; ++x) for (int j = 0; j <= s.q; ++j) for (int k = 0; k < n; ++k) {
        double t = 0;
        for (int b = 0; b < a.L; ++b) t += F.H[x][b] * a.V[b * D + j * na + k];
        w[x][j * na + k] = t;
      }
      for (int x = 0; x < a.L; ++x) for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= s.q; ++j) for (int k = 0; k < n; ++k) {
          const double t = U[x * D + j * na + i] * w[x][j * na + k];
          out.Ab[i][k] += t;
          if (j > 0) out.AE[j - 1][i][k] += U[x * D + j * na + i] * w[x][k];
        }
      }
      for (int j = 0; j <= s.q; ++j) for (int i = 0; i < n; ++i) {
        double t = 0;
        for (int x = 0; x < a.L; ++x) t += F.c[x] * U[x * D + j * na + i];
        nu[j][i] = t;
      }
    }
  }

  // jvp of the same operator (q = 0, no infusion): d/dE of exp(M dt) x0 = sum_ab H_ab N_a(M) E N_b(M) x0; the
  // transpose of this map is the Abar contraction of aBackward: <E, Abar> == <w, jvp(E)>
  inline void aJvp(ASys& s, const double *N, const Frech& F, const double (*E)[AN], const double *x0, double *o) {
    const int n = s.n, L = F.L;
    double V[AL * AD], g[AL][AN];
    for (int i = 0; i < AN; ++i) s.b[i] = 0.0;
    aChain(s, n, false, N, L, x0, V);
    for (int a = 0; a < L; ++a) for (int r = 0; r < n; ++r) {
      double t = 0;
      for (int k = 0; k < n; ++k) for (int b = 0; b < L; ++b) t += E[r][k] * F.H[a][b] * V[b * n + k];
      g[a][r] = t;
    }
    double r1[AN], r2[AN];
    for (int i = 0; i < n; ++i) r1[i] = g[L - 1][i];
    for (int a = L - 2; a >= 0; --a) {
      aApply(s, n, false, r1, r2);
      for (int i = 0; i < n; ++i) r1[i] = g[a][i] + r2[i] - N[a] * r1[i];
    }
    for (int i = 0; i < n; ++i) o[i] = r1[i];
  }
}
#endif
