#ifndef __LINCMTEIGZ1_H__
#define __LINCMTEIGZ1_H__
// Explicit z1 sweep for FOCEi in the eigen operator of linCmtEig.h: z1 = (x, dx/deta_k) with the states, costates
// and buckets in doubles (no jet or Co arithmetic).  Nodes: modes l_j (0..NC-1), depot s (NC), infusion 0 (NC+1);
// per distinct dt the tables G = dt f[.,.], G3 = dt^2 f[.,.,.] and the four-node shapes G4 (divided differences
// of exp, smooth at ties).  Operator A~ = Lam + N (N: the input couplings s -> l, 0 -> l), a perturbation E of the
// central block, the column s and ss: the chain lemma L(E) = E o G + N inserted in any gap (G3), and the second
// derivative D2exp[E, D] has up to three hops (G4).
#include "linCmtEig.h"

namespace lck {

  // exp[x_0..x_{d-1}] from the nodes x and e = exp(x): series when the span is small, else the recursion
  inline double zdd(const double *xin, const double *ein, int d) {
    double x[4], e[4];
    for (int i = 0; i < d; ++i) {
      int j = i;
      while (j > 0 && x[j - 1] > xin[i]) { x[j] = x[j - 1]; e[j] = e[j - 1]; --j; }
      x[j] = xin[i];
      e[j] = ein[i];
    }
    if (d == 1) return e[0];
    const double span = x[d - 1] - x[0];
    if (span >= 0.5) return (zdd(x, e, d - 1) - zdd(x + 1, e + 1, d - 1)) / (x[0] - x[d - 1]);
    constexpr int NT = 15;
    double h[NT + 1] = {1.0};
    for (int i = 1; i < d; ++i) {
      const double dl = x[i] - x[0];
      for (int n = 1; n <= NT; ++n) h[n] += dl * h[n - 1];
    }
    double sum = 0.0, fac = 1.0;
    for (int m = 2; m <= d - 1; ++m) fac /= double(m);  // 1/(d-1)!
    for (int n = 0; n <= NT; ++n) {
      sum += h[n] * fac;
      fac /= double(n + d);
    }
    return e[0] * sum;
  }

  // per distinct dt (nodes: modes 0..NC-1, depot NC, zero node NC+1)
  struct ZTab {
    double dt = 0;
    bool inf = false;
    double E[3], Ed;
    double G[5][5], G3[5][5][5];
    double NGs[3], NG0[3], Qs[3][3], Q0[3][3], Ps[3];  // forward constants (ns_a G(i,s), ns_a G3(i,a,s), ...)
    double H4[2][3][3][3], K4[3][3], J4[3];             // G4: (l,l,l,s|0), (l,l,s,s), (l,s,s,s)
  };

  template <int NC> struct ZNodes {
    double x[5], e[5];
    int n;
  };

  template <int NC> inline double zGd(const ZNodes<NC>& nd, double dt, int d, const int *ix) {
    double x[4], e[4];
    for (int i = 0; i < d; ++i) { x[i] = nd.x[ix[i]]; e[i] = nd.e[ix[i]]; }
    double f = zdd(x, e, d);
    for (int i = 1; i < d; ++i) f *= dt;
    return f;
  }

  template <int NC> void zTabG(const ZNodes<NC>& nd, double dt, ZTab& t) {
    for (int i = 0; i < nd.n; ++i)
      for (int j = i; j < nd.n; ++j) {
        const int ix[2] = {i, j};
        t.G[i][j] = t.G[j][i] = zGd<NC>(nd, dt, 2, ix);
      }
    for (int i = 0; i < nd.n; ++i)
      for (int j = i; j < nd.n; ++j)
        for (int k = j; k < nd.n; ++k) {
          if ((i == NC + 1) + (j == NC + 1) + (k == NC + 1) > 1) continue;
          const int ix[3] = {i, j, k};
          const double g = zGd<NC>(nd, dt, 3, ix);
          t.G3[i][j][k] = t.G3[i][k][j] = t.G3[j][i][k] = t.G3[j][k][i] = t.G3[k][i][j] = t.G3[k][j][i] = g;
        }
  }

  template <int NC> void zTabG4(const ZNodes<NC>& nd, double dt, bool oral, bool inf, ZTab& t) {
    for (int jn = 0; jn < 2; ++jn) {
      const int z = jn == 0 ? NC : NC + 1;
      if (jn == 0 ? !oral : !inf) continue;
      for (int i = 0; i < NC; ++i)
        for (int b = i; b < NC; ++b)
          for (int a = b; a < NC; ++a) {
            const int ix[4] = {i, b, a, z};
            const double g = zGd<NC>(nd, dt, 4, ix);
            t.H4[jn][i][b][a] = t.H4[jn][i][a][b] = t.H4[jn][b][i][a] = t.H4[jn][b][a][i] = g;
            t.H4[jn][a][i][b] = t.H4[jn][a][b][i] = g;
          }
    }
    if (!oral) return;
    for (int i = 0; i < NC; ++i) {
      const int ij[4] = {i, NC, NC, NC};
      t.J4[i] = zGd<NC>(nd, dt, 4, ij);
      for (int a = 0; a < NC; ++a) {
        const int ia[4] = {i, a, NC, NC};
        t.K4[i][a] = zGd<NC>(nd, dt, 4, ia);
      }
    }
  }

  template <int NC> struct Z1Sys {
    EigSys<double> es;
    double ns[3], n0[3];   // N: s -> l (ka r), 0 -> l (r)
    int SS = 0;            // l nodes and the depot
    template <int Q> struct Per { double E[Q][4][4]; };
  };

  // V^-1 in long double (Gauss-Jordan; the closed-form L is only accurate to eps relative to its own entries)
  template <int NC> void zInv(const EigSys<double>& s, long double (*Li)[3]) {
    long double a[3][6] = {{0}};
    for (int i = 0; i < NC; ++i) {
      for (int j = 0; j < NC; ++j) a[i][j] = s.V[i][j];
      a[i][NC + i] = 1.0L;
    }
    for (int c = 0; c < NC; ++c) {
      int p = c;
      for (int i = c + 1; i < NC; ++i) if (fabsl(a[i][c]) > fabsl(a[p][c])) p = i;
      for (int j = 0; j < 2 * NC; ++j) { const long double t = a[c][j]; a[c][j] = a[p][j]; a[p][j] = t; }
      for (int i = 0; i < NC; ++i) {
        if (i == c) continue;
        const long double f = a[i][c] / a[c][c];
        for (int j = 0; j < 2 * NC; ++j) a[i][j] -= f * a[c][j];
      }
    }
    for (int i = 0; i < NC; ++i)
      for (int j = 0; j < NC; ++j) Li[i][j] = a[i][NC + j] / a[i][i];
  }

  // E_e in the node basis: C = L A_e V in long double (V, L are ill conditioned at near ties), column s = dka r,
  // ss = -dka.  dk: derivative of (ka, k10, k12, k21, k13, k31) along the direction
  template <int NC> void zE(const EigSys<double>& s, const double *dk, double (*E)[4]) {
    long double A[3][3] = {{0}};
    A[0][0] = -(dk[1] + dk[2] + dk[4]);
    if (NC > 1) { A[0][1] = dk[3]; A[1][0] = dk[2]; A[1][1] = -dk[3]; }
    if (NC > 2) { A[0][2] = dk[5]; A[2][0] = dk[4]; A[2][2] = -dk[5]; }
    long double Li[3][3];
    zInv<NC>(s, Li);
    for (int i = 0; i < NC; ++i)
      for (int j = 0; j < NC; ++j) {
        long double c = 0.0L;
        for (int a = 0; a < NC; ++a)
          for (int b = 0; b < NC; ++b) c += Li[i][a] * A[a][b] * s.V[b][j];
        E[i][j] = double(c);
      }
    for (int i = 0; i < NC; ++i) { E[i][NC] = dk[0] * s.r[i]; E[NC][i] = 0.0; }
    E[NC][NC] = -dk[0];
  }

  template <int NC, int Q> void zSetup(const EigSys<stan::math::jet<Q, 1> >& sj, Z1Sys<NC>& sy,
                                       typename Z1Sys<NC>::template Per<Q>& pe) {
    EigSys<double>& s = sy.es;
    s.nc = sj.nc;
    s.oral = sj.oral;
    s.ka = sj.ka.v_;
    for (int j = 0; j < NC; ++j) {
      s.mu[j] = sj.mu[j].v_;
      s.r[j] = sj.r[j].v_;
      s.kr[j] = sj.kr[j].v_;
      for (int i = 0; i < NC; ++i) { s.V[i][j] = sj.V[i][j].v_; s.L[j][i] = sj.L[j][i].v_; }
    }
    sy.SS = NC + s.oral;
    for (int j = 0; j < NC; ++j) { sy.ns[j] = s.kr[j]; sy.n0[j] = s.r[j]; }
    for (int e = 0; e < Q; ++e) {
      double dk[6];
      dk[0] = sj.mc.ka.g_[e]; dk[1] = sj.mc.k10.g_[e]; dk[2] = sj.mc.k12.g_[e];
      dk[3] = sj.mc.k21.g_[e]; dk[4] = sj.mc.k13.g_[e]; dk[5] = sj.mc.k31.g_[e];
      zE<NC>(s, dk, pe.E[e]);
    }
  }

  template <int NC> void zTabBuild(const EigSys<double>& s, double dt, bool inf, ZTab& t) {
    t.dt = dt;
    t.inf = inf;
    ZNodes<NC> nd;
    nd.n = NC + 2;
    for (int j = 0; j < NC; ++j) { nd.x[j] = s.mu[j] * dt; nd.e[j] = t.E[j] = std::exp(nd.x[j]); }
    nd.x[NC] = -s.ka * dt;
    nd.e[NC] = t.Ed = s.oral ? std::exp(nd.x[NC]) : 1.0;
    nd.x[NC + 1] = 0.0;
    nd.e[NC + 1] = 1.0;
    zTabG<NC>(nd, dt, t);
    if (s.oral || inf) zTabG4<NC>(nd, dt, s.oral, inf, t);
    for (int i = 0; i < NC; ++i) {
      t.NGs[i] = s.kr[i] * t.G[i][NC];
      t.NG0[i] = s.r[i] * t.G[i][NC + 1];
      t.Ps[i] = s.kr[i] * t.G3[i][NC][NC];
      for (int a = 0; a < NC; ++a) {
        t.Qs[i][a] = s.kr[a] * t.G3[i][a][NC];
        t.Q0[i][a] = s.r[a] * t.G3[i][a][NC + 1];
      }
    }
  }

  struct ZCache {
    std::vector<ZTab> tab;
    template <int NC> const ZTab& get(const EigSys<double>& s, double dt, bool inf) {
      for (size_t i = 0; i < tab.size(); ++i)
        if (tab[i].dt == dt && tab[i].inf == inf) return tab[i];
      if (tab.capacity() < 32) tab.reserve(32);
      tab.emplace_back();
      zTabBuild<NC>(s, dt, inf, tab.back());
      return tab.back();
    }
  };

  // forward tape: z (modes, depot) before each interval after the dose, U_k likewise, central amount and its
  // eta-derivatives after the interval
  template <int NC, int Q> struct Z1Tape {
    std::vector<double> z, u, yc, uc;
    std::vector<const ZTab *> tb;
  };

  // one U_k step: U = e U + NGs Ud + L(E; z)
  template <int NC> inline void zStepU(const EigSys<double>& s, const ZTab& t, const double (*E)[4], double rc,
                                       const double *z, double *u) {
    double nu[NC + 1];
    const int S = NC;
    for (int i = 0; i < NC; ++i) {
      double a = t.E[i] * u[i];
      for (int j = 0; j < NC; ++j) a += E[i][j] * t.G[i][j] * z[j];
      if (s.oral) {
        a += t.NGs[i] * u[S];
        double ld = E[i][S] * t.G[i][S] + E[S][S] * t.Ps[i];
        for (int j = 0; j < NC; ++j) ld += E[i][j] * t.Qs[i][j];
        a += ld * z[S];
      }
      if (rc != 0.0) {
        double l0 = 0.0;
        for (int j = 0; j < NC; ++j) l0 += E[i][j] * t.Q0[i][j];
        a += rc * l0;
      }
      nu[i] = a;
    }
    if (s.oral) nu[S] = t.Ed * u[S] + E[S][S] * t.G[S][S] * z[S]; else nu[S] = 0.0;
    for (int i = 0; i <= NC; ++i) u[i] = nu[i];
  }

  template <int NC> inline void zStepZ(const EigSys<double>& s, const ZTab& t, double rc, double *z) {
    const int S = NC;
    double nz[NC];
    for (int i = 0; i < NC; ++i) {
      nz[i] = t.E[i] * z[i];
      if (s.oral) nz[i] += t.NGs[i] * z[S];
      if (rc != 0.0) nz[i] += rc * t.NG0[i];
    }
    if (s.oral) z[S] = t.Ed * z[S];
    for (int i = 0; i < NC; ++i) z[i] = nz[i];
  }

  template <int NC, int Q> void zForward(const Z1Sys<NC>& sy, const typename Z1Sys<NC>::template Per<Q>& pe,
                                         ZCache& ch, const std::vector<Rec>& R, Z1Tape<NC, Q>& tp) {
    const EigSys<double>& s = sy.es;
    constexpr int W = NC + 1;
    const size_t n = R.size();
    tp.z.assign(n * W, 0.0);
    tp.u.assign(n * Q * W, 0.0);
    tp.yc.assign(n, 0.0);
    tp.uc.assign(n * Q, 0.0);
    tp.tb.assign(n, nullptr);
    double z[W] = {0}, u[Q][W] = {{0}};
    for (size_t k = 0; k < n; ++k) {
      const Rec& rc = R[k];
      if (rc.amt != 0.0) {
        if (s.oral && rc.cmt == 0) z[NC] += rc.amt;
        else for (int j = 0; j < NC; ++j) z[j] += s.r[j] * rc.amt;
      }
      const ZTab& t = ch.get<NC>(s, rc.dt, rc.rc != 0.0);
      tp.tb[k] = &t;
      for (int i = 0; i < W; ++i) tp.z[k * W + i] = z[i];
      for (int e = 0; e < Q; ++e) {
        for (int i = 0; i < W; ++i) tp.u[(k * Q + e) * W + i] = u[e][i];
        zStepU<NC>(s, t, pe.E[e], rc.rc, z, u[e]);
      }
      zStepZ<NC>(s, t, rc.rc, z);
      for (int j = 0; j < NC; ++j) tp.yc[k] += s.V[0][j] * z[j];
      for (int e = 0; e < Q; ++e)
        for (int j = 0; j < NC; ++j) tp.uc[k * Q + e] += s.V[0][j] * u[e][j];
    }
  }

  // bucket of one perturbation: central block, column s, ss
  struct ZBucket {
    double ll[3][3], as[3], ss;
  };
  inline void zClear(ZBucket& m) {
    for (int i = 0; i < 3; ++i) { m.as[i] = 0.0; for (int j = 0; j < 3; ++j) m.ll[i][j] = 0.0; }
    m.ss = 0.0;
  }

  // first order: M += (costate a, state z) o tables, z[NC] the depot, rc the infusion rate
  template <int NC> inline void zFirst(const EigSys<double>& s, const ZTab& t, double rc, const double *a,
                                       const double *z, ZBucket& m) {
    const int S = NC;
    for (int i = 0; i < NC; ++i) {
      for (int j = 0; j < NC; ++j) {
        double e = z[j] * t.G[i][j];
        if (s.oral) e += z[S] * t.Qs[i][j];
        if (rc != 0.0) e += rc * t.Q0[i][j];
        m.ll[i][j] += a[i] * e;
      }
      if (s.oral) {
        m.as[i] += a[i] * z[S] * t.G[i][S];
        m.ss += a[i] * z[S] * t.Ps[i];
      }
    }
    if (s.oral) m.ss += a[S] * z[S] * t.G[S][S];
  }

  // Y_ia = sum_k alpha^k_i E^k_ia over nodes (modes, depot), Ass_i = sum_k alpha^k_i E^k_ss
  template <int NC, int Q> inline void zContract(const double (*E)[4][4], const double (*ak)[NC + 1], double (*Y)[4]) {
    for (int i = 0; i <= NC; ++i)
      for (int a = 0; a <= NC; ++a) {
        double y = 0.0;
        for (int e = 0; e < Q; ++e) y += ak[e][i] * E[e][i][a];
        Y[i][a] = y;
      }
  }

  // L2 of A with hops E, D and N: the part of d/dA [alpha^k' L(A; E_k) z] with no N hop
  template <int NC, int Q> inline void zL2a(const EigSys<double>& s, const ZTab& t, const double (*E)[4][4],
                                           const double (*ak)[NC + 1], const double (*Y)[4], const double *z,
                                           double (*Md)[4]) {
    const int SS = NC + s.oral;
    for (int a = 0; a < SS; ++a)
      for (int j = 0; j < SS; ++j) {
        double c = 0.0;
        for (int i = 0; i < SS; ++i) c += Y[i][a] * t.G3[i][a][j];
        Md[a][j] += c * z[j];
      }
    for (int e = 0; e < Q; ++e)
      for (int i = 0; i < SS; ++i)
        for (int a = 0; a < SS; ++a) {
          double c = 0.0;
          for (int j = 0; j < SS; ++j) c += E[e][a][j] * t.G3[i][a][j] * z[j];
          Md[i][a] += ak[e][i] * c;
        }
  }

  // N at the start, jn = 0 (s, state z[NC]) or 1 (0, rate rc)
  template <int NC, int Q> inline void zL2b(const ZTab& t, const double (*E)[4][4], const double (*ak)[NC + 1],
                                           const double (*Y)[4], const double *nn, double zj, int jn,
                                           ZBucket& m) {
    for (int b = 0; b < NC; ++b)
      for (int a = 0; a < NC; ++a) {
        double c = 0.0;
        for (int i = 0; i < NC; ++i) c += Y[i][b] * t.H4[jn][i][b][a];
        m.ll[b][a] += zj * nn[a] * c;
      }
    for (int e = 0; e < Q; ++e)
      for (int i = 0; i < NC; ++i)
        for (int b = 0; b < NC; ++b) {
          double c = 0.0;
          for (int a = 0; a < NC; ++a) c += E[e][b][a] * nn[a] * t.H4[jn][i][b][a];
          m.ll[i][b] += ak[e][i] * zj * c;
        }
  }

  // N in the middle or at the end (depot only)
  template <int NC, int Q> inline void zL2c(const ZTab& t, const double (*E)[4][4], const double (*ak)[NC + 1],
                                           const double (*Y)[4], const double *ns, double d, ZBucket& m) {
    for (int i = 0; i < NC; ++i) {
      double ass = 0.0;
      for (int e = 0; e < Q; ++e) ass += ak[e][i] * E[e][NC][NC];
      for (int a = 0; a < NC; ++a) {
        m.ll[i][a] += d * ns[a] * ass * t.K4[i][a];
        m.ss += d * Y[i][a] * ns[a] * t.K4[i][a];
      }
      m.ss += 2.0 * d * ass * ns[i] * t.J4[i];
    }
  }

  template <int NC, int Q> inline void zL2(const Z1Sys<NC>& sy, const ZTab& t, const double (*E)[4][4], double rc,
                                           const double (*ak)[NC + 1], const double *z, ZBucket& m) {
    const EigSys<double>& s = sy.es;
    double Y[4][4], Md[4][4] = {{0}};
    zContract<NC, Q>(E, ak, Y);
    zL2a<NC, Q>(s, t, E, ak, Y, z, Md);
    for (int i = 0; i < NC; ++i) {
      for (int j = 0; j < NC; ++j) m.ll[i][j] += Md[i][j];
      if (s.oral) m.as[i] += Md[i][NC];
    }
    if (s.oral) {
      m.ss += Md[NC][NC];
      zL2b<NC, Q>(t, E, ak, Y, sy.ns, z[NC], 0, m);
      zL2c<NC, Q>(t, E, ak, Y, sy.ns, z[NC], m);
    }
    if (rc != 0.0) zL2b<NC, Q>(t, E, ak, Y, sy.n0, rc, 1, m);
  }

  // costates before the interval: alpha -> Phi' alpha + sum_k L_k' alpha^k, alpha^k -> Phi' alpha^k
  template <int NC> inline void zPhiT(const EigSys<double>& s, const ZTab& t, double *a) {
    const int S = NC;
    if (s.oral) {
      double cs = a[S] * t.Ed;
      for (int i = 0; i < NC; ++i) cs += t.NGs[i] * a[i];
      a[S] = cs;
    }
    for (int i = 0; i < NC; ++i) a[i] *= t.E[i];
  }
  template <int NC> inline void zLT(const EigSys<double>& s, const ZTab& t, const double (*E)[4], double rc,
                                    const double *ak, double *a) {
    const int S = NC;
    for (int j = 0; j < NC; ++j) {
      double c = 0.0;
      for (int i = 0; i < NC; ++i) c += ak[i] * E[i][j] * t.G[i][j];
      a[j] += c;
    }
    if (!s.oral) return;
    double c = ak[S] * E[S][S] * t.G[S][S];
    for (int i = 0; i < NC; ++i) {
      double ld = E[i][S] * t.G[i][S] + E[S][S] * t.Ps[i];
      for (int j = 0; j < NC; ++j) ld += E[i][j] * t.Qs[i][j];
      c += ak[i] * ld;
    }
    a[S] += c;
    (void)rc;
  }

  template <int NC> void zBars(const EigSys<double>& s, const ZBucket& m, EigBars<double>& b) {
    double Ab[3][3];
    eigMapBars<NC>(s, m.ll, Ab);
    double bka = -m.ss;
    for (int a = 0; a < NC; ++a) bka += s.r[a] * m.as[a];
    b.ka = bka;
    b.k10 = -Ab[0][0];
    b.k12 = b.k21 = b.k13 = b.k31 = 0.0;
    if (NC > 1) { b.k12 = Ab[1][0] - Ab[0][0]; b.k21 = Ab[0][1] - Ab[1][1]; }
    if (NC > 2) { b.k13 = Ab[2][0] - Ab[0][0]; b.k31 = Ab[0][2] - Ab[2][2]; }
  }

  // one sweep: seeds sy[k] on the central amount, su[e][k] on its derivative; bars[0]: kappa, bars[1+e]: kappa_e
  template <int NC, int Q> void zReverse(const Z1Sys<NC>& sy, const typename Z1Sys<NC>::template Per<Q>& pe,
                                         const std::vector<Rec>& R, const Z1Tape<NC, Q>& tp,
                                         const std::vector<double>& sY, const std::vector<double> *sU,
                                         EigBars<double> *bars) {
    constexpr int W = NC + 1;
    const EigSys<double>& s = sy.es;
    double al[W] = {0}, ak[Q][W] = {{0}};
    ZBucket M, MK[Q];
    zClear(M);
    for (int e = 0; e < Q; ++e) zClear(MK[e]);
    for (size_t k = R.size(); k-- > 0;) {
      const ZTab& t = *tp.tb[k];
      const double *z = &tp.z[k * W];
      for (int j = 0; j < NC; ++j) {
        al[j] += sY[k] * s.V[0][j];
        for (int e = 0; e < Q; ++e) ak[e][j] += sU[e][k] * s.V[0][j];
      }
      const double rc = R[k].rc;
      zFirst<NC>(s, t, rc, al, z, M);
      for (int e = 0; e < Q; ++e) {
        zFirst<NC>(s, t, 0.0, ak[e], &tp.u[(k * Q + e) * W], M);
        zFirst<NC>(s, t, rc, ak[e], z, MK[e]);
      }
      zL2<NC, Q>(sy, t, pe.E, rc, ak, z, M);
      zPhiT<NC>(s, t, al);
      for (int e = 0; e < Q; ++e) {
        zLT<NC>(s, t, pe.E[e], rc, ak[e], al);
        zPhiT<NC>(s, t, ak[e]);
      }
    }
    zBars<NC>(s, M, bars[0]);
    for (int e = 0; e < Q; ++e) zBars<NC>(s, MK[e], bars[1 + e]);
  }

}  // namespace lck
#endif
