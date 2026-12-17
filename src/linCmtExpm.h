#ifndef __LINCMTEXPM_H__
#define __LINCMTEXPM_H__
// exp(B t) and its Frechet derivatives from one routine (rxode2lincmt#18).
//
// With X = B t / 2^s the series  P_j = X P_{j-1}/j,  dP_j = (dX P_{j-1} + X dP_{j-1})/j
// sums to exp(X) and its derivative along dB (Al-Mohy and Higham 2009, the
// Taylor variant); each squaring maps  dE <- E dE + dE E,  E <- E E.
// ||B t|| <= 1/2 needs no squaring (s = 0) and a short series.  Sizes are
// tiny (depot + 3 compartments + one column for an input rate), so the
// matrices are Eigen matrices with a fixed maximum size: no heap allocation.
// Written like solComp2struct/solComp3struct: a template on the scalar type.
// The linCmt() paths call it with double (the derivatives come from dB); with
// stan::math::fvar / dualN it also runs and is differentiable.
// needs Eigen and stan::math (solComp.h, value_of_rec) included first
#include <algorithm>

#define RX_LINEXP_N 5  // depot + 3 compartments + the input-rate column
#define RX_LINEXP_D 7
#define RX_LINEXP_C 8  // columns: a state vector and one tangent per direction  // directions: 2*ncmt + oral0 at most

namespace stan {
  namespace math {

    template <typename T>
    struct expmFrechetStruct {
      typedef Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic, 0, RX_LINEXP_N, RX_LINEXP_N> mat;
      // columns of the vectors the exponential is applied to
      typedef Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic, 0, RX_LINEXP_N, RX_LINEXP_C> vmat;
      vmat EV;               // exp(B t) V
      vmat dEV[RX_LINEXP_D]; // (derivative of exp(B t) along dB[k]) V, in the first nder columns
    };

    // The squaring phase: out holds exp(X) V-less matrices (E, dE) of the scaled X;
    // square them sq times and apply V.
    template <typename T>
    void squareFrechet(int sq, int nd, const typename expmFrechetStruct<T>::vmat& V, int nder,
                       expmFrechetStruct<T>& out) {
      typedef typename expmFrechetStruct<T>::mat mat;
      typedef typename expmFrechetStruct<T>::vmat vmat;
      mat E = out.EV;
      for (int s = 0; s < sq; s++) {
        for (int k = 0; k < nd; k++) {
          vmat dn = E.lazyProduct(out.dEV[k]);
          dn += out.dEV[k].lazyProduct(E);
          out.dEV[k] = dn;
        }
        mat E2 = E.lazyProduct(E);
        E = E2;
      }
      for (int k = 0; k < nd; k++) {
        vmat dn = out.dEV[k].lazyProduct(V.leftCols(nder));
        out.dEV[k] = dn;
      }
      vmat en = E.lazyProduct(V);
      out.EV = en;
    }

    // B: n x n, dB: nd derivative matrices of B (nd <= RX_LINEXP_D), V: n x c
    // (V = I gives the matrices themselves).  The result EV = exp(B t) V and,
    // for the first nder columns of V, dEV[k] = d exp(B t)/dB[k] V.  A short
    // step (||B t|| <= 1/2, no squaring) carries V through the series, so the
    // cost is matrix-vector products; longer ones form the matrices, square
    // them and apply V at the end.
    template <typename T>
    expmFrechetStruct<T> computeExpmFrechet(const typename expmFrechetStruct<T>::mat& B,
                                            const typename expmFrechetStruct<T>::mat *dB,
                                            int nd, double t,
                                            const typename expmFrechetStruct<T>::vmat& V,
                                            int nder) {
      typedef typename expmFrechetStruct<T>::mat mat;
      typedef typename expmFrechetStruct<T>::vmat vmat;
      expmFrechetStruct<T> out;
      const int n = B.rows();
      double nrm = 0.0;
      for (int i = 0; i < n; i++) {
        double r = 0.0;
        for (int j = 0; j < n; j++) r += std::fabs(value_of_rec(B(i, j))*t);
        nrm = std::max(nrm, r);
      }
      int sq = 0;
      while (nrm > 0.5 && sq < 60) { nrm *= 0.5; sq++; }
      const double sc = std::ldexp(t, -sq);
      mat X = B*sc, dX[RX_LINEXP_D];
      vmat P = sq == 0 ? V : vmat(vmat::Identity(n, n)), dP[RX_LINEXP_D];
      const int nc = sq == 0 ? nder : n;
      out.EV = P;
      for (int k = 0; k < nd; k++) {
        dX[k] = dB[k]*sc;
        dP[k] = vmat::Zero(n, nc);
        out.dEV[k] = vmat::Zero(n, nc);
      }
      double term = 1.0;
      for (int j = 1; j <= 30 && term > 1e-18; j++) {
        term *= nrm/j;
        for (int k = 0; k < nd; k++) {
          vmat dn = dX[k].lazyProduct(P.leftCols(nc)); // lazy products: no aliasing with the target
          dn += X.lazyProduct(dP[k]);
          dP[k] = dn/j;
          out.dEV[k] += dP[k];
        }
        vmat pn = X.lazyProduct(P);
        P = pn/j;
        out.EV += P;
      }
      if (sq > 0) squareFrechet<T>(sq, nd, V, nder, out);
      return out;
    }

  }
}
#endif
