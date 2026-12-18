#ifndef __LINCMTJET_H__
#define __LINCMTJET_H__
// Forward-mode jets for the linCmt() kernel: the value and, in NM directions,
// the gradient (ORD 1, dualN) or the gradient and Hessian (ORD 2, jet2), all
// carried through ONE pass of the kernel.  stan's fvar carries one tangent, so
// p directions cost p passes (and a Hessian p(p+1)/2 nested ones), each
// repeating every exp(), division and branch.  The width NM is a template
// parameter (the driver takes the smallest that holds the requested
// directions; unused tail entries stay zero).  The VALUE of every operation
// is computed exactly as stan's fvar does, so a jet's value is bitwise the
// fvar value; the derivatives agree to round-off.
#include <cmath>
#include <limits>

// The widest a linCmt() model can request: 2*ncmt + oral0 with ncmt <= 3.
#define RX_LINCMT_DUAL_MAX 7

namespace stan {
  namespace math {

    // the third-order slots of a jet over NM directions of which the first NE are "marked": the monomials
    // a <= b <= c with a < NE, with the packed indices of the three pairs (second-order slots)
    constexpr int tri3At(int nm, int i, int j) {
      if (i > j) { const int s = i; i = j; j = s; }
      return i * nm - i * (i - 1) / 2 + (j - i);
    }
    template <int NM, int NE>
    struct Tri3 {
      static constexpr int count() {
        int c = 0;
        for (int a = 0; a < NE; ++a) for (int b = a; b < NM; ++b) for (int d = b; d < NM; ++d) ++c;
        return c;
      }
      static constexpr int N = count();
      struct Slot { int i, j, k, ij, ik, jk; };
      Slot s[N > 0 ? N : 1];
      constexpr Tri3() : s() {
        int c = 0;
        for (int a = 0; a < NE; ++a)
          for (int b = a; b < NM; ++b)
            for (int d = b; d < NM; ++d)
              s[c++] = Slot{a, b, d, tri3At(NM, a, b), tri3At(NM, a, d), tri3At(NM, b, d)};
      }
      // slot of the monomial (a, b, d) in any order, -1 when not carried
      static int find(int a, int b, int d) {
        int x[3] = {a, b, d};
        for (int i = 0; i < 3; ++i)
          for (int j = i + 1; j < 3; ++j)
            if (x[j] < x[i]) { const int t = x[i]; x[i] = x[j]; x[j] = t; }
        int c = 0;
        for (int p = 0; p < NE; ++p)
          for (int q = p; q < NM; ++q)
            for (int r = q; r < NM; ++r, ++c) if (p == x[0] && q == x[1] && r == x[2]) return c;
        return -1;
      }
    };
    template <int NM, int NE> inline constexpr Tri3<NM, NE> tri3Tab{};

    template <int NM, int ORD, int NE = 0>
    struct jet {
      // ORD 2 with NE > 0 keeps only the second derivatives with at least one of the first NE directions: the
      // first NE rows of the packed triangle (their indices are those of the full jet, so the values are
      // bit for bit the full jet's)
      static constexpr int NR = (ORD == 2 && NE > 0) ? NE : NM;
      static constexpr int NH = ORD > 1 ? NR * NM - NR * (NR - 1) / 2 : 0;
      double v_;
      // first-order jets pad the gradient to an even length so it runs in 2-wide vector pairs
      static constexpr int NP = ORD == 1 ? (NM + 1) / 2 * 2 : NM;
      double g_[NP];
      static constexpr int NHP = (NH + 1) / 2 * 2;  // padded to vector pairs
      double h_[NHP > 0 ? NHP : 1];  // packed upper triangle, row by row
      // ORD 3: the third derivatives d3/(x_a x_b x_c), a <= b <= c, kept only when a < NE (at least one of
      // the first NE directions is in the monomial); the others are not carried
      static constexpr int NT = ORD > 2 ? Tri3<NM, NE>::N : 0;
      static constexpr int NTP = (NT + 1) / 2 * 2;
      double t_[NTP > 0 ? NTP : 1];

      // Left uninitialised: the kernel's work arrays are written before they are read
      // (a zeroing constructor cost more than the arithmetic on the short lanes).
      struct Raw {};
      inline jet() = default;
      inline jet(double v, Raw) : v_(v) {}
      // Non-explicit on purpose: the kernels write `T x = 0.0;` and mix
      // doubles into T expressions throughout.
      inline jet(double v) : v_(v) { clear(); }
      inline void clear() {
        for (int i = 0; i < NP; ++i) g_[i] = 0.0;
        for (int i = 0; i < NHP; ++i) h_[i] = 0.0;
        if constexpr (ORD > 2) for (int i = 0; i < NTP; ++i) t_[i] = 0.0;
      }
      inline double val() const { return v_; }
      static inline jet seed(double v, int j) {
        jet r(v);
        r.g_[j] = 1.0;
        return r;
      }
      // index of (i, j) in the packed Hessian
      static inline int at(int i, int j) {
        if (i > j) { const int s = i; i = j; j = s; }
        return i * NM - i * (i - 1) / 2 + (j - i);
      }
    };
    template <int N> using dualN = jet<N, 1>;
    template <int NM> using jet2 = jet<NM, 2>;

    // 2-wide gradient lanes (GCC/clang vector extension: the build is -O2, which does
    // not auto-vectorize); the pointers alias the plain double arrays
    typedef double jv2 __attribute__((vector_size(16), may_alias, aligned(8)));
    template <typename P> inline jv2* jvp(P* g) { return reinterpret_cast<jv2*>(g); }
    template <typename P> inline const jv2* jvp(const P* g) { return reinterpret_cast<const jv2*>(g); }
    inline jv2 jsplat(double x) { return jv2{x, x}; }

    // the lanes are short: the loop control costs more than the arithmetic (the trip counts are
    // the template width: fully unrolled)
#define RX_JET_UNROLL _Pragma("GCC unroll 16")

    // third-order part of a product: d3(ab) = a b3 + a3 b + sum over the 3 splits of (a1 b2 + a2 b1);
    // ACC adds to out (madd), else assigns
    template <bool ACC, int NM, int NE>
    inline __attribute__((always_inline)) void t3Prod(double *out, const double *at, const double *bt,
                                                    const double *ag, const double *ah, double av,
                                                    const double *bg, const double *bh, double bv) {
      constexpr const Tri3<NM, NE>& tb = tri3Tab<NM, NE>;
      _Pragma("GCC unroll 8")
      for (int t = 0; t < Tri3<NM, NE>::N; ++t) {
        const auto& q = tb.s[t];
        const double v = av * bt[t] + at[t] * bv + ag[q.i] * bh[q.jk] + ag[q.j] * bh[q.ik] + ag[q.k] * bh[q.ij] +
                         ah[q.ij] * bg[q.k] + ah[q.ik] * bg[q.j] + ah[q.jk] * bg[q.i];
        if constexpr (ACC) out[t] += v; else out[t] = v;
      }
    }
    // third-order part of f(a): f1 a3 + f2 (a1 a2 over the 3 splits) + f3 a1 a1 a1
    template <int NM, int NE>
    inline __attribute__((always_inline)) void t3Lift(double *out, const double *at, const double *ag,
                                                    const double *ah, double f1, double f2, double f3) {
      constexpr const Tri3<NM, NE>& tb = tri3Tab<NM, NE>;
      _Pragma("GCC unroll 8")
      for (int t = 0; t < Tri3<NM, NE>::N; ++t) {
        const auto& q = tb.s[t];
        out[t] = f1 * at[t] + f2 * (ag[q.i] * ah[q.jk] + ag[q.j] * ah[q.ik] + ag[q.k] * ah[q.ij]) +
                 f3 * ag[q.i] * ag[q.j] * ag[q.k];
      }
    }

    // r = f(a) from f, f', f'', f''': g = f' a.g, h = f' a.h + f'' a.g a.g'
    template <int NM, int ORD, int NE>
    inline jet<NM, ORD, NE> jetLift(const jet<NM, ORD, NE>& a, double f, double f1, double f2, double f3 = 0.0) {
      jet<NM, ORD, NE> r(f, typename jet<NM, ORD, NE>::Raw());
      if constexpr (ORD == 1) {
        const jv2 s = jsplat(f1);
        RX_JET_UNROLL
        for (int k = 0; k < jet<NM, ORD, NE>::NP / 2; ++k) jvp(r.g_)[k] = s * jvp(a.g_)[k];
        return r;
      } else {
        const jv2 s1 = jsplat(f1);
        RX_JET_UNROLL
        for (int k = 0; k < jet<NM, ORD, NE>::NHP / 2; ++k) jvp(r.h_)[k] = s1 * jvp(a.h_)[k];
        int p = 0;
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) {
          r.g_[i] = f1 * a.g_[i];
          if (i >= jet<NM, ORD, NE>::NR) continue;
          const jv2 s2 = jsplat(f2 * a.g_[i]);
          int j = i;
          RX_JET_UNROLL
          for (; j + 1 < NM; j += 2, p += 2) jvp(r.h_ + p)[0] += s2 * jvp(a.g_ + j)[0];
          RX_JET_UNROLL
          for (; j < NM; ++j, ++p) r.h_[p] += f2 * a.g_[i] * a.g_[j];
        }
        if constexpr (ORD > 2) t3Lift<NM, NE>(r.t_, a.t_, a.g_, a.h_, f1, f2, f3);
        return r;
      }
    }

// the lanes are short: a call per operator costs more than the arithmetic
#define RX_JET_AI inline __attribute__((always_inline))
#define RX_JET_T template <int NM, int ORD, int NE>
#define RX_JET jet<NM, ORD, NE>
    RX_JET_T RX_JET_AI RX_JET operator+(const RX_JET& a, const RX_JET& b) {
      RX_JET r(a.v_ + b.v_, typename RX_JET::Raw());
      if constexpr (ORD == 1) {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = jvp(a.g_)[k] + jvp(b.g_)[k];
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) r.g_[i] = a.g_[i] + b.g_[i];
      }
      RX_JET_UNROLL
      for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(r.h_)[k] = jvp(a.h_)[k] + jvp(b.h_)[k];
      if constexpr (ORD > 2) for (int k = 0; k < RX_JET::NTP / 2; ++k) jvp(r.t_)[k] = jvp(a.t_)[k] + jvp(b.t_)[k];
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET operator-(const RX_JET& a, const RX_JET& b) {
      RX_JET r(a.v_ - b.v_, typename RX_JET::Raw());
      if constexpr (ORD == 1) {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = jvp(a.g_)[k] - jvp(b.g_)[k];
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) r.g_[i] = a.g_[i] - b.g_[i];
      }
      RX_JET_UNROLL
      for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(r.h_)[k] = jvp(a.h_)[k] - jvp(b.h_)[k];
      if constexpr (ORD > 2) for (int k = 0; k < RX_JET::NTP / 2; ++k) jvp(r.t_)[k] = jvp(a.t_)[k] - jvp(b.t_)[k];
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET operator*(const RX_JET& a, double b) {
      RX_JET r(a.v_ * b, typename RX_JET::Raw());
      if constexpr (ORD == 1) {
        const jv2 sb = jsplat(b);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = jvp(a.g_)[k] * sb;
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) r.g_[i] = a.g_[i] * b;
      }
      {
        const jv2 sb = jsplat(b);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(r.h_)[k] = jvp(a.h_)[k] * sb;
      if constexpr (ORD > 2) for (int k = 0; k < RX_JET::NTP / 2; ++k) jvp(r.t_)[k] = jvp(a.t_)[k] * sb;
      }
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET operator*(double a, const RX_JET& b) { return b * a; }
    RX_JET_T RX_JET_AI RX_JET operator*(const RX_JET& a, const RX_JET& b) {
      RX_JET r(a.v_ * b.v_, typename RX_JET::Raw());
      if constexpr (ORD == 1) {
        const jv2 av = jsplat(a.v_), bv = jsplat(b.v_);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = jvp(a.g_)[k] * bv + av * jvp(b.g_)[k];
      } else {
        const jv2 av = jsplat(a.v_), bv = jsplat(b.v_);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(r.h_)[k] = jvp(a.h_)[k] * bv + av * jvp(b.h_)[k];
        int p = 0;
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) {
          r.g_[i] = a.g_[i] * b.v_ + a.v_ * b.g_[i];
          if (i >= RX_JET::NR) continue;
          const jv2 ai = jsplat(a.g_[i]), bi = jsplat(b.g_[i]);
          int j = i;
          RX_JET_UNROLL
          for (; j + 1 < NM; j += 2, p += 2) {
            const jv2 cross = ai * jvp(b.g_ + j)[0] + bi * jvp(a.g_ + j)[0];
            jvp(r.h_ + p)[0] += cross;
          }
          RX_JET_UNROLL
          for (; j < NM; ++j, ++p) r.h_[p] += a.g_[i] * b.g_[j] + a.g_[j] * b.g_[i];
        }
        if constexpr (ORD > 2) t3Prod<false, NM, NE>(r.t_, a.t_, b.t_, a.g_, a.h_, a.v_, b.g_, b.h_, b.v_);
      }
      return r;
    }
    // y += a * b without the product temporary (the operators' arithmetic, the Hessian
    // lanes summed in a different order)
    RX_JET_T RX_JET_AI void madd(RX_JET& y, const RX_JET& a, const RX_JET& b) {
      const jv2 av = jsplat(a.v_), bv = jsplat(b.v_);
      if constexpr (ORD == 1) {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(y.g_)[k] += jvp(a.g_)[k] * bv + av * jvp(b.g_)[k];
      } else {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(y.h_)[k] += jvp(a.h_)[k] * bv + av * jvp(b.h_)[k];
        int p = 0;
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) {
          y.g_[i] += a.g_[i] * b.v_ + a.v_ * b.g_[i];
          if (i >= RX_JET::NR) continue;
          const jv2 ai = jsplat(a.g_[i]), bi = jsplat(b.g_[i]);
          int j = i;
          RX_JET_UNROLL
          for (; j + 1 < NM; j += 2, p += 2) jvp(y.h_ + p)[0] += ai * jvp(b.g_ + j)[0] + bi * jvp(a.g_ + j)[0];
          RX_JET_UNROLL
          for (; j < NM; ++j, ++p) y.h_[p] += a.g_[i] * b.g_[j] + a.g_[j] * b.g_[i];
        }
        if constexpr (ORD > 2) t3Prod<true, NM, NE>(y.t_, a.t_, b.t_, a.g_, a.h_, a.v_, b.g_, b.h_, b.v_);
      }
      y.v_ += a.v_ * b.v_;
    }

    RX_JET_T RX_JET_AI RX_JET operator+(const RX_JET& a, double b) { RX_JET r = a; r.v_ += b; return r; }
    RX_JET_T RX_JET_AI RX_JET operator+(double a, const RX_JET& b) { return b + a; }
    RX_JET_T RX_JET_AI RX_JET operator-(const RX_JET& a, double b) { return a + (-b); }
    RX_JET_T RX_JET_AI RX_JET operator-(const RX_JET& a) { return a * -1.0; }
    RX_JET_T RX_JET_AI RX_JET operator-(double a, const RX_JET& b) { return (-b) + a; }
    RX_JET_T RX_JET_AI RX_JET operator+(const RX_JET& a) { return a; }
    RX_JET_T RX_JET_AI RX_JET inv(const RX_JET& b) {
      const double r = 1.0 / b.v_;
      return jetLift(b, r, -r * r, 2.0 * r * r * r, -6.0 * r * r * r * r);
    }
    // quotients: the value is the plain quotient, as fvar's
    RX_JET_T RX_JET_AI RX_JET operator/(const RX_JET& a, const RX_JET& b) {
      if constexpr (ORD == 1) {  // g = (a.g - q b.g) / b.v: one reciprocal, no jet product
        const double q = a.v_ / b.v_, ri = 1.0 / b.v_;
        RX_JET r(q, typename RX_JET::Raw());
        const jv2 sq = jsplat(q), sr = jsplat(ri);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = (jvp(a.g_)[k] - sq * jvp(b.g_)[k]) * sr;
        return r;
      } else {
        RX_JET r = a * inv(b);
        r.v_ = a.v_ / b.v_;
        return r;
      }
    }
    // a / b with ib = inv(b) built once: the product of the operator/ above, the value the plain quotient
    template <int NM, int ORD, int NE>
    RX_JET_AI jet<NM, ORD, NE> divInv(const jet<NM, ORD, NE>& a, const jet<NM, ORD, NE>& ib, double bv) {
      jet<NM, ORD, NE> r = a * ib;
      r.v_ = a.v_ / bv;
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET operator/(double a, const RX_JET& b) {
      RX_JET r = inv(b) * a;
      r.v_ = a / b.v_;
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET operator/(const RX_JET& a, double b) {
      RX_JET r(a.v_ / b, typename RX_JET::Raw());
      if constexpr (ORD == 1) {
        const jv2 sb = jsplat(b);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(r.g_)[k] = jvp(a.g_)[k] / sb;
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) r.g_[i] = a.g_[i] / b;
      }
      {
        const jv2 sb = jsplat(b);
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(r.h_)[k] = jvp(a.h_)[k] / sb;
      if constexpr (ORD > 2) for (int k = 0; k < RX_JET::NTP / 2; ++k) jvp(r.t_)[k] = jvp(a.t_)[k] / sb;
      }
      return r;
    }

    RX_JET_T RX_JET_AI RX_JET& operator+=(RX_JET& a, const RX_JET& b) {
      a.v_ += b.v_;
      if constexpr (ORD == 1) {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(a.g_)[k] += jvp(b.g_)[k];
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) a.g_[i] += b.g_[i];
      }
      RX_JET_UNROLL
      for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(a.h_)[k] += jvp(b.h_)[k];
      if constexpr (ORD > 2) for (int k = 0; k < RX_JET::NTP / 2; ++k) jvp(a.t_)[k] += jvp(b.t_)[k];
      return a;
    }
    RX_JET_T RX_JET_AI RX_JET& operator-=(RX_JET& a, const RX_JET& b) {
      a.v_ -= b.v_;
      if constexpr (ORD == 1) {
        RX_JET_UNROLL
        for (int k = 0; k < RX_JET::NP / 2; ++k) jvp(a.g_)[k] -= jvp(b.g_)[k];
      } else {
        RX_JET_UNROLL
        for (int i = 0; i < NM; ++i) a.g_[i] -= b.g_[i];
      }
      RX_JET_UNROLL
      for (int k = 0; k < RX_JET::NHP / 2; ++k) jvp(a.h_)[k] -= jvp(b.h_)[k];
      if constexpr (ORD > 2) for (int k = 0; k < RX_JET::NTP / 2; ++k) jvp(a.t_)[k] -= jvp(b.t_)[k];
      return a;
    }
    RX_JET_T RX_JET_AI RX_JET& operator+=(RX_JET& a, double b) { a.v_ += b; return a; }
    RX_JET_T RX_JET_AI RX_JET& operator-=(RX_JET& a, double b) { a.v_ -= b; return a; }
    RX_JET_T RX_JET_AI RX_JET& operator*=(RX_JET& a, const RX_JET& b) { a = a * b; return a; }
    RX_JET_T RX_JET_AI RX_JET& operator*=(RX_JET& a, double b) { a = a * b; return a; }
    RX_JET_T RX_JET_AI RX_JET& operator/=(RX_JET& a, const RX_JET& b) { a = a / b; return a; }
    RX_JET_T RX_JET_AI RX_JET& operator/=(RX_JET& a, double b) { a = a / b; return a; }

    // comparisons look at the value only, as fvar's
#define RX_JET_CMP(OP)                                                                  \
    RX_JET_T RX_JET_AI bool operator OP (const RX_JET& a, const RX_JET& b) { return a.v_ OP b.v_; } \
    RX_JET_T RX_JET_AI bool operator OP (const RX_JET& a, double b) { return a.v_ OP b; }           \
    RX_JET_T RX_JET_AI bool operator OP (double a, const RX_JET& b) { return a OP b.v_; }
    RX_JET_CMP(<)
    RX_JET_CMP(>)
    RX_JET_CMP(<=)
    RX_JET_CMP(>=)
    RX_JET_CMP(==)
    RX_JET_CMP(!=)
#undef RX_JET_CMP

    RX_JET_T RX_JET_AI RX_JET exp(const RX_JET& a) {
      const double e = std::exp(a.v_);
      return jetLift(a, e, e, e, e);
    }
    RX_JET_T RX_JET_AI RX_JET sqrt(const RX_JET& a) {
      const double s = std::sqrt(a.v_);
      return jetLift(a, s, 0.5 / s, -0.25 / (s * a.v_), 0.375 / (s * a.v_ * a.v_));
    }
    RX_JET_T RX_JET_AI RX_JET log(const RX_JET& a) {
      const double n = std::numeric_limits<double>::quiet_NaN();
      if (a.v_ < 0.0) return jetLift(a, n, n, n);
      return jetLift(a, std::log(a.v_), 1.0 / a.v_, -1.0 / (a.v_ * a.v_), 2.0 / (a.v_ * a.v_ * a.v_));
    }
    RX_JET_T RX_JET_AI RX_JET square(const RX_JET& a) { return jetLift(a, a.v_ * a.v_, 2.0 * a.v_, 2.0, 0.0); }
    RX_JET_T RX_JET_AI RX_JET pow(const RX_JET& a, double b) {
      return jetLift(a, std::pow(a.v_, b), b * std::pow(a.v_, b - 1.0), b * (b - 1.0) * std::pow(a.v_, b - 2.0),
                     b * (b - 1.0) * (b - 2.0) * std::pow(a.v_, b - 3.0));
    }
    RX_JET_T RX_JET_AI RX_JET pow(const RX_JET& a, const RX_JET& b) {
      RX_JET r = exp(b * log(a));
      r.v_ = std::pow(a.v_, b.v_);
      return r;
    }
    RX_JET_T RX_JET_AI RX_JET pow(double a, const RX_JET& b) {
      RX_JET r = exp(b * std::log(a));
      r.v_ = std::pow(a, b.v_);
      return r;
    }
    // fabs/abs: fvar's branch structure (value and derivative flip with the sign)
    RX_JET_T RX_JET_AI RX_JET fabs(const RX_JET& a) {
      if (std::isnan(a.v_)) {
        const double n = std::numeric_limits<double>::quiet_NaN();
        return jetLift(a, std::fabs(a.v_), n, n);
      }
      if (a.v_ > 0.0) return a;
      if (a.v_ < 0.0) return -a;
      return RX_JET(0.0);
    }
    RX_JET_T RX_JET_AI RX_JET abs(const RX_JET& a) { return fabs(a); }
    RX_JET_T RX_JET_AI double value_of(const RX_JET& a) { return a.v_; }
#undef RX_JET
#undef RX_JET_UNROLL
#undef RX_JET_AI
#undef RX_JET_T

  }
}

namespace std {
  template <int NM, int ORD, int NE>
  struct numeric_limits<stan::math::jet<NM, ORD, NE> > : public numeric_limits<double> {};
}

namespace Eigen {
  // The costs are deliberately those of stan's fvar (Eigen_NumTraits.hpp), not
  // scaled by the width: Eigen uses them to decide how far to unroll a small
  // matrix product, and a different unrolling reassociates the sum.
  template <int NM, int ORD, int NE>
  struct NumTraits<stan::math::jet<NM, ORD, NE> > : GenericNumTraits<stan::math::jet<NM, ORD, NE> > {
    enum {
      RequireInitialization = 1,
      ReadCost = 2 * NumTraits<double>::ReadCost,
      AddCost = 2 * NumTraits<double>::AddCost,
      MulCost = 3 * NumTraits<double>::MulCost + NumTraits<double>::AddCost
    };
    static int digits10() { return std::numeric_limits<double>::digits10; }
  };
  template <int NM, int ORD, int NE, typename BinaryOp>
  struct ScalarBinaryOpTraits<stan::math::jet<NM, ORD, NE>, double, BinaryOp> {
    typedef stan::math::jet<NM, ORD, NE> ReturnType;
  };
  template <int NM, int ORD, int NE, typename BinaryOp>
  struct ScalarBinaryOpTraits<double, stan::math::jet<NM, ORD, NE>, BinaryOp> {
    typedef stan::math::jet<NM, ORD, NE> ReturnType;
  };
  template <int NM, int ORD, int NE, typename BinaryOp>
  struct ScalarBinaryOpTraits<stan::math::jet<NM, ORD, NE>, int, BinaryOp> {
    typedef stan::math::jet<NM, ORD, NE> ReturnType;
  };
  template <int NM, int ORD, int NE, typename BinaryOp>
  struct ScalarBinaryOpTraits<int, stan::math::jet<NM, ORD, NE>, BinaryOp> {
    typedef stan::math::jet<NM, ORD, NE> ReturnType;
  };
}
#endif
