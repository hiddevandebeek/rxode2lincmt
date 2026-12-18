#include <cstdio>
#include <cmath>
#include <vector>
#include <algorithm>
#define main revMain
#include "linCmtReverse.cpp"
#undef main
#include "linCmtEigZ1.h"
using namespace lck;
// reference: exp[x_0..x_{d-1}] = sum_m h_{m-d+1}(x_0..x_{d-1}) / m!  (long double, 80 terms, exact at ties)
static long double ref(const double *x, int d) {
  long double h[90] = {1.0L};
  for (int i = 0; i < d; ++i) for (int n = 1; n < 90; ++n) h[n] += (long double)x[i] * h[n - 1];
  long double s = 0, f = 1; for (int m = 2; m <= d - 1; ++m) f /= m;
  for (int n = 0; n < 80; ++n) { s += h[n] * f; f /= (n + d); }
  return s;
}
int main() {
  double worst = 0;
  const double base[] = {-0.8, -0.3, -2.5, -0.01, 0, -1.7};
  const double gaps[] = {0, 1e-9, 1e-6, 1e-3, 0.2, 0.7, 3};
  int cnt = 0;
  for (double b : base) for (double g1 : gaps) for (double g2 : gaps) for (double g3 : gaps) for (int d = 2; d <= 4; ++d) {
    double x[4] = {b, b + g1, b - g2, b + g3 - g1}, e[4];
    for (int i = 0; i < 4; ++i) e[i] = std::exp(x[i]);
    const double v = zdd(x, e, d); const long double r = ref(x, d);
    const double er = std::fabs(v - (double)r) / std::fabs((double)r);
    worst = std::fmax(worst, er); ++cnt;
  }
  printf("zdd vs long-double series: %d cases, max rel err %.2e\n", cnt, worst);
  return 0;
}
