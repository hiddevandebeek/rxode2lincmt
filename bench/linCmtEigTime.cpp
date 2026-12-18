// instructions: forward lanes vs the eigenbasis operator per scenario (callgrind): timeEig which q part reps scen
#define COV_NO_MAIN
#include "linCmtEigCov.cpp"
template <int N, int Q = 3> double tm(Cs<N> cs, int sc, int q, int part, const int *eta) {
  Model<N> M = {cs.ncmt, cs.oral, {0}};
  for (int l = 0; l < N; ++l) M.p[l] = cs.p[l];
  M.build();
  const int c = M.oral;
  std::vector<Rec> R = mkR(sc, M.oral);
  const int nr = R.size();
  std::vector<double> s0 = mkSeeds(R, 0, 0);
  double o = 0;
  if (part == 1) {
    if (q == 0) { Amts<jet<N, 1> > yp, yk; recForward(M.d1, R, yp, yk); for (int k = 0; k < nr; ++k) o += s0[k] * yk[k][c].g_[0]; }
    else { Amts<jet<N, 2> > yp, yk; recForward(M.d2, R, yp, yk); for (int k = 0; k < nr; ++k) o += s0[k] * yk[k][c].h_[1]; }
    return o;
  }
  if (q == 0) {
    Micro<double> mc = mkMicro<double>(M.ncmt, M.oral, M.p);
    EigSys<double> es; makeEig(mc, es);
    EigCache<double> ch; std::vector<double> w, sdz(nr, 0.0);
    eigForward(es, ch, R, w);
    EigBars<double> b; eigReverse(es, ch, R, w, s0, sdz, b);
    return b.k10;
  }
  using J = jet<Q, 1>;
  J pt[N]; for (int l = 0; l < N; ++l) { pt[l] = J(M.p[l]); for (int e = 0; e < Q; ++e) if (eta[e] == l) pt[l].g_[e] = M.p[l]; }
  EigSys<J> ej; makeEig(mkMicro<J>(M.ncmt, M.oral, pt), ej);
  EigCache<J> chj; std::vector<J> wj; eigForward(ej, chj, R, wj);
  std::vector<Co<Q> > scs(nr), sds(nr);
  for (int k = 0; k < nr; ++k) { coZero(sds[k]); coZero(scs[k]); scs[k].v[0] = s0[k]; scs[k].v[1] = 0.1 * s0[k]; }
  EigBars<Co<Q> > bc; eigReverse(ej, chj, R, wj, scs, sds, bc);
  return bc.k10.v[0];
}
int main(int argc, char **argv) {
  const int which = atoi(argv[1]), q = atoi(argv[2]), part = atoi(argv[3]), reps = atoi(argv[4]), sc = atoi(argv[5]);
  const int e1[3] = {0, 1, 2}, e2[3] = {0, 1, 4}, e3[3] = {0, 1, 6}, i1[3] = {0, 1, 1}, i2[3] = {0, 1, 2}, i3[3] = {0, 1, 4};
  double s = 0;
  for (int r = 0; r < reps; ++r) {
    if (which == 1) s += tm<3>({1, 1, {2, 10, 1.5}}, sc, q, part, e1);
    else if (which == 2) s += tm<5>({2, 1, {4, 40, 8, 80, 1}}, sc, q, part, e2);
    else if (which == 3) s += tm<7>({3, 1, {4, 40, 8, 80, 3, 200, 1}}, sc, q, part, e3);
    else if (which == 7) s += tm<2, 2>({1, 0, {2, 10}}, sc, q, part, i1);
    else if (which == 4) s += tm<2>({1, 0, {2, 10}}, sc, q, part, i1);
    else if (which == 5) s += tm<4>({2, 0, {4, 40, 8, 80}}, sc, q, part, i2);
    else s += tm<6>({3, 0, {4, 40, 8, 80, 3, 200}}, sc, q, part, i3);
  }
  printf("%g\n", s);
  return 0;
}
