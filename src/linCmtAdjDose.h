#ifndef __LINCMTADJDOSE_H__
#define __LINCMTADJDOSE_H__
// The dosing records of one subject as a list of events and steps, and the one jump rule for all of them (doseJump()).
// An estimated f(), alag(), rate() or dur() is a lane next to the slots of the kernel
// (its kind and compartment, laneDose()).  When that parameter's derivative differs between the doses (a covariate or
// an occasion on alag(), an additive term), the lanes are directions instead, and each dosing record gives the weights
// d parameter / d direction (DoseBuild::weights()).
// One event moves the amounts and the infusion rates b at the time t:
//   x+ = (1 - drop) x- + d e_cmt,   b+ = b- + r,   with d, drop, r and t functions of the lanes of its compartment;
// between two events the amounts follow x' = K x + b, so a lane also enters through b while an infusion runs.
#include "linCmtTape.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace lck {
  // lane codes >= LANE_DOSE: LANE_DOSE + 4 * compartment + kind
  enum { LANE_DOSE = 7, OBS_MAXQ = LANE_DOSE + 16 };
  // the most directions of a weighted list (DoseBuild::weights()), at least the 16 lanes of an unweighted one
  enum { DOSE_DIRS = 16 };
  enum { DOSE_F = 0, DOSE_LAG, DOSE_RATE, DOSE_DUR };
  inline int laneDose(int cmt, int kind) { return LANE_DOSE + 4 * cmt + kind; }

  // a dosing record: at, the segment it comes before; amt: the amount (bolus, replace, multiply, modeled rate or
  // duration) before f(), or the rate of a fixed infusion before f(); rate: the rate of a modeled infusion; on: the
  // start of the infusion a STOP ends (-1: none is running)
  struct DoseRec {
    enum { BOLUS, REPLACE, MULT, OFF, RESET, FIXED_RATE, FIXED_DUR, MODEL_RATE, MODEL_DUR, STOP, ON, ZERO_DUR };
    int at, type, cmt;
    double amt, rate;
    int on;
    double f = NAN;                                     // the f() the solve applied to it (NaN: not told)
  };
  struct DoseEv {
    int cmt = 0, n = 0, rec = -1;                       // rec: DoseRec::at
    int lane[DOSE_DIRS] = {0};                          // the lanes that move this event
    double d = 0.0, drop[4] = {0.0, 0.0, 0.0, 0.0};
    // first derivatives: time, d and the kept share 1 - drop
    double t1[DOSE_DIRS] = {0.0}, d1[DOSE_DIRS] = {0.0}, m1[DOSE_DIRS] = {0.0};
    double t2[4][4] = {{0.0}};                          // second derivatives of the time (d, drop linear), n <= 4
    int b0 = 0, b1 = 0;                                 // the rates before and after (DoseSeq::rate)
    bool drops = false;                                 // any drop
    int off0 = 0, off1 = 0;                             // turned off before and after (bit 0 depot, 1 central)
  };
  // the events [e0, e1), a steady state (ss: its record, -1 without), then a step of dt at rates b
  struct DoseSeg { double dt = 0.0; int b = 0, e0 = 0, e1 = 0, ss = -1, off = 0; };

  struct DoseSeq {
    int mk = 0, m = 0;                                  // kernel lanes (first), all lanes
    std::vector<DoseSeg> seg;
    std::vector<DoseEv> ev;
    // sets of rates: value, lanes, pairs of lanes; each (depot, central)
    std::vector<double> rb;
    size_t width() const { return 2 * (size_t)(1 + (m - mk) + (m - mk) * (m - mk)); }
    const double *rate(int i) const { return &rb[(size_t)i * width()]; }
    static bool any(const double *r) { return r[0] != 0.0 || r[1] != 0.0; }
    static const double *r1(const double *b, int z) { return b + 2 * (1 + z); }
    const double *r2(const double *b, int z, int y) const { return b + 2 * (1 + (m - mk) * (1 + z) + y); }
  };

  // the records of a solve without an estimated dose parameter (their doses and rates hold f(), lag and length): events
  // without lanes
  inline void doseSeqOf(const std::vector<Rec>& R, int nSlot, DoseSeq& q) {
    q.mk = q.m = nSlot;
    q.seg.resize(R.size()); q.ev.clear(); q.rb.resize(2 * R.size());
    auto put = [&](const Rec& r, int cmt, double d, bool drops) {
      q.ev.emplace_back();
      DoseEv& e = q.ev.back();
      e.cmt = cmt; e.d = d; e.drops = drops;
      if (drops) std::copy(r.drop, r.drop + 4, e.drop);
    };
    for (size_t k = 0; k < R.size(); ++k) {
      const Rec& r = R[k];
      DoseSeg& s = q.seg[k];
      s.dt = r.dt; s.b = (int)k; s.off = r.off & 3; s.ss = r.ss != 0 ? (int)k : -1; s.e0 = (int)q.ev.size();
      q.rb[2 * k] = r.rd; q.rb[2 * k + 1] = r.rc;
      const bool drops = hasDrop(r);
      if (drops || (r.ss == 0 && r.amt != 0.0)) put(r, r.cmt, r.ss == 0 ? r.amt : 0.0, drops);
      for (int i = 0; i < TAPE_N && r.ss == 0; ++i) if (r.more[i] != 0.0) put(r, i, r.more[i], false);
      s.e1 = (int)q.ev.size();
    }
  }

  // x+(t) = D x-(t) + d at the time t of the event; at a fixed time next to it, with f the flow on either side,
  //   T_s+ = D (T_s- + t_s f-) + D_s x- + d_s - t_s f+
  // o: the coordinates of an amount vector X (flow, hold, drop, add1, amount, axpy); T: its derivatives in the m lanes.
  // A turned-off compartment does not flow (hold() zeroes its rows of a flow).
  // One set of parameters serves both sides: a covariate changes them at a time of the data (rxode2 keeps the data time
  // of a lagged dose as a record), never at the moving time of an event.
  template <class X, class Ops>
  void doseJump(const DoseEv& e, const double *b0, const double *b1, int m, X& x, X *T, const Ops& o) {
    if (e.n == 0) {                                     // no estimated parameter moves it: D x + d alone
      if (e.drops) for (int s = 0; s < m; ++s) o.drop(e, T[s]);
      if (e.drops) o.drop(e, x);
      if (e.d != 0.0) o.add1(e.d, e.cmt, x);
      return;
    }
    const X x0 = x;
    X f0 = o.flow(x, b0);
    if (e.off0) o.hold(e.off0, f0);
    for (int i = 0; i < e.n; ++i) o.axpy(e.t1[i], f0, T[e.lane[i]]);
    o.drop(e, x);
    o.add1(e.d, e.cmt, x);
    X f1 = o.flow(x, b1);
    if (e.off1) o.hold(e.off1, f1);
    for (int s = 0; s < m; ++s) o.drop(e, T[s]);
    for (int i = 0; i < e.n; ++i) {
      X& t = T[e.lane[i]];
      o.add1(e.d1[i] + e.m1[i] * o.amount(e.cmt, x0), e.cmt, t);
      o.axpy(-e.t1[i], f1, t);
    }
  }

  class DoseBuild {
    DoseSeq& q;
    const int oral;
    bool has[4][4];                                     // [compartment][kind] is estimated
    double val[4][4];
    const int nz;                                       // dose lanes, or directions
    std::vector<double> w;                              // [compartment][kind][nz]: d parameter / d lane
    // w: the weights of the record that started the infusion
    struct Inf { bool on = false; int cmt = 0; double r = 0.0, r1[4], r2[4][4], t1[4], t2[4][4], t0 = 0.0, F = 1.0;
                 std::vector<double> w;
                 int reread = -1;                        // a modeled infusion: DOSE_RATE or DOSE_DUR
                 double n = 1.0, every = 0.0; };         // n equal ones, t0 the oldest's, the next `every` later
    std::vector<Inf> inf;                               // per record: the infusion it started
    int cur = 0;                                        // the running rates
    double clock = 0.0;
    int held = 0;                                       // turned-off compartments (DoseEv::off0)
    int bit(int cmt) const { return oral && cmt == 0 ? 1 : (cmt == oral ? 2 : 0); }
    // relative: the lanes of f(), rate() and dur() are derivatives in the logarithm, each dose with its own value, so a
    // parameter that changes between the doses by a factor needs no more than its relative derivative
    const bool relative;

    static int lead(const int *lane, int m) {           // the kernel's lanes
      int k = 0;
      while (k < m && lane[k] < LANE_DOSE) ++k;
      return k;
    }
    const double *weightsOf(int cmt) const { return w.data() + (size_t)(4 * nz) * cmt; }
    // the sum over the four kinds of v times their weight in direction z; false: none moves with z
    bool along(const double *wc, int z, const double *v, double& out) const {
      bool any = false;
      out = 0.0;
      for (int i = 0; i < 4; ++i) {
        const double a = wc[(size_t)i * nz + z];
        if (a == 0.0) continue;
        any = true;
        out += a * v[i];
      }
      return any;
    }
    double along2(const double *wc, int z, int y, const double (*v)[4]) const {
      double row[4], out = 0.0;
      for (int i = 0; i < 4; ++i) along(wc, y, v[i], row[i]);
      along(wc, z, row, out);
      return out;
    }

    // one more set of rates, the running one plus sign times the infusion
    void addRate(const Inf& f, double sign) {
      const size_t width = q.width();
      const std::vector<double> old(q.rate(cur), q.rate(cur) + width);
      cur = (int)(q.rb.size() / width);
      q.rb.insert(q.rb.end(), old.begin(), old.end());
      double *b = &q.rb[(size_t)cur * width];
      const int c = oral && f.cmt == 0 ? 0 : 1;
      b[c] += sign * f.r;
      for (int z = 0; z < nz; ++z) {
        double v = 0.0;
        if (!along(f.w.data(), z, f.r1, v)) continue;
        b[2 * (1 + z) + c] += sign * v;
        for (int y = 0; y < nz; ++y) b[2 * (1 + nz * (1 + z) + y) + c] += sign * along2(f.w.data(), z, y, f.r2);
      }
    }
    // the rate and the length of an infusion as functions of (f, lag, rate, dur)
    Inf start(const DoseRec& r) const {
      Inf f;
      f.on = true; f.cmt = r.cmt; f.t0 = clock; f.F = val[r.cmt][DOSE_F];
      f.w.assign(weightsOf(r.cmt), weightsOf(r.cmt) + 4 * nz);
      std::fill(f.r1, f.r1 + 4, 0.0); std::fill(&f.r2[0][0], &f.r2[0][0] + 16, 0.0);
      std::fill(f.t1, f.t1 + 4, 0.0); std::fill(&f.t2[0][0], &f.t2[0][0] + 16, 0.0);
      f.t1[DOSE_LAG] = 1.0;
      const double F = val[r.cmt][DOSE_F], R = r.rate, D = val[r.cmt][DOSE_DUR];
      if (r.type == DoseRec::FIXED_RATE) f.r = r.amt;   // the length f (table's length): see stop()
      if (r.type == DoseRec::FIXED_DUR) { f.r = F * r.amt; f.r1[DOSE_F] = r.amt; }
      if (r.type == DoseRec::MODEL_RATE) {              // length f amt / rate
        f.reread = DOSE_RATE;
        f.r = R; f.r1[DOSE_RATE] = 1.0;
        f.t1[DOSE_F] = r.amt / R; f.t1[DOSE_RATE] = -F * r.amt / (R * R);
        f.t2[DOSE_F][DOSE_RATE] = f.t2[DOSE_RATE][DOSE_F] = -r.amt / (R * R);
        f.t2[DOSE_RATE][DOSE_RATE] = 2.0 * F * r.amt / (R * R * R);
      }
      if (r.type == DoseRec::MODEL_DUR) {               // rate f amt / dur
        f.reread = DOSE_DUR;
        f.r = R; f.t1[DOSE_DUR] = 1.0;
        const double dr = has[r.cmt][DOSE_DUR] ? r.amt / D : R / F;
        f.r1[DOSE_F] = dr; f.r1[DOSE_DUR] = -R / D;
        f.r2[DOSE_F][DOSE_DUR] = f.r2[DOSE_DUR][DOSE_F] = -dr / D;
        f.r2[DOSE_DUR][DOSE_DUR] = 2.0 * R / (D * D);
      }
      if (relative) {                                   // first order only
        const double by[4] = {F, 1.0, R, D};
        for (int i = 0; i < 4; ++i) { f.r1[i] *= by[i]; f.t1[i] *= by[i]; }
      }
      return f;
    }
    // the derivatives per kind as those of the lanes; wc: the weights of the record's compartment
    void lanes(DoseEv& e, const double *wc, const double *t1, const double (*t2)[4], const double *d1,
               const double *m1) const {
      for (int z = 0; z < nz; ++z) {
        double t = 0.0, d = 0.0, m = 0.0;
        if (!along(wc, z, t1, t)) continue;
        along(wc, z, d1, d); along(wc, z, m1, m);
        const int k = e.n++;
        e.lane[k] = q.mk + z;
        e.t1[k] = t; e.d1[k] = d; e.m1[k] = m;
      }
      if (!t2 || e.n > 4) return;
      for (int k = 0; k < e.n; ++k)
        for (int l = 0; l < e.n; ++l) e.t2[k][l] = along2(wc, e.lane[k] - q.mk, e.lane[l] - q.mk, t2);
    }
    void off(int cmt) {                                 // the infusions into cmt (-1: all) end without a stop
      for (Inf& f : inf) if (f.on && (cmt < 0 || f.cmt == cmt)) { addRate(f, -f.n); f.on = false; }
    }
    // the compartments on and off after record r
    void turn(const DoseRec& r) {
      if (r.type == DoseRec::OFF) held |= bit(r.cmt);
      else if (r.type == DoseRec::RESET) held = 0;              // rxode2 turns every compartment on at a reset
      else if (r.type != DoseRec::STOP) held &= ~bit(r.cmt);    // and a dose its own
    }
    // what of a stop's time depends on the solved length of the infusion of type (relative: in the logarithms)
    void stopTimes(Inf& f, int type, double F) const {
      const double len = clock - f.t0;
      if (type == DoseRec::FIXED_RATE) f.t1[DOSE_F] = len / (relative ? 1.0 : F);
      if (type != DoseRec::MODEL_RATE) return;          // length f amt / rate, f() possibly fixed, without a lane
      f.t1[DOSE_RATE] = relative ? -len : -len / f.r;
      f.t2[DOSE_RATE][DOSE_RATE] = 2.0 * len / (f.r * f.r);
    }
    void zeroDur(DoseEv& e, const double *wc, const double *d1) const {
      static const double none[4] = {0.0, 0.0, 0.0, 0.0};
      const double half[4] = {0.0, 1.0, 0.0, relative ? 0.0 : 0.5};
      lanes(e, wc, half, nullptr, d1, none);
    }
    // the end of the infusion r.on started
    void stopOf(const DoseRec& r, DoseEv& e) {
      static const double none[4] = {0.0, 0.0, 0.0, 0.0};
      if (r.on < 0 || !inf[r.on].on) return;
      Inf f = inf[r.on];
      Inf &left = inf[r.on];                            // the oldest of n equal ones stops
      left.on = (left.n -= 1.0) > 0.0;
      left.t0 += left.every;
      stopTimes(f, kind[r.on], f.F);
      addRate(f, -1.0);
      lanes(e, f.w.data(), f.t1, f.t2, none, none);
    }

  public:
    // lane, value: the subject's lanes and the values of the dose parameters among them.  dirs > 0: the m = dirs
    // lanes are directions, every parameter moves with them by weights(), and no derivative is in the logarithm.
    DoseBuild(DoseSeq& s, int oral_, const int *lane, const double *value, int m, bool relative_ = false, int dirs = 0)
      : q(s), oral(oral_), nz(dirs > 0 ? dirs : m - lead(lane, m)), relative(relative_ && dirs == 0) {
      q.m = m; q.mk = m - nz;
      w.assign((size_t)16 * nz, 0.0);
      for (int c = 0; c < 4; ++c)
        for (int k = 0; k < 4; ++k) { has[c][k] = dirs > 0; val[c][k] = k == DOSE_F ? 1.0 : 0.0; }
      for (int e = q.mk; dirs == 0 && e < m; ++e) {
        const int l = lane[e] - LANE_DOSE;
        has[l / 4][l % 4] = true; val[l / 4][l % 4] = value[e];
        w[(size_t)l * nz + e - q.mk] = 1.0;
      }
      q.rb.assign(q.width(), 0.0);
    }
    // d parameter / d direction of the next record into cmt: p[kind * DOSE_DIRS + direction]
    void weights(int cmt, const double *p) {
      for (int k = 0; k < 4; ++k)
        std::copy(p + k * DOSE_DIRS, p + k * DOSE_DIRS + nz, w.begin() + (size_t)(4 * cmt + k) * nz);
    }
    double weight(int cmt, int kind, int z) const { return weightsOf(cmt)[(size_t)kind * nz + z]; }
    // the f() record r got in the solve (and the length of a modeled duration, which it gives), for a caller
    // without the values
    void applied(const DoseRec& r, double f) {
      if (r.type == DoseRec::STOP || r.type == DoseRec::OFF || r.type == DoseRec::RESET ||
          r.type == DoseRec::ON) return;
      val[r.cmt][DOSE_F] = f;
      if (r.type == DoseRec::MODEL_DUR) val[r.cmt][DOSE_DUR] = f * r.amt / r.rate;
    }
    // rxode2 re-reads a modeled rate() or dur() at each data record while the infusion runs (rxode2#1586), this list
    // keeps the start's.  p: the weights of such a record, as weights() takes them, all compartments.  true: they
    // differ from those of a running infusion, so its derivatives are not the solve's, even where the rates are equal
    bool rereads(const double *p) const {
      for (const Inf& f : inf) {
        if (!f.on || f.reread < 0) continue;
        const double *a = f.w.data() + (size_t)f.reread * nz, *b = p + (size_t)(4 * f.cmt + f.reread) * DOSE_DIRS;
        if (!std::equal(a, a + nz, b)) return true;
      }
      return false;
    }
    double now() const { return clock; }
    const double *rateNow() const { return q.rate(cur); }
    // an infusion that started `age` ago, in a state that holds it already (a steady state); one record, as event().
    // n: that many equal ones as one, each `every` younger than the one before; each has its stop
    void running(const DoseRec& r, double age, double n = 1.0, double every = 0.0) {
      Inf f = start(r);
      f.t0 = clock - age;
      f.n = n;
      f.every = every;
      addRate(f, n);
      inf.push_back(f);
      kind.push_back(r.type);
    }
    // a steady state into cmt ends the infusions and turns on its own compartment
    void steady(int cmt) { off(-1); held &= ~bit(cmt); }
    int heldNow() const { return held; }
    void event(const DoseRec& r) {
      static const double none[4] = {0.0, 0.0, 0.0, 0.0}, lag[4] = {0.0, 1.0, 0.0, 0.0};
      DoseEv e;
      e.cmt = r.cmt; e.rec = r.at; e.b0 = cur; e.off0 = held;
      const double *wc = weightsOf(r.cmt);
      turn(r);
      e.off1 = held;
      double d1[4] = {0.0, 0.0, 0.0, 0.0}, m1[4] = {0.0, 0.0, 0.0, 0.0};
      const double F = val[r.cmt][DOSE_F], one = relative ? F : 1.0;
      Inf f;
      switch (r.type) {
      case DoseRec::REPLACE: e.drop[r.cmt] = 1.0;       // and the amount of a bolus
        // fall through
      case DoseRec::BOLUS: e.d = F * r.amt; d1[DOSE_F] = one * r.amt; lanes(e, wc, lag, nullptr, d1, m1); break;
      // an infusion of length D -> 0 is, to first order, a bolus D / 2 later
      case DoseRec::ZERO_DUR: e.d = F * r.amt; d1[DOSE_F] = one * r.amt; zeroDur(e, wc, d1); break;
      case DoseRec::MULT:
        e.drop[r.cmt] = 1.0 - F * r.amt; m1[DOSE_F] = one * r.amt;
        lanes(e, wc, lag, nullptr, d1, m1);
        break;
      case DoseRec::OFF: e.d = r.amt; e.drop[r.cmt] = 1.0; off(r.cmt); break;  // at its data time: no alag()
      case DoseRec::ON: e.d = r.amt; break;             // an initial amount, or nothing
      case DoseRec::RESET: std::fill(e.drop, e.drop + 4, 1.0); off(-1); break;
      case DoseRec::STOP: stopOf(r, e); break;
      default:
        f = start(r);
        addRate(f, 1.0);
        lanes(e, wc, lag, nullptr, none, none);
      }
      inf.push_back(r.type >= DoseRec::FIXED_RATE && r.type < DoseRec::STOP ? f : Inf());
      kind.push_back(r.type);
      e.b1 = cur;
      for (double x : e.drop) e.drops = e.drops || x != 0.0;
      q.ev.push_back(e);
    }
    // the step after the events so far
    void step(double dt) {
      DoseSeg s;
      s.dt = dt; s.b = cur; s.off = held; s.e0 = q.seg.empty() ? 0 : q.seg.back().e1; s.e1 = (int)q.ev.size();
      q.seg.push_back(s);
      clock += dt;
    }
    // the last step done again, over another dt (a model that mixes linCmt() with ODEs)
    void restep(double dt) {
      clock += dt - q.seg.back().dt;
      q.seg.back().dt = dt;
    }

  private:
    std::vector<int> kind;                              // per record: its type
  };
}  // namespace lck
#endif
