# rxode2lincmt (development version)

## New features

* A `linCmt()` model beside ODEs that reads a second derivative (`which1 = -20`, `-21`) no longer corrupts memory (R
  aborted) at a steady-state infusion: the rates rxode2 evaluates at a dose it pushed itself, which has no record, read
  outside the solved rows.  Such calls, and those of rxode2's look at the rates around an added steady state, now change
  nothing in what `linCmtB()` keeps.
  The same holds for the rates it evaluates at the start and stop of an infusion's phase in a steady state: the second
  derivatives of such a model, solved cycle by cycle, continued from those calls and were wrong.
  They are now those of the last cycle's fixed point, as rxode2 accelerates the cycles
  (`ssMethod = "anderson"`): `NA` when it stops before the steady state is reached.
* The eta carry reads `NA` with `covsInterpolation = "midpoint"` where a covariate changes and only the derivatives,
  not the values, of the parameters show it (`cl = tv + eta * WT` at `eta = 0`); it took the derivatives of one of the
  two records.

* A lag time far longer than the dosing interval of a steady-state dose made the `alag()` derivative list one dose per
  interval of the lag: at an infinite lag without end, until all memory was used.  A regimen is one entry now, whatever
  the lag or infusion length (a dose after the last observation finds it too), and a length that is not finite gives
  `NA`.
* A steady-state dose given while central is turned off (`ss = 1`, `2`) filled central from the closed form (the same
  model written as ODEs: empty).  Only the depot fills now, in the values, the derivatives and the eta carry.
* The dose derivatives (`which1 = -16`) of a subject solved a second time, as a fit does, start again: they could be
  `NA` or those of the solve before.  They are also right after a reset that sets the time back (a second period), and
  for two steady states at one time.
* The first-order eta carry (`which1 = -5` to `-7`, what a fit of a model with a time-varying parameter uses)
  follows a turned-off compartment: the record empties it in the carry as in the amounts, and each interval is
  propagated with the compartments that were off over it (a read after the solve took those of its last record).  With
  the central compartment turned off (`evid = 230`) the gradient was wrong without a message.
* `.linCmtCapabilities()` lists `"compOff"`: rxode2 turns a `linCmt()` compartment off only with it.
* The eta carry (`which1 = -30` to `-38`): a compartment turned off starts again from 0; `ss = 2` as the subject's
  first record no longer counts a modeled `f()` twice; a steady state takes its own record's derivatives with
  `covsInterpolation = "locf"`; a second-order `f()` on an infusion gives `NA`, not 0.
* The second derivatives (`-20`, `-21`) of an oral model after `ss = 2` as the first record had a step too many.

* A per-dose derivative of `f()`, `alag()`, `rate()` or `dur()` is `NA` when the row where the dose acts
  reads other covariates than the dose record (for instance a covariate that changes inside the lag
  window); it was a wrong number.  Likewise while a modeled `rate()` or `dur()` infusion runs over a data record
  whose covariates change its value or derivative (rxode2 re-reads them there).

- A costate-sweep (adjoint) kernel on the one-kernel `linCmt()` solve: `linCmtAdjTape()` records one row per solved
  interval, `linCmtAdjObs()` returns the first and the contracted second derivatives of the central amounts with
  respect to the PK slots that carry an eta (what a FOCEi gradient needs) from one forward and one backward pass.
  One to three compartments, with or without a depot, bolus and infusion doses, steady state.  The entries are
  registered with `R_RegisterCCallable()`; nothing in the forward solve changes.  Reset, replace, multiply and
  compartment-off records, doses into any compartment and several doses on one record are transposed.  A multiply
  record scales by `f()` times its amount, as rxode2 applies it (from rxode2's `rxode2LinCmtDoseRec()`; without it
  such a subject is refused).  Refused (`why = 4`): a depot steady-state infusion next to a central rate.  Zero,
  equal and nearly equal rates (for example `q = 0`) are served in double-double arithmetic by the same sweep.
- `linCmtAdjObs()`, repaired: a fixed modeled `f()` beside dose parameters is the one the solve applied (such
  subjects were refused); the Hessian during a depot infusion with central turned off was wrong; a reset right after
  a steady state.  Refused by name (`why = 4`): a peripheral compartment that is fed and returns nothing (`k21 = 0`
  or `k31 = 0`) at a steady state or with central turned off, a steady state with `tau <= 0`, and close rates with
  `k10 < 0`.  The forward solve with central turned off and `k21 = 0` no longer gives `NaN`.
- A steady-state dose given while central is turned off (`ss = 1`, `2`) filled central from the closed form (the same
  model written as ODEs: empty).  Only the depot fills now, in the solve and in `linCmtAdjObs()`, which refused such a
  dose into the depot before.

- `linCmtAdjObs()` takes bioavailability, lag time, rate and duration of a dose as more parameters next to the slots
  (`laneVal`, layout version 2); a steady-state dose with such a parameter is refused (`why = 4`).
- `linCmtThird()` returns weighted sums of the concentration with their derivatives in the slots to the third order,
  from the same tape and the same dosing records as `linCmtAdjObs()`.  Both give an observation right behind a dosing
  record a row of its own.  An estimated `f()`, `alag()`, `rate()` or `dur()` is a lane there too, in `linCmtThird()` to
  the third order (`laneVal`, layout version 2), and `order = 2` gives the sums without their third derivatives.
- `linCmtAdjTape(ind, 2)` starts a tape for a model that reads no `linCmt()` derivative: its rows are solved for their
  amounts only.
- The depot and central compartments of a `linCmt()` model can be turned off (`EVID = 2`, negative `cmt`).  While one is
  off its amount is held and nothing flows out of or into it, as in the same model written as ODEs; values and
  sensitivities are exact.  It needs an rxode2 that gives `ind->on` to rxode2lincmt.
  `linCmtAdjObs()` and `linCmtThird()` serve them too.  `linCmtAdjObs()` also serves a reset in a model with `cmt(0)`
  (its derivatives were silently wrong) and initial amounts beside dose parameters (were refused).

- `linCmtB(which1 = -16)` gives the sensitivity of a `linCmt()` model to every modeled `f()`, `alag()`, `rate()` and
  `dur()` at every kind of dosing record: bolus, infusions, overlapping infusions, replace, multiply, reset and steady
  state (`ss = 1`, `2`, `3` and constant infusions).  Those of `rate()` and `dur()` did not exist, and that of `f()` was
  wrong for infusions given by their rate.  It needs an rxode2 that has `rxode2LinCmtDoseRec()` and
  `rxode2IndSolveNo()`, the number of the subject's solve, so that nothing kept from one solve is read in the next; see
  `.linCmtCapabilities()`.

- The derivative of a dose parameter may differ between the doses of a subject (a covariate or an occasion on `alag()`,
  an additive term): each record gives `d(parameter)/d(direction)` with `linCmtB(which1 = -37)` and a negative
  `which2`, and `which1 = -16` reads by direction (`"doseDirs"` in `.linCmtCapabilities()`).
  It is taken on the row where the dose acts: a covariate in it must not change between a lagged dose's data time
  and the time it is given.

* Solves of `linCmt()` without sensitivities are much faster than after the one-kernel change: the value
  rows keep the model's rates and coefficients per parameter set, and use direct formulas in the exponentials
  where the rates are well apart.

## Performance

- The lag reads of `linCmtB()` (`which1 = -3`, `-9`, `-12` to `-14`) are no
  longer `NA` for a regimen with a steady-state infusion (`ss = 1` or `2` with
  a rate or duration, or a constant infusion): rxode2 keeps the infusion rate
  in force there, so the reads are exact.  Before, the sensitivity to an
  estimated lag was `NaN` in such a model.  With `ss = 2`, `-9` is still `NA`,
  and so are the others where unlagged doses sit beside the lagged ones.

- One templated modal-form kernel with divided differences now solves every
  `linCmt()` model (1, 2 and 3 compartments, oral and IV, infusions, steady
  states, time-varying parameters).  It replaces the closed-form families, the
  steady-state routes, the generic matrix-exponential routes and the window,
  tail, phi and delta-memo machinery.  The gradient pass of a two-compartment
  model is several times cheaper than before and the value pass about 1.4
  times.  The solution is a sum of positive terms: an amount keeps its relative
  accuracy (about 1e-15) however late the time and however far apart the
  rates, and never turns negative (non-negative constants).  Gradients and Hessians stay accurate where
  rates coincide, nearly coincide or are 0 (no distribution, `q = 0`; equal
  `alpha` and `beta`) and in any time unit, and negative micro constants are
  served as well, checked against 90-digit references.  The pointer list
  carries `RXLC_LAYOUT_VERSION` (1), read by `rxode2lincmtLayoutVersion()`; a
  consumer checks it where it needs that layout, never at load.  Values are no
  longer bitwise identical to rxode2 5.1.7.

- The second-order (Hessian) and eta-space nested passes build the carried
  amounts in closed form.  Each pass differentiates along one inner and one
  outer direction, so the carry `A + J d + 1/2 d' H d` reduces to
  `A + eps1 J_l + eps2 J_k + eps1 eps2 (H_kl + H_lk) / 2`; the dense
  `n + n^2` nested products per amount are gone.  The Hessian pass of a
  three-compartment oral model is about 40 % cheaper, an eta-carry step
  (time-varying parameters) about 50 %.  Results agree to round-off.

## New features

- The eta-space carry (`which1 = -30 .. -38`) follows steady-state records
  (a bolus, an infusion with an interval, a constant infusion; `ss = 1`, 2
  and 3), to second order: it replays the closed form and advances that
  solved the record with the row's parameters as functions of eta, including
  a modeled bioavailability on a steady-state bolus.  A steady-state bolus
  used to be stepped over from the previous record, which gave wrong
  derivatives, and a steady-state infusion and `ss = 2` read `NA`.  A steady
  state that rxode2 found by iteration is replayed as the closed form of its
  last cycle, with an rxode2 that has `rxode2IndSolveNo()`; one that had not
  converged, an infusion longer than its interval and a modeled
  bioavailability on a steady-state infusion read `NA` (#19, #42).

- `linCmtB()` `which1 = -11` reads the sensitivity to the initial amounts,
  d (output) / d A0_j (`which2 = j*8 + out`, as `-9`/`-10`), from a
  propagator carried with the per-origin decomposition.  The kernel's
  gradient plus this read times d A0 / d theta is the gradient of a model
  whose initial amounts depend on the parameters, such as an initial
  concentration `central(0) <- c0*v` (#26).

- The per-origin decomposition takes the initial amounts from the subject's
  `ind->linCmtIni` (read through rxode2's accessor in `.rxode2ptrs()` slot
  121): the evaluated initial amounts of the `linCmt()` block, which rxode2
  copies from `ind->solve` right after `u_inis()`, before any dose, since
  `op->inits` holds only the model's default when `cmt(0)` depends on the
  parameters.  With an rxode2 that does not send it, `op->inits` is used as
  before (#26).

- `linCmt()` takes its per-thread workspace from the slot rxode2 recorded when
  it set the subject up, read through rxode2's accessor (`.rxode2ptrs()` slot
  117), so a call no longer reads thread-local storage.  With an rxode2 that
  predates the accessor, the slot comes from rxode2's thread id as before.

- The `linCmt()` sensitivity carry is read from rxode2's solve buffer
  (`ind->solve`) when rxode2 sends its carry states (read through rxode2's
  accessors in `.rxode2ptrs()` slots 118-120), sized to each model,
  so it has no cap; `.linCmtCarryMaxPairs()` reports `.Machine$integer.max`
  then.  With an rxode2 that does not send them the carry stays in the fixed
  8-pair array, as before.

- The eta-space carry (`linCmtB(which1 = -30` to `-38)`) takes more than 16
  directions: `which1 = -39` sets the stride of its `which2` encoding (up to
  1024, reported by `.linCmtEtaDirMax()`), and the carry is sized to it.  A
  model that does not set it keeps the stride of 16, as before (#29).

## Bug fixes

* `linCmtB()` sensitivities of the dose parameters (`which1 = -16`) are now exact beside overlapping infusions of
  one rate, on a dose's own row, when a model that mixes `linCmt()` with ODEs evaluates an interval again, for a
  steady state at a modeled constant rate, for a modeled duration of zero, when the parameters change after a
  steady-state record, and at the time of the only dose.  A record that cannot be followed no longer turns the
  rows before it into `NA`.
* Turning a compartment off drops its second derivatives; central off beside a peripheral compartment without
  exchange (`q = 0`) no longer gives `NaN`.
* The rate probe of a steady state added (`ss = 2`) on a subject's first record no longer changes the second-order
  reads.  Under `covsInterpolation = "locf"` the eta-space carry takes the previous record's derivatives also when
  the parameter values are equal, with an `rxode2` that tells the interpolation (`rxode2LinCmtLocf`).
* Second derivatives (`which1 = -20`, `-21`) beside ODEs no longer count the right-hand side that rxode2 evaluates at
  the start of an infusion into empty compartments as a step (an `ss = 2` dose at that time was about 1 % off).
* Second derivatives, the eta-space carry and the dose sensitivities no longer read `NA` at an iterated steady state
  whose trough is washed out (central turned off, the depot dosed).
* The eta-space carry (`which1 = -33` to `-36`) reads `NA` in the right-hand side of an ODE, which it cannot follow
  between records; it gave a wrong value there.
* `.linCmtHostSim()` refuses extra steps that name no compartment of the model.

- The lag reads (`linCmtB()` `which1 = -3`, `-12`, `-13`, `-14`) now serve a
  regimen that doses a lagged and an unlagged compartment, and one with
  nonzero initial amounts beside lagged doses, from the lagged doses' own
  amounts and Jacobian; before, they were `NA` or included the initial
  amounts, which do not move with the lag (#58).  A steady-state reset while
  an infusion of the other lag status runs makes them `NA` from the reset on.
  At a record the solve did not advance they read the rate in force, not 0,
  and `-12`/`-13` are `NA` for a parameter outside the `ndiff` mask rather
  than a partial derivative.
- The lagged-dose Jacobian now starts at zero with each solve instead of
  carrying the previous solve's final one into the next solve of the same
  subject (#58).
- The lag reads and the Hessian (`which1 = -20`, `-21`) follow the extra steps
  rxode2 takes at a record: the passes that place a lagged steady state and the
  doses it pushes into an interval.  Before, the Hessian of a lagged
  steady-state infusion, or of a steady-state bolus with a lag longer than
  `ii`, started again from zero there, and the per-compartment amounts were
  booked to the wrong compartment (#58).
- At records that share a time, and at the first record, the lag reads take the
  infusion rate in force after the record's own events, not the one after the
  next record's (#58).
- At the time of a reset (`evid = 3`) the lag reads and the Hessian no longer
  use the doses from before it (#58).
- After a `linCmt()` parameter changes between records (a time-varying
  covariate), the first-order lag reads `-3` and `-9` keep the parameters under
  which each dose was delayed; before, they were wrong by the ratio of the
  parameters.  `-12`, `-13` and `-14` are `NA` from a change that finds lagged
  doses in the system (#58).
- The per-compartment reads and the Hessian at a record tied with a second
  steady-state dose use that dose's steady state when the first record is a
  steady-state dose too (#58).
- At a dose into the central compartment the concentration Hessian (`-21`) is
  that of the amounts after the dose, as the value is; at a record tied with one
  of another volume it is that of the record's own volume (#58).

- The eta-space carry divides a row's concentration derivatives by that
  row's volume.  With a volume that changes between records it used the
  previous record's on the row of the change.

- The first-order carry's advance (`which1 = -5`) restarts at a steady-state
  record that replaces the state (`ss = 1`, 3 and a constant infusion), and
  `which1 = -15` reads the part of the amounts' Jacobian a steady state
  brought.  With a covariate that changes between records the carried
  sensitivities kept a part of what was there before the steady state.
  The subject takes the full advance from that record on: a steady state is
  solved with its own record's parameters, which the constant-parameter
  shortcut did not compare.

- The second-order reads (`which1 = -20`, `-21`) serve a subject with an
  `ss = 2` dose.  They were `NA`, so FOCEi with `fast = TRUE` took that
  subject's outer gradient from finite differences.  They also start over at
  every solve when the steady state is the only record that is solved.

- A model that reads `linCmtB()`'s value again in one solver step, after a
  sentinel (`which1 = -5`, `-15`, ...), has that step recorded once: the eta-space
  carry and the second-order reads no longer take the repeat for another step.

- The second-order reads are kept for the records before a steady-state
  infusion with an interval.  rxode2 iterates it between the infusion's start
  and stop records, which was taken for a new solve and set them to 0.

- `getWh()` reads an `ss = 3` record as `ss = 1`, as rxode2 does; it was not
  recognised as a steady state.

- The eta-space carry (`linCmtB()` `which1 = -30 .. -39`) read the wrong
  derivatives from the first record after an infusion's stop when a parameter
  changed within the subject: the rate cache for the stop row was overwritten
  by the calc_lhs pass, which runs after the stop, so the interval ending at
  the stop was advanced with rate 0.  Boluses and values were not affected.
  The carry driven by the solve's own calc_lhs pass (what rxode2's lhs store
  keeps) uses the interval's rate too.
  The dose-time reads (`which1 = -3`, `-9`) of two records at one time are
  right too when the next record starts or stops an infusion.

- The closed-form steady states serve a peripheral compartment without exchange
  (`q = 0`, `q2 = 0`): it is empty, as when the doses are repeated from empty
  compartments.  They were `NaN`, so rxode2 repeated the dose up to `maxSS`
  times, the second derivatives of a steady-state bolus stayed `NaN`, and a
  continuous infusion at steady state could not be solved.
  The derivative with respect to `q` at exactly `q = 0` is that of an empty
  compartment and differs from the limit `q -> 0` (for example -1.850 against
  +0.233 for a repeated bolus), so estimate `q` on the log scale or with a
  lower bound above 0.  Where an amount has no steady state (`cl = q = 0`, or a
  compartment that only takes up) every amount is `NaN`.
- Second-order `linCmt()` sensitivities follow reset, replace and multiply
  records.  After a reset they were inherited from before it (a silently wrong
  FOCEi gradient); after a replace or multiply they were `NA`.
- The sensitivities behind a random effect on `alag()` or `f()` follow these
  records too: they were kept across a reset (silently wrong EBEs).  Those on
  `f()` now answer after a replace or multiply record.

- The eta-space carry (`linCmtB()` which1 = -30 .. -38) started a new pass
  only when the record index or time went back, so a one-record subject
  carried its eta sensitivities from one solve into the next.  An advance at
  a record not after the last one advanced now starts a new pass (#36).
- The host table is back to the released 0.1.0 field list, so the released
  rxode2 compiles against these headers again; the carry fields are read
  through rxode2 pointer-table accessors instead of new host-table rows
  (#37).
- The eta-space carry (`linCmtB()` `which1 = -30` to `-38`) cleared its
  per-row inputs only when overwritten and kept its direction count for the
  subject's lifetime, so a pass could pick up derivatives left by an earlier
  model with another direction layout.  Inputs are now cleared after each
  row's advance and the direction count restarts with each pass (#28).
- The per-origin reads (`linCmtB()` `which1 = -9` dose time, `-10`
  bioavailability) booked the remains of the initial amounts (`op->inits`)
  as a dose into their own compartment from the second solved record on.
  The initial amounts now get a row of their own in the decomposition,
  carried like the others and never read as a dose (#26).
- `.linCmtHostSim()` takes the initial amounts (`inits`).

- At a confluence the one to three compartment solutions divided by a
  vanishing difference of rates: an absorption rate at a disposition rate,
  two nearly equal disposition rates, a near-zero elimination under an
  infusion, a disposition rate far below the largest -- in the
  time-propagation solutions and the steady states alike.  That gave a `NaN`
  amount (two and three compartment oral models, oral steady states), a
  wrong `ka` gradient at an exact one compartment confluence, and values and
  derivatives that lost their digits near one.  Inside those bands (one rule
  over the rates the solution is built from) the step and the steady states
  are now computed from the matrix exponential of the compartment generator,
  which has no rate differences and no eigenvalues; outside them the closed
  forms run unchanged (bitwise).  Every case of a 60-digit reference now
  matches to 1e-10 in value and 1e-9 in gradient (#18).
- Internal test hook `.linCmtHostSim()` solves a synthetic subject through
  `linCmtA()`/`linCmtB()` on stand-in solver structs, so the solver paths are
  tested without rxode2.

## Bug fixes

- The per-compartment dose-time and bioavailability sensitivities
  (`linCmtB()` `which1 = -9` and `-10`) are no longer `NA` at a record the
  solve does not advance: one at the same time as the record before it, such
  as an observation at a dose time.  Such a record had no decomposition of
  its own; it now takes the last advanced record's, plus the doses given at
  that time.  nlmixr2est's FOCEi reads the `-10` sensitivity at every
  observation, so a `linCmt()` model with an eta on `f()` failed every
  subject that had a sample at a dose time, and its fit returned a constant
  objective.  At an infusion start the dose-time read uses the started rate;
  a model tracking no origin still reads `NA`.

- `linCmtModelDouble()` no longer crashes R with the finite-difference
  `sensType` values 1, 2, 10 and 20: it now computes the base value first, as
  `linCmtB()` does, and all four use the step `sensH`.

- The four-point forward difference that `linCmt()` finite-difference
  gradients fall back to with `linCmtForwardMax = 3` used the coefficient 6
  instead of 2 on its last point, so a suspect gradient came out wrong.  The
  default (`linCmtForwardMax = 2`) is unchanged.

# rxode2lincmt 0.1.1

## New features

- `linCmtB()` now gives second-order sensitivities: `which1 = -20` reads
  the Hessian of an amount and `which1 = -21` that of the central
  concentration, over the full parameter order.  They are kept, with a
  quadratic carry of the dose history, only for a model that asks for them
  (`ndiff` bit 128), so other models are unchanged.  A modeled
  bioavailability is followed (it scales a parameter-free dose amount).
  Rows whose carry these parameter-space Hessians do not follow --
  finite-difference sensitivities, a modeled lag, rate or duration, replace
  and multiply records, parameters that change between records, and any
  row advanced on a path that keeps no Hessians -- read `NA`, never a
  silent zero (#17).
- `linCmtModelHess()` advances one step with the value, Jacobian and
  Hessians, the second-order counterpart of `linCmtModelDouble()` (#17).
- An eta-space second-order carry, driven by `linCmtB()` sentinels
  (`which1 = -30` to `-38`), gives the exact first and second derivatives of
  the amounts and the concentration in the random effects when the
  parameters change between records (a time-varying covariate) and through
  a modeled bioavailability on boluses.  Each row passes its own
  `dp/deta` and `d2p/deta2` (and `dF/deta`, `d2F/deta2`); the step is
  differentiated through them, and the interval takes the parameters the
  solve itself used, so `locf` and `nocb` interpolation are both followed.
  The generated model has to emit the sentinels; this is the runtime the
  estimator's code generation builds on (#19).

- The second-order steps can be switched per thread: the C callable
  `linCmtSetHessThread()` (registered for `R_GetCCallable()`, detected by the
  internal `.linCmtHessThread()`) says, on the solving thread, whether the
  model being solved reads them.  `rx->ndiff` is one field shared by every
  model an estimator solves concurrently, so an estimator that keeps the
  second-order bit on for all of them uses this to spare the models that
  never read a Hessian.  The second-order history also starts over when a
  subject is solved again, and a record at the initial state reads zero
  rather than `NA`.

- `linCmt()` FOCEi fits spend less time per row: the output pass that runs
  after each solved interval now takes the thin value path instead of
  restoring the full Jacobian, the AD path copies the requested parameters
  instead of running the scaling setup, and the value-memo check runs before
  the rest of the per-row work.  Results are bitwise unchanged (#2).

- `linCmt()` value-only solves (SAEM, `rxSolve()` simulation, pred-only
  solves) return an already-solved row before any model setup.  Results are
  bitwise unchanged (#9).

- `linCmt()` value-only solves no longer allocate on each computed row.
  Results are bitwise unchanged (#9).

- `linCmt()` value-only solves compute the micro-constants and the 2- and
  3-compartment eigen-decomposition once per parameter set instead of on
  every row.  Results are bitwise unchanged (#9).

## Bug fixes

- The `linCmt()` sensitivity carry, which 'nlmixr2est' uses for the FOCEi
  gradient of a `linCmt()` parameter with a time-varying covariate, now
  restarts at a reset (EVID 3, and the reset an EVID 4 begins with).  The
  reset zeroes the compartments, but the carried sensitivities and their
  trackers kept their values from before it, so such a fit with a reset
  was off the same model written as ODEs (0.063 in the objective with an
  EVID 4 under nocb).  A replace (EVID 5) or multiply (EVID 6) record, from
  the data or pushed by `evid_()`, now zeroes or scales the replaced
  compartment's carried sensitivities, which used to keep their values.
  The carried gradient after such a record is exact only together with
  `linCmtEventJac()`, which makes this package's own Jacobian follow the
  event; without it, it is no worse than before.  With `f()` or `alag()`
  modeled on the compartment the carry does not know a multiply's factor
  and leaves that compartment's sensitivities as before.

- The last-row value memo of `linCmt()` never hit inside an 'nlmixr2est' fit,
  because 'nlmixr2est' leaves the finite-difference step NaN and NaN never
  equals itself; every repeated call the model makes for a row recomputed
  it.  The memo keys now compare bitwise (#2).

# rxode2lincmt 0.1.0

## New features

- Initial release.  The analytic one, two and three compartment linear
  solutions, their 'stan' gradients, the eigen decompositions (`solComp2()`,
  `solComp3()`) and the derived-parameter conversions behind
  `rxode2::rxDerived()` moved here from 'rxode2', so 'rxode2' no longer
  compiles 'stan'.  'rxode2' reaches the compiled kernels through an
  external-pointer table and hands this package the struct offsets it needs,
  so neither package shares struct layouts with the other.

- The package neither links nor loads the TBB library: the 'stan' autodiff
  tapes are created per thread here, so 'RcppParallel' is needed only for
  its headers.

- The closed-form solutions follow the idea of the 'wnl' package by
  Kyun-Seop Bae; the implementation here is different.
