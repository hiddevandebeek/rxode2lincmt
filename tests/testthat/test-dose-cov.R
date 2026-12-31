# The derivatives of a dose by its parameters where a covariate changes between its record and its arrival, its stop, or
# (a modeled infusion) the records that read rate() or dur() again (#86).  Random schedules against central differences
# of the same model written as an ODE.

.covSkip <- function() {
  skip_on_cran()
  skip_if_not_installed("rxode2")
  skip_if_not("doseCov" %in% .linCmtCapabilities(), "needs an rxode2 that gives the weights where it reads")
}

.covOde <- function(cmd) paste(c("d/dt(central)=-cl/v*central", "cp=central/v", cmd), collapse = "\n")

# random doses of one kind (rate: 0, a rate, or -1 / -2 for a modeled rate() or dur()) with a covariate that changes at
# any record, a steady state in every third subject
.covSubject <- function(id, rate) {
  .t <- sort(sample(0:20, sample(1:4, 1)))
  .z <- data.frame(time = .t, evid = 1, amt = sample(c(20, 50), length(.t), TRUE), rate = rate, ss = 0, ii = 0)
  if (id %% 3 == 0) {
    .z$ss[1L] <- 1
    .z$ii[1L] <- 12
  }
  .z <- rbind(.z, data.frame(time = round(runif(8, 0, 27), 3), evid = 0, amt = 0, rate = 0, ss = 0, ii = 0))
  .z <- .z[order(.z$time), ]
  cbind(id = id, .z, cmt = "central", WT = sample(c(0.4, 0.7, 1, 1.3), nrow(.z), TRUE))
}

.covRandom <- function(rate, n = 40) do.call(rbind, lapply(seq_len(n), .covSubject, rate = rate))

.covKinds <- c("f", "alag", "rate", "dur")
.covPar <- c(cl = 0.4, v = 3, t0 = -0.1, b0 = 0.2, t1 = -0.7, b1 = 0.5, t2 = 3, b2 = 0.3, t3 = 0.7, b3 = 0.3)

# the linCmtB() model with the dose parameters exp(t<k> + b<k>*WT) of the given kinds, a direction for each t and b
.covLin <- function(kinds, cmd) {
  call <- function(w1, w2, p) sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, %s, 0, 0, 0, 0.0)", w1, w2, p)
  nz <- seq_len(2 * length(kinds))
  k <- rep(kinds, each = 2)
  der <- paste0("exp(t", k, "+b", k, "*WT)", rep(c("", "*WT"), length(kinds)))
  paste(
    c(
      cmd,
      sprintf("w%d=%s", nz, call(-37, -1 - (k * 16 + nz - 1), der)),
      paste0("cp=", call(-1, -1, "0")),
      sprintf("s%d=%s", nz, call(-16, (15 + nz) * 8 + 7, "0"))
    ),
    collapse = "\n"
  )
}

# The reads of the events e against central differences of the ODE model; the share of the rows that read NA
# more: a further line of the model, with no derivative
.covNa <- function(e, kinds, ..., par = .covPar, more = NULL) {
  cmd <- sprintf("%s(central)=exp(t%d+b%d*WT)", .covKinds[kinds + 1L], kinds, kinds)
  cmd <- c(more, cmd)
  lm <- .rx("rxode2")(.covLin(kinds, cmd))
  om <- .rx("rxode2")(.covOde(cmd))
  z <- .drRun(lm, par, e, addDosing = FALSE, ...)
  cp <- function(n, d) .drRun(om, replace(par, n, par[[n]] + d), e, addDosing = FALSE, ...)$cp
  expect_equal(z$cp, cp("cl", 0), tolerance = 1e-7)
  drv <- paste0(c("t", "b"), rep(kinds, each = 2))
  na <- rep(FALSE, nrow(z))
  for (i in seq_along(drv)) {
    fd <- vapply(c(1e-4, 3e-5), function(h) (cp(drv[i], h) - cp(drv[i], -h)) / (2 * h), z$cp)
    s <- z[[paste0("s", i)]]
    # not where the difference steps over a kink (a dose or stop at an observation)
    ok <- abs(fd[, 1] - fd[, 2]) < 1e-5 * (0.1 + abs(fd[, 1])) & !is.na(s)
    expect_lt(max(0, abs(s - fd[, 2])[ok] / (0.1 + abs(fd[ok, 2]))), 1e-4)
    na <- na | is.na(s)
  }
  mean(na)
}

test_that("a dose that lands on a row with another covariate has the derivative of its own", {
  .covSkip()
  # the covariate of alag() steps inside the second dose's lag window, 6 to 6.8
  e <- data.frame(time = c(0, 1, 5, 6, 6.3, 9), evid = c(1, 0, 0, 1, 0, 0), amt = c(100, 0, 0, 100, 0, 0))
  e$WT <- c(1, 1, 1, 1, 2, 2)
  e$cmt <- "central"
  expect_equal(.covNa(e, 1L), 0)
})

test_that("random boluses and fixed infusions with a covariate on f() and alag() are read everywhere", {
  .covSkip()
  set.seed(86)
  expect_equal(.covNa(.covRandom(0), 0:1), 0)
  expect_equal(.covNa(.covRandom(20), 0:1), 0)
  expect_equal(.covNa(.covRandom(20), 1L), 0)
})

test_that("random modeled infusions are followed through the records that read rate() or dur() again", {
  .covSkip()
  set.seed(86)
  for (dots in list(
    list(),
    list(covsInterpolation = "nocb"),
    list(nonmem = TRUE),
    list(rateAtDoseTime = TRUE, durAtDoseTime = TRUE)
  )) {
    expect_equal(do.call(.covNa, c(list(.covRandom(-1), 0:2), dots)), 0)
    expect_equal(do.call(.covNa, c(list(.covRandom(-2), c(0, 1, 3)), dots)), 0)
  }
})

test_that("the reads without directions follow an infusion that is read again", {
  .covSkip()
  set.seed(87)
  # d/d log f(), d/d alag(), d/d log rate() and d/d log dur(): of the t in exp(t + b*WT), but of an added t for alag()
  for (kind in 2:3) {
    kinds <- c(0:1, kind)
    par <- c("exp(t0+b0*WT)", "exp(b1*WT)+t1", sprintf("exp(t%d+b%d*WT)", kind, kind))
    cmd <- sprintf("%s(central)=%s", .covKinds[kinds + 1L], par)
    call <- function(w1, w2) sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, 0, 0, 0, 0, 0.0)", w1, w2)
    s <- sprintf("s%d=%s", seq_along(kinds), call(-16, kinds * 8 + 7))
    lm <- .rx("rxode2")(paste(c(cmd, paste0("cp=", call(-1, -1)), s), collapse = "\n"))
    om <- .rx("rxode2")(.covOde(cmd))
    p <- replace(.covPar, "t1", 0.2)
    e <- .covRandom(1 - kind)
    e[c("ss", "ii")] <- 0
    z <- .drRun(lm, p, e, addDosing = FALSE)
    cp <- function(n, d) .drRun(om, replace(p, n, p[[n]] + d), e, addDosing = FALSE)$cp
    expect_equal(z$cp, cp("cl", 0), tolerance = 1e-7)
    for (i in seq_along(kinds)) {
      n <- paste0("t", kinds[i])
      fd <- vapply(c(1e-4, 3e-5), function(h) (cp(n, h) - cp(n, -h)) / (2 * h), z$cp)
      ok <- abs(fd[, 1] - fd[, 2]) < 1e-5 * (0.1 + abs(fd[, 1]))
      expect_false(anyNA(z[[paste0("s", i)]]))
      expect_lt(max(abs(z[[paste0("s", i)]] - fd[, 2])[ok] / (0.1 + abs(fd[ok, 2]))), 1e-4)
    }
  }
})

test_that("a weight that is not given where the parameter is read leaves the reads NA, not wrong", {
  .covSkip()
  # b1 on a line that also solves, which f(), alag(), rate() and dur() do not run, in every record or in some
  w <- function(a, der) sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, -37, %d, 1, cl, v, %s, 0, 0, 0, 0.0)", -17 - a, der)
  r <- function(w1, w2) sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, 0, 0, 0, 0, 0.0)", w1, w2)
  cmd <- "alag(central)=exp(t1+b1*WT)"
  w0 <- w(0, "exp(t1+b1*WT)")
  w1 <- w(1, "exp(t1+b1*WT)*WT")
  cp <- paste0("cp=", r(-1, -1))
  s <- sprintf("s%d=%s", 1:2, r(-16, c(135, 143)))
  e <- data.frame(id = 1, time = c(0, 0.2, 1, 4), evid = c(1, 0, 0, 0), amt = c(100, 0, 0, 0), cmt = "central")
  e$WT <- c(1, 0.4, 0.4, 1.3)
  part <- .rx("rxode2")(paste(c(cmd, paste0("a=", w0), paste0("cpb=", w1, "*0+", r(-1, -1)), cp, s), collapse = "\n"))
  z <- .drRun(part, .covPar, e, addDosing = FALSE)
  expect_true(all(is.na(z$s1[-1]) & is.na(z$s2[-1])))
  some <- paste0("if (WT>0.5) {\ncpb=", w1, "*0+", r(-1, -1), "\n} else {\nb=", w1, "\n}")
  some <- .rx("rxode2")(paste(c(cmd, paste0("a=", w0), some, cp, s), collapse = "\n"))
  z <- .drRun(some, .covPar, e, addDosing = FALSE)
  expect_true(all(is.na(z$s1[-1]) & is.na(z$s2[-1])))
  # both on one line
  one <- .rx("rxode2")(paste(c(cmd, paste0("a=", w0, "+", w1), cp, s), collapse = "\n"))
  two <- .rx("rxode2")(paste(c(cmd, paste0("a=", w0), paste0("b=", w1), cp, s), collapse = "\n"))
  z <- .drRun(one, .covPar, e, addDosing = FALSE)
  expect_false(anyNA(z$s2))
  expect_equal(z[c("s1", "s2")], .drRun(two, .covPar, e, addDosing = FALSE)[c("s1", "s2")])
})

test_that("an infusion that ends as the next one starts is not read again there", {
  .covSkip()
  for (kind in 2:3) {
    # the length of the first infusion is the time between the doses, 12 or (to rounding) 0.2
    for (len in c(12, 0.2)) {
      e <- data.frame(id = 1, time = c(0.1, 0.1 + len, len * (1:8) / 3.7 + 0.1), evid = c(1, 1, rep(0, 8)), amt = 0)
      e$amt[1:2] <- 50
      e$rate <- c(1 - kind, 1 - kind, rep(0, 8))
      e$cmt <- "central"
      e$WT <- c(0.5, rep(2, 9))
      e <- e[order(e$time), ]
      e$WT[e$time < 0.1 + len] <- 0.5
      p <- replace(.covPar, c("t2", "b2", "t3", "b3"), c(log(50 / len), 0, log(len), 0))
      expect_equal(.covNa(e, kind, par = p), 0)
    }
  }
})

test_that("a lagged steady state tied with a dose of another covariate: right or NA", {
  .covSkip()
  # .covNa() compares what is not NA
  p <- replace(.covPar, c("t1", "b1"), c(-0.7, 0.5))
  e <- data.frame(id = 1, time = c(5, 5, 5, 8), evid = c(1, 0, 1, 0), amt = c(20, 0, 50, 0), rate = 0)
  e[c("ss", "ii", "cmt", "WT")] <- list(c(0, 0, 1, 0), c(0, 0, 12, 0), "central", c(1, 1.3, 0.7, 0.7))
  .covNa(e, 1L, par = p)
  d <- data.frame(id = 1, time = c(7, 16, 18, 18, 18), evid = c(1, 0, 4, 0, 1), amt = c(50, 0, 20, 0, 50))
  d$dur <- c(7, 0, 3, 0, 1.5)
  d[c("ss", "ii", "cmt")] <- list(c(0, 0, 0, 0, 2), c(0, 0, 0, 0, 12), "central")
  d$WT <- c(1.3, 0.7, 1, 1.3, 0.7)
  .covNa(d, 1L, par = p, covsInterpolation = "nocb")
  # the steady state has the alag() of its record, but the rate() or dur() of its arrival
  for (kind in 2:3) {
    for (first in c(TRUE, FALSE)) {
      z <- data.frame(id = 1, time = c(18, 18, 18.431, 19.3, 23), evid = c(1, 1, 0, 0, 0), amt = c(20, 20, 0, 0, 0))
      z$rate <- (1 - kind) * z$evid
      z[c("ss", "ii", "cmt", "WT")] <- list(c(1, 0, 0, 0, 0), c(12, 0, 0, 0, 0), "central", c(1.3, 1, 0.7, 0.7, 0.7))
      if (!first) {
        z[1:2, ] <- z[2:1, ]
      }
      for (cov in c("locf", "nocb")) {
        .covNa(z, c(1L, kind), covsInterpolation = cov)
      }
    }
  }
})

test_that("the stop of a fixed rate is timed by its start beside an f() without weights", {
  .covSkip()
  e <- data.frame(id = 1, time = c(12, 12.17, 20, 26.897), evid = c(1, 0, 0, 0), amt = c(50, 0, 0, 0))
  e$rate <- c(35, 0, 0, 0)
  e[c("cmt", "WT")] <- list("central", c(1, 0.7, 0.7, 0.7))
  for (more in list(NULL, "f(central)=0.7", "f(central)=1")) {
    expect_equal(.covNa(e, 1L, more = more), 0)
  }
})

test_that("a rate() or dur() read again where its weight is not given is NA, not wrong", {
  .covSkip()
  for (kind in 2:3) {
    cmd <- sprintf("%s(central)=exp(t%d+b%d*WT)", .covKinds[kind + 1L], kind, kind)
    m <- strsplit(.covLin(c(1, kind), paste0("alag(central)=exp(t1+b1*WT)\n", cmd)), "\n")[[1]]
    i <- grep("^w[34]=", m)
    m[i] <- sprintf("if (WT>0.5) {\n%s\n}", m[i])
    e <- data.frame(id = 1, time = c(0, 1, 4, 6, 8, 12), evid = c(1, rep(0, 5)), amt = c(100, rep(0, 5)))
    e$rate <- c(1 - kind, rep(0, 5))
    e[c("cmt", "WT")] <- list("central", c(1, 1, 0.4, 0.4, 0.4, 0.4))
    # the value is the same at every record, its derivative by b is not
    p <- replace(.covPar, c("t2", "b2", "t3", "b3"), c(log(10), 0, log(10), 0))
    z <- .drRun(.rx("rxode2")(paste(m, collapse = "\n")), p, e, addDosing = FALSE)
    expect_true(all(is.na(z$s4[z$time >= 6])))
  }
})

test_that("an infusion that starts as another one stops has the f() of its own record", {
  .covSkip()
  cmd <- "f(depot)=exp(t0+b0*WT)\nalag(central)=exp(-0.4+0.4*WT)"
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 1, %d, %d, 1, cl, v, %s, 0, 0, 0, 0.6)", w1, w2, v)
  }
  # alag() of central and f() of the depot; t0 and b0 are the directions 0 and 1
  w <- c(call(-37, -1, "exp(t0+b0*WT)"), call(-37, -2, "exp(t0+b0*WT)*WT"), call(-37, -81))
  m <- c(
    cmd,
    sprintf("w%d=%s", 1:3, w),
    paste0("cp=", call(-1, -1)),
    sprintf("s%d=%s", 1:2, c(call(-16, 135), call(-16, 143)))
  )
  lin <- .rx("rxode2")(paste(m, collapse = "\n"))
  ode <- .rx("rxode2")(paste(
    c("d/dt(depot)=-0.6*depot", "d/dt(central)=0.6*depot-cl/v*central", "cp=central/v", cmd),
    collapse = "\n"
  ))
  # with nocb the first one has a lag of 1 h: it stops at 16
  e <- data.frame(time = c(14, 16, 21.229), evid = c(1, 1, 0), amt = c(20, 50, 0), rate = c(20, 20, 0))
  e$cmt <- c("central", "depot", "central")
  e$WT <- c(1, 1.3, 0.4)
  p <- c(cl = 0.4, v = 3, t0 = -0.1, b0 = 0.2)
  z <- .drRun(lin, p, e, addDosing = FALSE, covsInterpolation = "nocb")
  for (i in 1:2) {
    n <- c("t0", "b0")[i]
    cp <- function(d) .drRun(ode, replace(p, n, p[[n]] + d), e, addDosing = FALSE, covsInterpolation = "nocb")$cp
    expect_equal(z[[paste0("s", i)]], (cp(1e-4) - cp(-1e-4)) / 2e-4, tolerance = 1e-5)
  }
})

test_that("a rate() of the next record whose weight is of the rows alone is NA, not wrong", {
  .covSkip()
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, %s, 0, 0, 0, 0.0)", w1, w2, v)
  }
  # the weight shares its line with a call that solves, so rate() does not run it
  m <- .rx("rxode2")(paste(
    c(
      "rate(central)=exp(t2+b2*WT)",
      paste0("cp=", call(-37, -33, "exp(t2+b2*WT)*WT"), "*0+", call(-1, -1)),
      paste0("s1=", call(-16, 135))
    ),
    collapse = "\n"
  ))
  e <- data.frame(time = c(0, 1, 3, 5, 7, 9), evid = c(1, rep(0, 5)), amt = c(100, rep(0, 5)), rate = c(-1, rep(0, 5)))
  e$WT <- c(0, 0, 0, 1, 1, 0.5)
  z <- .drRun(m, c(cl = 0.4, v = 3, t2 = log(8), b2 = 0.6), e, addDosing = FALSE, nonmem = TRUE)
  expect_true(all(is.na(z$s1[z$time >= 5])))
})

test_that("a rate() of the next data record (nonmem) is right or NA", {
  .covSkip()
  e <- data.frame(id = 1, time = c(1.1, 3, 4.5, 9), evid = c(1, 0, 0, 0), amt = c(50, 0, 0, 0), rate = c(-1, 0, 0, 0))
  e[c("cmt", "WT")] <- list("central", c(0.7, 0.4, 0.4, 0.4))
  for (keep in c(FALSE, TRUE)) {
    .covNa(e, 2L, nonmem = TRUE, addlKeepsCov = keep)
  }
})

test_that("a lagged dose where the clearance changes with it (nonmem) is NA, not wrong", {
  .covSkip()
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl0 * WT, v, %s, 0, 0, 0, 0.0)", w1, w2, v)
  }
  lag <- "alag(central)=exp(t1)"
  m <- c(lag, paste0("w1=", call(-37, -17, "exp(t1)")), paste0("cp=", call(-1, -1)), paste0("s1=", call(-16, 135)))
  lin <- .rx("rxode2")(paste(m, collapse = "\n"))
  ode <- .rx("rxode2")(paste(c("d/dt(central)=-cl0*WT/v*central", "cp=central/v", lag), collapse = "\n"))
  # t1 = 0: the dose lands on the observation at 7
  dose <- function(time, rate = 0) data.frame(time = time, evid = 1, amt = 50, rate = rate)
  obs <- function(...) data.frame(time = c(...), evid = 0, amt = 0, rate = 0)
  one <- rbind(dose(0), obs(3), dose(6), obs(9, 12))
  one$WT <- c(1, 1, 0.5, 2, 2)
  tied <- rbind(dose(0), dose(8), dose(8, 20), obs(8.3, 10, 14))
  tied$WT <- c(1, 1, 0.4, 0.4, 0.7, 0.7)
  met <- rbind(dose(0), obs(3), dose(6), obs(7, 9))
  met$WT <- c(1, 1, 0.5, 2, 2)
  p <- c(cl0 = 0.4, v = 3, t1 = -0.2)
  for (e in list(one, tied)) {
    e$cmt <- "central"
    for (nm in c(FALSE, TRUE)) {
      cp <- function(d) .drRun(ode, replace(p, "t1", p[["t1"]] + d), e, addDosing = FALSE, nonmem = nm)$cp
      s <- .drRun(lin, p, e, addDosing = FALSE, nonmem = nm)$s1
      fd <- (cp(1e-4) - cp(-1e-4)) / 2e-4
      if (!nm) {
        expect_false(anyNA(s))
      }
      expect_lt(max(0, abs(s - fd), na.rm = TRUE), 1e-4)
    }
  }
  met$cmt <- "central"
  z <- .drRun(lin, replace(p, "t1", 0), met, addDosing = FALSE, nonmem = TRUE)
  expect_true(is.na(z$s1[z$time == 7]))
})

test_that("a lagged ss = 2 that ends a running infusion is right or NA", {
  .covSkip()
  e <- data.frame(id = 1, time = c(17, 17, 18.26, 20, 24), evid = c(1, 1, 0, 0, 0), amt = c(20, 20, 0, 0, 0))
  e$rate <- c(35, 20, 0, 0, 0)
  e[c("ss", "ii", "cmt")] <- list(c(0, 2, 0, 0, 0), c(0, 12, 0, 0, 0), "central")
  e$WT <- c(0.7, 1.3, 1, 1, 1)
  p <- replace(.covPar, c("t1", "b1"), c(-0.4, 0.4))
  for (at in c(FALSE, TRUE)) {
    .covNa(e, 1L, par = p, ssAtDoseTime = at)
  }
  # no infusion is running
  e$rate[1] <- 0
  expect_equal(.covNa(e, 1L, par = p, ssAtDoseTime = FALSE), 0)
})

test_that("the clearance changes where a constant infusion arrives, or a cancelled dose would: right or NA", {
  .covSkip()
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl0 * W2, v, %s, 0, 0, 0, 0.0)", w1, w2, v)
  }
  lag <- "alag(central)=exp(t1+0.4*WT)"
  m <- c(lag, paste0("w1=", call(-37, -17, "exp(t1+0.4*WT)")), paste0("cp=", call(-1, -1)))
  lin <- .rx("rxode2")(paste(c(m, paste0("s1=", call(-16, 135))), collapse = "\n"))
  ode <- .rx("rxode2")(paste(c("d/dt(central)=-cl0*W2/v*central", "cp=central/v", lag), collapse = "\n"))
  p <- c(cl0 = 0.4, v = 3, t1 = -0.4)
  right <- function(e, ...) {
    e$cmt <- "central"
    cp <- function(d) .drRun(ode, replace(p, "t1", p[["t1"]] + d), e, addDosing = FALSE, ...)$cp
    s <- .drRun(lin, p, e, addDosing = FALSE, ...)$s1
    expect_lt(max(0, abs(s - (cp(1e-4) - cp(-1e-4)) / 2e-4), na.rm = TRUE), 1e-4)
  }
  constant <- data.frame(time = c(0, 10, 11.5, 15), evid = c(1, 1, 0, 0), amt = c(50, 0, 0, 0))
  constant[c("rate", "ss", "ii")] <- list(c(0, 20, 0, 0), c(0, 1, 0, 0), 0)
  constant[c("WT", "W2")] <- list(0, c(1, 1, 0.4, 1.3))
  for (cov in c("locf", "nocb", "midpoint")) {
    right(constant, covsInterpolation = cov)
  }
  cancelled <- data.frame(time = c(2, 2, 2.2, 3.861, 6), evid = c(1, 1, 0, 0, 0), amt = c(50, 50, 0, 0, 0))
  cancelled[c("rate", "ss", "ii")] <- list(c(0, 20, 0, 0, 0), c(1, 0, 0, 0, 0), c(12, 0, 0, 0, 0))
  cancelled[c("WT", "W2")] <- list(c(1, 0.4, 1, 1, 0.7), c(1, 0.4, 0.4, 1, 1))
  for (cov in c("locf", "nocb")) {
    right(cancelled, covsInterpolation = cov, addlKeepsCov = TRUE)
  }
})

test_that("a steady-state infusion whose times do not move keeps its derivatives where the clearance changes", {
  .covSkip()
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl0 * W2, v, %s, 0, 0, 0, 0.0)", w1, w2, v)
  }
  f <- "f(central)=exp(t0)"
  m <- c(f, paste0("w1=", call(-37, -1, "exp(t0)")), paste0("cp=", call(-1, -1)), paste0("s1=", call(-16, 135)))
  lin <- .rx("rxode2")(paste(m, collapse = "\n"))
  ode <- .rx("rxode2")(paste(c("d/dt(central)=-cl0*W2/v*central", "cp=central/v", f), collapse = "\n"))
  p <- c(cl0 = 0.4, v = 3, t0 = -0.4)
  constant <- data.frame(time = c(0, 5, 10, 11.5, 15), evid = c(1, 0, 1, 0, 0), amt = c(50, 0, 0, 0, 0))
  constant[c("rate", "ss", "ii")] <- list(c(0, 0, 20, 0, 0), c(0, 0, 1, 0, 0), 0)
  constant$W2 <- c(1, 1, 0.4, 0.4, 1.3)
  # observed as the infusion stops
  stops <- data.frame(time = c(0, 1, 2, 5, 9), evid = c(1, 0, 0, 0, 0), amt = c(50, 0, 0, 0, 0))
  stops[c("dur", "ss", "ii")] <- list(c(2, 0, 0, 0, 0), c(1, 0, 0, 0, 0), c(12, 0, 0, 0, 0))
  stops$W2 <- c(1, 1, 0.4, 0.4, 1.3)
  for (e in list(constant, stops)) {
    e$cmt <- "central"
    cp <- function(d) .drRun(ode, replace(p, "t0", p[["t0"]] + d), e, addDosing = FALSE)$cp
    s <- .drRun(lin, p, e, addDosing = FALSE)$s1
    expect_equal(s, (cp(1e-4) - cp(-1e-4)) / 2e-4, tolerance = 1e-5)
  }
})
