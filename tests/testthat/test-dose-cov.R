# The derivatives of a dose by its parameters where a covariate changes between its record and its arrival, its stop, or
# (a modeled infusion) the records that read rate() or dur() again (#86).  Random schedules against central differences
# of the same model written as an ODE.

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

test_that("the record from which a steady-state infusion cannot be followed still has its own row", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0, 1, 2, 3), evid = c(1, 0, 0, 0), amt = c(60, 0, 0, 0), rate = c(-1, 0, 0, 0))
  e[c("ss", "ii", "cmt")] <- list(c(1, 0, 0, 0), c(12, 0, 0, 0), "central")
  e$WT <- c(1, 1, 0.5, 0.5)
  expect_equal(.covNa(e, 2L), 1 / 3)
})

test_that("a reset ends an infusion that cannot be followed", {
  .covSkip()
  # it runs until 4.4
  e <- data.frame(id = 1, time = c(0, 1, 2, 3, 3.5, 5), evid = c(1, 0, 0, 3, 1, 0), amt = c(120, 0, 0, 0, 60, 0))
  e[c("rate", "ss", "ii")] <- list(c(-1, 0, 0, 0, -1, 0), c(1, 0, 0, 0, 0, 0), c(12, 0, 0, 0, 0, 0))
  e$cmt <- "central"
  e$WT <- c(1, 1, 0.5, 0.5, 0.5, 0.5)
  expect_equal(.covNa(e, 2L), 0)
})

test_that("a lagged steady-state infusion tied with one of its rate but another length: right or NA", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0.5, 1, 2, 2, 2, 9), evid = c(1, 0, 1, 1, 0, 0), amt = c(50, 0, 50, 30, 0, 0))
  e[c("rate", "ss", "ii")] <- list(c(20, 0, 20, 20, 0, 0), c(0, 0, 0, 2, 0, 0), c(0, 0, 0, 12, 0, 0))
  e$cmt <- "central"
  e$WT <- c(0, rep(0.5, 5))
  p <- replace(.covPar, c("t1", "b1"), c(-0.3, 0.4))
  .covNa(e, 1L, par = p)
  .covNa(e, 0:1, par = p)
})

test_that("an evid = 2 row tied with steady states is right or NA", {
  .covSkip()
  e <- data.frame(id = 1, time = c(1, 1.5, 2, 2, 2, 20), evid = c(1, 0, 1, 1, 2, 0), amt = c(40, 0, 40, 40, 0, 0))
  e[c("rate", "ss", "ii")] <- list(c(20, 0, 20, 20, 0, 0), c(0, 0, 2, 1, 0, 0), c(0, 0, 12, 12, 0, 0))
  e$cmt <- "central"
  e$WT <- c(0.5, 0, 0.5, 0, 0, 0)
  .covNa(e, 1L, par = replace(.covPar, c("t1", "b1"), c(-0.3, 0.4)))
})

test_that("records of one time are one re-read of a steady-state infusion", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0, 1, 1, 1.5, 6), evid = c(1, 0, 0, 0, 0), amt = c(60, 0, 0, 0, 0))
  e[c("ss", "ii", "cmt")] <- list(c(1, 0, 0, 0, 0), c(12, 0, 0, 0, 0), "central")
  e$WT <- c(1, 0.5, 1, 1, 1)
  for (kind in 2:3) {
    e$rate <- c(1 - kind, 0, 0, 0, 0)
    expect_equal(.covNa(e, kind), 0)
  }
})

test_that("a model time right after the first dose keeps the interval up to it", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0, 3.2, 6), evid = c(1, 0, 0), amt = c(50, 0, 0), rate = c(20, 0, 0))
  e$cmt <- "central"
  for (wt in list(1, c(1, 0.3, 0.3))) {
    e$WT <- wt
    expect_equal(.covNa(e, 0L, more = "mtime(m1)=1"), 0)
    expect_equal(.covNa(transform(e, rate = 0), 0L, more = "mtime(m1)=1"), 0)
  }
})

test_that("a re-read tied with an arriving dose gives the infusion its derivative", {
  .covSkip()
  # b2 = 0: the rate stays, its derivative does not; the lagged depot dose arrives at the record at 2
  e <- data.frame(id = 1, time = c(0, 1.5, 2, 3, 5, 9), evid = c(1, 1, 1, 0, 0, 0), amt = c(60, 40, 20, 0, 0, 0))
  e$rate <- c(-1, 0, 0, 0, 0, 0)
  e$cmt <- c("central", "depot", rep("central", 4))
  e$WT <- c(0.5, 0.5, 1.3, 0.9, 1, 1)
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 1, %d, %d, 1, cl, v, %s, 0, 0, 0, ka)", w1, w2, v)
  }
  rate <- "exp(t2+b2*WT)"
  cmd <- c(paste0("rate(central)=", rate), "alag(depot)=0.5")
  w <- paste0("w", 1:2, "=", c(call(-37, -1 - 6 * 16, rate), call(-37, -2 - 6 * 16, paste0(rate, "*WT"))))
  s <- paste0("s", 1:2, "=", c(call(-16, 135), call(-16, 143)))
  lin <- .rx("rxode2")(paste(c(cmd, w, paste0("cp=", call(-1, -1)), s), collapse = "\n"))
  des <- c("d/dt(depot)=-ka*depot", "d/dt(central)=ka*depot-cl/v*central", "cp=central/v")
  ode <- .rx("rxode2")(paste(c(des, cmd), collapse = "\n"))
  p <- c(cl = 0.4, v = 3, ka = 0.6, t2 = log(12), b2 = 0)
  z <- .drRun(lin, p, e, addDosing = FALSE)
  cp <- function(d) .drRun(ode, replace(p, "b2", d), e, addDosing = FALSE)$cp
  # the infusion stops on the observation at 5
  ok <- z$time != 5
  expect_equal(z$s2[ok], ((cp(1e-4) - cp(-1e-4)) / 2e-4)[ok], tolerance = 1e-5)
})

test_that("a model time that the states move leaves the derivatives right or NA", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0, 0.7, 0.9, 1.5, 4, 8), evid = c(1, 0, 0, 0, 0, 0), amt = c(30, 0, 0, 0, 0, 0))
  e$rate <- 0
  e$cmt <- "central"
  m <- .rx("rxode2")(.covLin(1L, c("alag(central)=exp(t1+b1*WT)", "mtime(m1)=1+0.1*cp")))
  for (wt in list(1, c(0.2, 1, 1, 0.5, 1, 1))) {
    e$WT <- wt
    for (cov in c("locf", "nocb")) {
      # its own differences: the ODE solve reads another amount after the moved model time
      z <- function(d) .drRun(m, replace(.covPar, "t1", -0.7 + d), e, addDosing = FALSE, covsInterpolation = cov)
      fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
      s <- z(0)$s1
      ok <- !is.na(s)
      expect_false(anyNA(s[1:2]))
      expect_equal(s[ok], fd[ok], tolerance = 1e-5)
    }
  }
  # the row of a dose tied with a model time that moved
  e <- data.frame(id = 1, time = c(1.5, 2, 3, 13), evid = c(0, 1, 1, 0), amt = c(0, 50, 40, 0), rate = c(0, -2, -2, 0))
  e <- cbind(e, cmt = "central", WT = c(1, 0.5, 1, 0.3))
  dose <- c("f(central)=exp(t0+b0*WT)", "dur(central)=1.7+0.5*WT")
  m <- .rx("rxode2")(.covLin(0L, c(dose, "mtime(m1)=2+0.05*cp", "mtime(m2)=3+0.1*cp")))
  z <- function(d) .drRun(m, replace(.covPar, "t0", -0.1 + d), e, addDosing = TRUE)
  fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
  s <- z(0)$s1
  expect_lt(max(0, abs(s - fd), na.rm = TRUE), 1e-4)
  # the first of these model times moves at the dose at 2
  e <- data.frame(id = 1, time = c(0, 1, 2, 3), evid = c(1, 0, 1, 0), amt = c(30, 0, 40, 0), rate = 0, cmt = "central")
  e$WT <- c(1, 0.5, 0.3, 1)
  m <- .rx("rxode2")(.covLin(0L, c(dose[1], "mtime(m1)=2+0.05*cp")))
  z <- function(d) .drRun(m, replace(.covPar, "t0", -0.1 + d), e, addDosing = TRUE, nonmem = TRUE)
  fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
  s <- z(0)$s1
  expect_lt(max(0, abs(s - fd), na.rm = TRUE), 1e-4)
})

test_that("a start read again at the next record (nonmem) is right or NA", {
  .covSkip()
  cmd <- c("alag(central)=exp(t1+b1*WT)", "rate(central)=exp(t2+b2*WT)")
  p <- replace(.covPar, c("t1", "b1"), c(log(0.8), log(1.1 / 0.8)))
  # a lagged start at 3.1, where an observation and a model time are
  e <- data.frame(id = 1, time = c(2, 3.1, 4, 6, 9), evid = c(1, 0, 0, 0, 0), amt = c(40, 0, 0, 0, 0))
  e$rate <- c(-1, 0, 0, 0, 0)
  e$cmt <- "central"
  e$WT <- c(1, 0.3, 0.5, 0.5, 0.5)
  mt <- .rx("rxode2")(.covLin(1:2, c("mtime(m1)=3.1", cmd)))
  z <- function(d) .drRun(mt, replace(p, "t1", p[["t1"]] + d), e, addDosing = FALSE, nonmem = TRUE)
  fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
  s <- z(0)
  ok <- !is.na(s$s1) & s$time > 3.2
  expect_lt(max(0, abs(s$s1 - fd)[ok]), 1e-4)
  # the row of a steady-state dose has the rate of the next record, too
  e <- data.frame(id = 1, time = c(1, 2, 3, 5), evid = c(0, 1, 0, 0), amt = c(0, 40, 0, 0), rate = c(0, -1, 0, 0))
  e <- cbind(e, ss = c(0, 1, 0, 0), ii = c(0, 12, 0, 0), cmt = "central", WT = c(0.5, 0.5, 0.3, 1))
  ss <- .rx("rxode2")(.covLin(2L, cmd[2]))
  z <- function(d) .drRun(ss, replace(p, "b2", p[["b2"]] + d), e, addDosing = TRUE, nonmem = TRUE)
  fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
  s <- z(0)$s2
  expect_lt(max(0, abs(s - fd), na.rm = TRUE), 1e-4)
})

test_that("a steady-state rate() of the next record (nonmem) is right or NA with one weight, too", {
  .covSkip()
  e <- data.frame(id = 1, time = c(0, 1, 1.5, 3.5, 7.5), evid = c(1, 0, 1, 0, 0), amt = c(60, 0, 60, 0, 0))
  e$rate <- c(-1, 0, -1, 0, 0)
  e <- cbind(e, ss = c(0, 0, 1, 0, 0), ii = c(0, 0, 12, 0, 0), cmt = "central", WT = c(0, 1, 0, 1, 1))
  call <- function(w1, w2, v = "0") {
    sprintf("linCmtB(rx__PTR__, t, 0, 1, 0, %d, %d, 1, cl, v, %s, 0, 0, 0, 0.0)", w1, w2, v)
  }
  cp <- paste0("cp=", call(-1, -1))
  m <- list(
    direction = c("rate(central)=20+tr+5*WT", paste0("w=", call(-37, -33, "1")), cp, paste0("s=", call(-16, 135))),
    none = c("rate(central)=(20+5*WT)*exp(tr)", cp, paste0("s=", call(-16, 23)))
  )
  for (k in names(m)) {
    lin <- .rx("rxode2")(paste(m[[k]], collapse = "\n"))
    z <- function(d) .drRun(lin, c(cl = 0.4, v = 3, tr = d), e, addDosing = TRUE, nonmem = TRUE)
    fd <- (z(1e-5)$cp - z(-1e-5)$cp) / 2e-5
    expect_lt(max(0, abs(z(0)$s - fd), na.rm = TRUE), 1e-4)
  }
})
