# The derivatives with respect to one compartment's lag (which1 = -9) and
# bioavailability (which1 = -10, F times the derivative) against differences of
# the solution with the dose records moved.

.omRun <- function(ev, theta, ncmt, oral0, q) {
  .hsRun(
    ev,
    theta,
    ncmt,
    oral0,
    useB = TRUE,
    calls = cbind(c(-9L, -10L), as.integer(q * 8L + 7L)),
    originMask = bitwShiftL(1L, ncmt + oral0) - 1L
  )
}
.omDiff <- function(move, theta, ncmt, oral0, h = 1e-4) {
  .u <- .hsRun(move(h), theta, ncmt, oral0)$lhs
  .d <- .hsRun(move(-h), theta, ncmt, oral0)$lhs
  (.u - .d) / (2 * h)
}
.omObs <- c(1, 3, 6, 9, 14, 20)
.omEv <- function(time, cmt, amt = 0, rate = 0) {
  .o <- length(.omObs)
  .e <- data.frame(
    time = c(time, .omObs),
    cmt = c(rep_len(cmt, length(time)), rep(-1L, .o)),
    amt = c(rep_len(amt, length(time)), rep(0, .o)),
    rate = c(rep_len(rate, length(time)), rep(0, .o))
  )
  .e[order(.e$time), ]
}
.omShapes <- expand.grid(ncmt = 1:3, oral0 = 0:1)

test_that("which1 = -9 is the lag derivative when the parameters change with time", {
  for (.s in seq_len(nrow(.omShapes))) {
    .n <- .omShapes$ncmt[.s]
    .o <- .omShapes$oral0[.s]
    # a bolus, then an infusion from 7.5 to 10.5, all into compartment 0
    .move <- function(h) .omEv(c(0.4, 7.5, 10.5) + h, 0L, c(100, 0, 0), c(0, 12, -12))
    .p <- .hsPar(.n, .o)
    # the parameters change at observations only, which do not move
    .k <- cumsum(c(TRUE, .move(0)$cmt[-9] < 0))
    .th <- matrix(rep(.p, each = 9), 9, 7) * (1 + 0.3 * sin(.k))
    .b <- .omRun(.move(0), .th, .n, .o, 0L)
    .fd <- .omDiff(.move, .th, .n, .o)
    .w <- .move(0)$cmt < 0
    expect_equal(.b$calls[.w, 1], .fd[.w], tolerance = 1e-6)
  }
})

test_that("which1 = -10 follows f() moving the end of a fixed-rate infusion", {
  for (.s in seq_len(nrow(.omShapes))) {
    .n <- .omShapes$ncmt[.s]
    .o <- .omShapes$oral0[.s]
    # F = 1 + h scales a bolus and the length of a 3 h infusion of rate 12
    .move <- function(h) .omEv(c(0.4, 7.5, 7.5 + 3 * (1 + h)), 0L, c(100 * (1 + h), 0, 0), c(0, 12, -12))
    .p <- .hsPar(.n, .o)
    .b <- .omRun(.move(0), .p, .n, .o, 0L)
    .fd <- .omDiff(.move, .p, .n, .o)
    .w <- .move(0)$cmt < 0
    expect_equal(.b$calls[.w, 2], .fd[.w], tolerance = 1e-6)
  }
})

test_that("which1 = -10 is NA when one of two running fixed-rate infusions stops", {
  .ev <- .omEv(c(0, 2, 5, 7), 0L, 0, c(12, 12, -12, -12))
  .b <- .omRun(.ev, .hsPar(1L, 0L), 1L, 0L, 0L)
  .t <- .ev$time[.ev$cmt < 0]
  .r <- .b$calls[.ev$cmt < 0, 2]
  expect_false(anyNA(.r[.t < 5]))
  expect_true(all(is.na(.r[.t > 5])))
})

test_that("which1 = -10 starts over at a reset that ends a fixed-rate infusion", {
  for (.s in seq_len(nrow(.omShapes))) {
    .n <- .omShapes$ncmt[.s]
    .o <- .omShapes$oral0[.s]
    # a reset at 5, while the infusion from 2 runs; then a bolus and an infusion
    .move <- function(h) {
      .e <- .omEv(c(2, 5.5, 7.5, 7.5 + 3 * (1 + h)), 0L, c(0, 100 * (1 + h), 0, 0), c(8, 0, 12, -12))
      .e <- rbind(.e, data.frame(time = 5, cmt = -3L, amt = 0, rate = 0))
      .e[order(.e$time), ]
    }
    .p <- .hsPar(.n, .o)
    .b <- .omRun(.move(0), .p, .n, .o, 0L)
    .fd <- .omDiff(.move, .p, .n, .o)
    .w <- .move(0)$cmt == -1 & .move(0)$time > 5
    expect_equal(.b$calls[.w, 2], .fd[.w], tolerance = 1e-6)
  }
})
