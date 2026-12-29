# Extracted from test-dose-reads-host.R:26

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "rxode2lincmt", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
.rvEv <- function() data.frame(time = 0:3, cmt = c(0L, -1L, -1L, -1L), amt = c(100, 0, 0, 0), rate = 0)

# test -------------------------------------------------------------------------
.th <- .hsTheta(c(1, 1, 0, 0, 0, 0, 0), 4)
.th[3:4, 1] <- 2
.calls <- rbind(c(-3L, -3L), c(-3L, 0L), c(-14L, -3L))
.run <- function(lagMask) {
  .hsRun(.rvEv(), .th, 1, 0, useB = TRUE, calls = .calls, lagMask = lagMask, originMask = 1L)$calls
}
.got <- .run(0L)
expect_equal(.got, .run(1L))
expect_equal(.got[2:4, 1], 100 * exp(-c(1, 3, 5)), tolerance = 1e-10)
expect_true(all(is.na(.got[3:4, 3])))
