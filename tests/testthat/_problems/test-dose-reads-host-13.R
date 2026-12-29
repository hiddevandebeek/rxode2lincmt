# Extracted from test-dose-reads-host.R:13

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "rxode2lincmt", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
.rvEv <- function() data.frame(time = 0:3, cmt = c(0L, -1L, -1L, -1L), amt = c(100, 0, 0, 0), rate = 0)

# test -------------------------------------------------------------------------
.ev <- data.frame(time = c(0, 0, 3, 6), cmt = c(0L, 0L, -1L, -1L), amt = c(100, 50, 0, 0), rate = 0)
.ss <- data.frame(type = c(0L, 13L, 0L, 0L), tau = c(0, 12, 0, 0), var = c(0, 50, 0, 0), cmt = 0L)
.calls <- rbind(c(-16L, 0L), c(-16L, 7L), c(0L, -2L))
.got <- .hsRun(.ev, .hsPar(1, 0), 1, 0, useB = TRUE, calls = .calls, originMask = 257L, ss = .ss)$calls
expect_equal(.got[, 1], .got[, 3], tolerance = 1e-10)
expect_equal(.got[, 2], .got[, 3] / .hsPar(1, 0)[2], tolerance = 1e-10)
