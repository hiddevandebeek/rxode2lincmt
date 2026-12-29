# Extracted from test-dose-reads-host.R:32

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "rxode2lincmt", path = "..")
attach(test_env, warn.conflicts = FALSE)

# prequel ----------------------------------------------------------------------
.rvEv <- function() data.frame(time = 0:3, cmt = c(0L, -1L, -1L, -1L), amt = c(100, 0, 0, 0), rate = 0)

# test -------------------------------------------------------------------------
.calls <- rbind(cbind(-9L, c(8L, 31L * 8L, 32L * 8L)), cbind(-10L, c(8L, 31L * 8L, 32L * 8L)))
.got <- .hsRun(.rvEv(), .hsPar(1, 0), 1, 0, useB = TRUE, calls = .calls, lagMask = 1L, originMask = 1L)$calls
expect_true(all(is.na(.got)))
