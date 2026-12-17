test_that("the Frechet exponential matches finite differences and runs on fvar", {
  .lc <- function(B, dB, t, fwd) {
    .Call(rxode2lincmt:::`_rxode2lincmt_expmFrechet`, B, dB, t, as.integer(fwd))
  }
  # a 2-compartment generator with an input-rate column (augmented), a step
  # with ||B t|| below and above the 1/2 of the series
  B <- rbind(
    c(-0.4, 0.2, 0.5),
    c(0.3, -0.2, 0),
    c(0, 0, 0)
  )
  dB <- rbind(c(-1, 0, 0), c(1, 0, 0), c(0, 0, 0))
  for (t in c(0.05, 0.8, 12)) {
    d <- .lc(B, dB, t, 0)
    h <- 1e-6
    fd <- (.lc(B + h * dB, dB, t, 0)$E - .lc(B - h * dB, dB, t, 0)$E) / (2 * h)
    expect_equal(d$dE, fd, tolerance = 1e-8)
    f <- .lc(B, dB, t, 1)
    expect_equal(f$E, d$E, tolerance = 1e-13)
    expect_equal(f$dE, d$dE, tolerance = 1e-10)
  }
})
