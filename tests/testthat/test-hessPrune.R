# The Hessian pass keeps only the second derivatives that have a marked parameter (bits 8-14 of
# ndiff: the parameter's bit shifted left by 8) and puts the marked parameters in the first lanes.
# A kept pair whose two lanes keep their relative order is the unpruned pass's bit for bit; one
# whose lanes swap (a marked parameter after an unmarked one in the parameter order) differs by
# the rounding of f'' g_i g_j (a few ulp, more after a steady-state solve).  A pair of two unmarked parameters is dropped
# (0) when the jet is built for that width (marks = lanes - 2 here), else it may be kept.

.hpFull <- function(ncmt, oral0) as.integer(c(6L, 30L, 126L)[ncmt] + oral0)
.hpBit <- function(ncmt, oral0) {
  # bit of each full-theta index (p1, v1, p2, ..., ka)
  c(c(2L, 4L, 8L, 16L, 32L, 64L)[seq_len(2 * ncmt)], if (oral0) 1L)
}

.hpChain <- function(ncmt, oral0, ndiff, type = 0L, inf = FALSE) {
  .m <- ncmt + oral0
  .n <- 2 * ncmt + oral0
  .th <- c(0.7, 8, 1.2, 5, 0.4, 3)[seq_len(2 * ncmt)]
  .ka <- 1.3
  .t <- c(.th, rep(0, 6 - 2 * ncmt))
  .alast <- rep(0, .m + ncmt * .n + oral0)
  .h <- rep(0, .m * .n * .n)
  .rate <- rep(0, .m)
  if (inf) {
    .rate[oral0 + 1] <- 40
  }
  .dt <- c(1, 3, 8, 2, 10)
  .dose <- c(100, 0, 0, 100, 0)
  lapply(seq_along(.dt), function(i) {
    .alast[1] <<- .alast[1] + .dose[i]
    .r <- linCmtModelHess(
      .dt[i],
      .t[1],
      .t[2],
      .t[3],
      .t[4],
      .t[5],
      .t[6],
      if (oral0) .ka else 0,
      .alast,
      .h,
      .rate,
      ncmt,
      oral0,
      1L,
      type = if (i == 1) type else 0L,
      tau = 12,
      tinf = 2,
      amt = 100,
      bolusCmt = 0L,
      ndiff = ndiff
    )
    .alast <<- .r$Alast
    .h <<- as.vector(.r$H)
    .r
  })
}

test_that("the pruned Hessian pass reads the unpruned one bit for bit", {
  for (.ncmt in 1:3) {
    for (.oral0 in 0:1) {
      .full <- .hpFull(.ncmt, .oral0)
      .bit <- .hpBit(.ncmt, .oral0)
      .n <- length(.bit)
      # marked parameters: the first, the last and a middle one, or one only
      for (.mk in list(c(1L, .n), 1L, c(2L, 3L)[c(2L, 3L) <= .n], seq_len(.n)[-1])) {
        .marks <- sum(.bit[.mk]) * 256L
        for (.sc in list(list(0L, FALSE), list(0L, TRUE), list(3L, FALSE), list(2L, TRUE))) {
          .a <- .hpChain(.ncmt, .oral0, .full, .sc[[1]], .sc[[2]])
          .b <- .hpChain(.ncmt, .oral0, .full + .marks, .sc[[1]], .sc[[2]])
          for (.i in seq_along(.a)) {
            expect_identical(.b[[.i]]$fx, .a[[.i]]$fx)
            expect_identical(.b[[.i]]$J, .a[[.i]]$J)
            expect_identical(.b[[.i]]$val, .a[[.i]]$val)
            expect_identical(.b[[.i]]$Jg, .a[[.i]]$Jg)
            .keep <- outer(seq_len(.n), seq_len(.n), function(k, l) k %in% .mk | l %in% .mk)
            # the pair keeps its lanes' order unless the marked one is the later of the two
            .flip <- outer(seq_len(.n), seq_len(.n), function(k, l) {
              .e <- ifelse(k %in% .mk, k, l)
              .o <- ifelse(k %in% .mk, l, k)
              (k %in% .mk | l %in% .mk) & !(k %in% .mk & l %in% .mk) & .o < .e
            })
            .ha <- .a[[.i]]$H
            .hb <- .b[[.i]]$H
            for (.c in seq_len(dim(.ha)[3])) {
              expect_identical(.hb[,, .c][.keep & !.flip], .ha[,, .c][.keep & !.flip])
              expect_equal(.hb[,, .c][.flip], .ha[,, .c][.flip], tolerance = 1e-9)
            }
            expect_identical(.b[[.i]]$Hc[.keep & !.flip], .a[[.i]]$Hc[.keep & !.flip])
            expect_equal(.b[[.i]]$Hc[.flip], .a[[.i]]$Hc[.flip], tolerance = 1e-9)
            if (length(.mk) == .n - 2L) {
              for (.c in seq_len(dim(.ha)[3])) {
                expect_true(all(.hb[,, .c][!.keep] == 0))
              }
            }
          }
        }
      }
    }
  }
})
