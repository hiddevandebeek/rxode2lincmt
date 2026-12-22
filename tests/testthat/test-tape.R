# The per-subject tape of linCmtB (one record per solved row): a replay of every record through the kernel step from
# its stored amounts equals the amounts the solve itself kept, bit for bit.
.tpTheta <- list(
  P1 = list(ncmt = 1L, oral = 1L, th = c(2, 10, 0, 0, 0, 0, 1.5)),
  P2 = list(ncmt = 2L, oral = 1L, th = c(4, 40, 8, 80, 0, 0, 1)),
  P3 = list(ncmt = 3L, oral = 1L, th = c(4, 40, 8, 80, 3, 200, 1))
)

.tpRun <- function(m, ev, ss = NULL) {
  .hsRun(ev, m$th, m$ncmt, m$oral, useB = TRUE, ss = ss, tape = TRUE)
}

test_that("replay from the tape equals linCmtB's amounts: bolus, infusion, ss", {
  for (nm in names(.tpTheta)) {
    m <- .tpTheta[[nm]]
    ev <- data.frame(
      time = c(0, 1, 3, 6, 24, 25, 27, 30, 48, 49, 52),
      cmt = c(0L, -1L, -1L, -1L, 0L, -1L, 0L, -1L, 0L, -1L, -1L),
      amt = c(500, 0, 0, 0, 300, 0, 200, 0, 100, 0, 0),
      rate = c(0, 0, 0, 0, 0, 0, 50, 0, 0, 0, 0)
    )
    .n <- nrow(ev)
    for (kind in c("none", "bolus", "inf")) {
      ss <- data.frame(type = rep(0L, .n), tau = 0, var = 0, cmt = 0L)
      if (kind == "bolus") {
        ss[1, ] <- list(3L, 24, 500, 0L)
      }
      ev1 <- ev
      if (kind == "inf") {
        ss[1, ] <- list(2L, 24, 5, 0L)
        ev1$rate[1] <- 100
      }
      r <- .tpRun(m, ev1, ss)$tape
      expect_gt(nrow(r$rows), 0)
      # the solve buffer holds the amounts after the row's bolus dose: add it to the replayed interval end (a
      # steady-state row ends at the steady state, no dose after it)
      rep <- r$replay
      for (k in seq_len(nrow(rep))) {
        i <- r$rows[k, 1] + 1
        if (r$rows[k, 5] == 0 && ev1$cmt[i] >= 0 && ev1$rate[i] == 0) {
          rep[k, ev1$cmt[i] + 1] <- rep[k, ev1$cmt[i] + 1] + ev1$amt[i]
        }
      }
      expect_equal(rep, r$after, tolerance = 1e-13, info = paste(nm, kind))
    }
  }
})

test_that("an added steady state (ss = 2) gives its interval's row and one of its own, no row per iteration or probe", {
  .ev <- data.frame(
    time = c(0, 1, 6, 10, 11, 14, 24, 27),
    cmt = c(0L, -1L, -1L, 0L, -1L, -1L, 0L, -1L),
    amt = c(500, 0, 0, 300, 0, 0, 200, 0),
    rate = 0
  )
  for (.nm in names(.tpTheta)) {
    for (.type in 12:13) {
      .e <- .ev
      .ss <- data.frame(type = rep(0L, nrow(.e)), tau = 0, var = 0, cmt = 0L)
      .ss[4, ] <- list(.type, 12, if (.type == 13L) 300 else 5, 0L)
      if (.type == 12L) {
        .e$rate[4] <- 60
      }
      .r <- .tpRun(.tpTheta[[.nm]], .e, .ss)$tape
      .l <- paste(.nm, .type)
      expect_equal(.r$rows[, 1], c(1, 2, 3, 3, 4, 5, 6, 7), info = .l)
      expect_equal(.r$rows[, 5], c(0, 0, 0, if (.type == 13L) 1 else 2, 0, 0, 0, 0), info = .l)
      expect_equal(.r$replay, .r$tapeAfter, tolerance = 1e-13, info = .l)
    }
  }
})
