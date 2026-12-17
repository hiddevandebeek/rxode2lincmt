# The closed-form second-order row (linCmtHessAnalyticRow) against the nested
# forward-mode path (analytic = FALSE) it replaces: amounts, Jacobian,
# amount Hessians and concentration Hessian agree step by step down a dosing
# history (the carried Hessians are each path's own).

.haMask <- function(ncmt, oral0) {
  as.integer(c(6L, 30L, 126L)[ncmt] + oral0)
}

.haChain <- function(theta, ncmt, oral0, trans, reg, analytic, ndiff = 0L) {
  .t <- c(theta, rep(0, 7))
  .m <- ncmt + oral0
  .n <- 2 * ncmt + oral0
  .alast <- rep(0, .m + ncmt * .n + oral0)
  .hc <- rep(0, .m * .n * .n)
  .ka <- if (oral0) theta[2 * ncmt + 1] else 0
  lapply(reg, function(s) {
    .alast[1] <<- .alast[1] + s$dose
    .r <- linCmtModelHess(
      s$dt, .t[1], .t[2],
      if (ncmt >= 2) .t[3] else 0, if (ncmt >= 2) .t[4] else 0,
      if (ncmt >= 3) .t[5] else 0, if (ncmt >= 3) .t[6] else 0, .ka,
      .alast, .hc, s$rate, ncmt, oral0, trans,
      ndiff = ndiff, analytic = analytic
    )
    .alast <<- .r$Alast
    .hc <<- as.vector(.r$H)
    .r
  })
}

.haReg <- function(oral0, ncmt, kind) {
  .m <- ncmt + oral0
  .r0 <- rep(0, .m)
  .rc <- .r0
  .rc[oral0 + 1] <- 40
  .rd <- .r0
  if (oral0) .rd[1] <- 25
  .dts <- c(1, 3, 8, 2, 10, 5, 7, 1e-3, 24, 0.5)
  .dose <- c(100, 0, 0, 100, 0, 100, 0, 0, 100, 0)
  .rate <- switch(
    kind,
    bolus = replicate(10, .r0, simplify = FALSE),
    infusion = c(list(.rc, .rc), replicate(8, .r0, simplify = FALSE)),
    depot = c(list(.rd, .rd), replicate(8, .r0, simplify = FALSE))
  )
  lapply(seq_along(.dts), function(i) {
    list(
      dt = .dts[i],
      dose = if (kind == "bolus") .dose[i] else if (i %in% c(1, 4)) 100 else 0,
      rate = .rate[[i]]
    )
  })
}

.haErr <- function(a, b) {
  max(abs(a - b)) / max(abs(b), 1e-300)
}

.haCases <- list(
  list(name = "1cmt iv", ncmt = 1L, oral0 = 0L, theta = c(2, 20)),
  list(name = "1cmt oral", ncmt = 1L, oral0 = 1L, theta = c(2, 20, 0.8)),
  list(name = "2cmt iv", ncmt = 2L, oral0 = 0L, theta = c(2, 20, 4, 40)),
  list(name = "2cmt oral", ncmt = 2L, oral0 = 1L, theta = c(2, 20, 4, 40, 0.8)),
  list(name = "3cmt iv", ncmt = 3L, oral0 = 0L, theta = c(2, 20, 4, 40, 1, 60)),
  list(name = "3cmt oral", ncmt = 3L, oral0 = 1L, theta = c(2, 20, 4, 40, 1, 60, 0.8))
)

for (.cs in .haCases) {
  for (.kind in c("bolus", "infusion", "depot")) {
    if (.kind == "depot" && .cs$oral0 == 0L) next
    for (.trans in c(1L, 2L)) {
      .lab <- paste0(.cs$name, " ", .kind, " trans ", .trans)
      test_that(paste("closed-form second-order row matches nested AD:", .lab), {
        .reg <- .haReg(.cs$oral0, .cs$ncmt, .kind)
        .linCmtSeqStats(TRUE)
        .a <- .haChain(.cs$theta, .cs$ncmt, .cs$oral0, .trans, .reg, TRUE)
        expect_gt(.linCmtSeqStats()[["hessAnalyticRows"]], length(.reg) %/% 2L)
        .linCmtSeqStats(TRUE)
        .b <- .haChain(.cs$theta, .cs$ncmt, .cs$oral0, .trans, .reg, FALSE)
        expect_equal(.linCmtSeqStats()[["hessAnalyticRows"]], 0L)
        for (.s in seq_along(.reg)) {
          expect_lt(.haErr(.a[[.s]]$fx, .b[[.s]]$fx), 1e-12)
          expect_lt(.haErr(.a[[.s]]$J, .b[[.s]]$J), 1e-12)
          expect_lt(.haErr(.a[[.s]]$H, .b[[.s]]$H), 1e-12)
          expect_lt(.haErr(.a[[.s]]$Hc, .b[[.s]]$Hc), 1e-12)
          expect_lt(.haErr(.a[[.s]]$Jg, .b[[.s]]$Jg), 1e-12)
        }
      })
    }
  }
}

test_that("closed-form second-order row honours a direction mask", {
  .cs <- .haCases[[4]]
  .reg <- .haReg(.cs$oral0, .cs$ncmt, "bolus")
  .nd <- bitwAnd(.haMask(.cs$ncmt, .cs$oral0), 1L + 2L + 8L + 16L)
  .a <- .haChain(.cs$theta, .cs$ncmt, .cs$oral0, 1L, .reg, TRUE, .nd)
  .b <- .haChain(.cs$theta, .cs$ncmt, .cs$oral0, 1L, .reg, FALSE, .nd)
  for (.s in seq_along(.reg)) {
    expect_lt(.haErr(.a[[.s]]$H, .b[[.s]]$H), 1e-12)
    expect_lt(.haErr(.a[[.s]]$Hc, .b[[.s]]$Hc), 1e-12)
  }
})

test_that("closed-form second-order row falls back near ka == k10", {
  .reg <- .haReg(1L, 1L, "bolus")
  .linCmtSeqStats(TRUE)
  .a <- .haChain(c(2, 20, 0.1), 1L, 1L, 1L, .reg, TRUE)
  expect_equal(.linCmtSeqStats()[["hessAnalyticRows"]], 0L)
  .b <- .haChain(c(2, 20, 0.1), 1L, 1L, 1L, .reg, FALSE)
  for (.s in seq_along(.reg)) {
    expect_lt(.haErr(.a[[.s]]$H, .b[[.s]]$H), 1e-12)
  }
})
