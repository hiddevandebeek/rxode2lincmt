# Test hook of the FOCEi contractions (src/linCmtAdjObs.h), one observation of the central amount per record: g, H and p
# of the two runs, then the same from the second-order forward lanes (g0, H0, p0).  wH: [rec]; wA: [lane][rec]
.lcAdjObs <- function(ncmt, oral, trans, th, lane, rec, wH, wA) {
  .r <- .Call(
    `_rxode2lincmt_lcAdjObs`,
    as.integer(ncmt),
    as.integer(oral),
    as.integer(trans),
    as.double(th),
    as.integer(lane),
    matrix(as.double(rec), nrow = NROW(rec)),
    as.double(wH),
    as.double(wA)
  )
  stats::setNames(.r, c("g", "H", "p", "g0", "H0", "p0"))
}
