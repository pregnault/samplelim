# Tests on the behaviour of the lim.exfoliate function ----

# The square [0, 1]^2 as Gx >= H, with x1 >= -1 (row 5, implied by x1 >= 0) and the
# equality x2 = 1/2 hidden as x2 >= 1/2 and -x2 >= -1/2 (rows 6 and 7): the polytope is
# the segment [0, 1] x {1/2}.
.lim_flat <- function() list(G = rbind(diag(2), -diag(2), c(1, 0), c(0, 1), c(0, -1)),
                             H = c(0, 0, -1, -1, -1, 0.5, -0.5))

# The same segment, reduced by hand to the coordinates y = x - x0 (Z the identity, no
# equality left): its hidden equality is y2 = 0.
.lim_flat_red <- function() {
  L <- .lim_flat(); x0 <- c(0.5, 0.5)
  list(G = L$G, H = L$H - as.numeric(L$G %*% x0), x0 = x0, Z = diag(2))
}

# A record must agree with the matrices it describes: the current rows are numbered
# 1, 2, ... in their order, and each current row is the original row it claims to be.
.check_record <- function(lim, G0, A0 = NULL) {
  tr <- lim.trace(lim)
  rows <- tr$G$row[!is.na(tr$G$row)]
  expect_identical(rows, seq_len(NROW(lim$G)))
  kept <- which(!is.na(tr$G$row))
  expect_true(all(tr$G$status[kept] == "kept"))
  # Without a change of coordinates, the current rows are the original rows themselves.
  if (is.null(lim$Z)) expect_equal(unname(lim$G), unname(G0[kept, , drop = FALSE]))
  mA <- if (length(lim$A) == 0L) 0L else nrow(lim$A)
  expect_identical(sum(!is.na(tr$A$row)), mA)
}

test_that("lim.exfoliate records the exfoliation of a raw lim object", {
  L <- .lim_flat()
  exf <- lim.exfoliate(L)
  # x2 = 1/2 appended once, from row 6; row 7 implied by it; x2 >= 0, x2 <= 1 and
  # x1 >= -1 redundant.
  expect_equal(exf$A, matrix(c(0, 1), 1))
  expect_equal(exf$B, 0.5)
  tr <- lim.trace(exf)
  expect_identical(tr$steps, "exfoliate")
  expect_identical(tr$G$status, c("kept", "redundant", "kept", "redundant", "redundant",
                                  "implicit", "implicit"))
  expect_identical(tr$G$step, c(NA, "exfoliate", NA, "exfoliate", "exfoliate",
                                "exfoliate", "exfoliate"))
  expect_identical(tr$G$row, c(1L, NA, 2L, NA, NA, NA, NA))
  expect_equal(tr$G$value, c(NA, NA, NA, NA, NA, 0.5, -0.5))   # x2 = 1/2, -x2 = -1/2
  expect_identical(tr$A$origin, "implicit")
  expect_identical(tr$A$G_row, 6L)
  expect_identical(tr$A$status, "kept")
  expect_identical(tr$A$row, 1L)
  .check_record(exf, L$G)
  # Nothing else is touched, and no change of coordinates is introduced.
  expect_null(exf$x0); expect_null(exf$Z)
})

test_that("lim.exfoliate agrees with pol.exfoliate, declared equalities included", {
  # x1 + x2 + x3 + x4 = 2 declared twice (the second copy, doubled, is redundant), with
  # x1 + x2 >= 1, x3 + x4 >= 1 and 0 <= x <= 1, which hide x1 + x2 = 1.
  A <- rbind(rep(1, 4), rep(2, 4)); B <- c(2, 4)
  G <- rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4))
  H <- c(1, 1, rep(0, 4), rep(-1, 4))
  L <- list(A = A, B = B, G = G, H = H, NUnknowns = 4L)
  pex <- pol.exfoliate(A = A, B = B, G = G, H = H)
  exf <- lim.exfoliate(L)
  expect_identical(exf$A, pex$A); expect_identical(exf$B, pex$B)
  expect_identical(exf$G, pex$G); expect_identical(exf$H, pex$H)
  expect_identical(exf$NUnknowns, 4L)
  tr <- lim.trace(exf)
  # Each status of the record is the one given by pol.exfoliate().
  expect_identical(tr$G$status == "implicit", pex$implicit)
  expect_identical(tr$G$status == "redundant", pex$redundant)
  expect_equal(tr$G$value, pex$value)
  expect_identical(tr$A$origin, c("declared", "declared", "implicit"))
  expect_identical(tr$A$status, c("kept", "redundant", "kept"))
  expect_identical(tr$A$G_row, c(NA, NA, attr(pex, "implicit_rows")))
  expect_identical(tr$A$row, c(1L, NA, 2L))
  .check_record(exf, G)
})

test_that("lim.exfoliate agrees with pol.exfoliate on BOWF-short", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  BOWF <- df2lim(DF)
  pex <- pol.exfoliate(A = BOWF$A, B = BOWF$B, G = BOWF$G, H = BOWF$H)
  exf <- lim.exfoliate(BOWF)
  expect_s3_class(exf, "lim")
  expect_identical(exf$G, pex$G); expect_identical(exf$A, pex$A)
  tr <- lim.trace(exf)
  expect_identical(tr$G$status == "redundant", pex$redundant)
  expect_identical(sum(tr$G$status == "redundant"), 28L)
  expect_identical(sum(tr$G$status == "implicit"), 0L)
  expect_identical(tr$A$status, rep("kept", 6))
  expect_identical(tr$A$row, 1:6)
  .check_record(exf, BOWF$G)
  # The other components of the lim object are left as they were.
  same <- setdiff(names(BOWF), c("A", "B", "G", "H"))
  expect_identical(exf[same], BOWF[same])
})

test_that("lim.exfoliate works on a reduced object, without changing coordinates", {
  # The square [0, 1]^2 reduced by hand to y = x - (0.5, 0.5), with x1 >= -1 and a
  # duplicated bound: only redundant rows, no equality appears.
  G <- rbind(diag(2), -diag(2), c(1, 0), c(1, 0)); x0 <- c(0.5, 0.5)
  red <- list(G = G, H = c(0, 0, -1, -1, -1, 0) - as.numeric(G %*% x0), x0 = x0,
              Z = diag(2))
  exf <- lim.exfoliate(red)
  expect_null(exf$A); expect_null(exf$B)
  expect_identical(exf$x0, x0); expect_identical(exf$Z, diag(2))
  tr <- lim.trace(exf)
  # Of the two copies of x1 >= 0 (rows 1 and 6), the first one is removed.
  expect_identical(tr$G$status, c("redundant", "kept", "kept", "kept", "redundant", "kept"))
  expect_identical(tr$G$row, c(NA, 1L, 2L, 3L, NA, 4L))
  expect_identical(nrow(tr$A), 0L)
  # The same on the output of lim.redpol(), which has no A either.
  L <- list(A = matrix(c(1, 1), 1), B = 1, G = rbind(diag(2), c(1, 0)), H = c(0, 0, -1))
  r <- lim.redpol(L)
  exf <- lim.exfoliate(r)
  expect_identical(exf$x0, r$x0); expect_identical(exf$Z, r$Z)
  expect_identical(lim.trace(exf)$G$status, c("kept", "kept", "redundant"))
})

test_that("lim.exfoliate gives a flat reduced object its equalities, in current coordinates", {
  red <- .lim_flat_red()
  exf <- lim.exfoliate(red)
  # The hidden equality y2 = 0, in the coordinates y: the object is no longer reduced.
  expect_equal(exf$A, matrix(c(0, 1), 1))
  expect_equal(exf$B, 0)
  expect_identical(exf$x0, red$x0); expect_identical(exf$Z, red$Z)
  tr <- lim.trace(exf)
  # The same statuses as for the raw object, the value of the equality being the one in
  # the current coordinates (y2 = 0, that is x2 = 1/2).
  expect_identical(tr$G$status, lim.trace(lim.exfoliate(.lim_flat()))$G$status)
  expect_equal(tr$G$value, c(NA, NA, NA, NA, NA, 0, 0))
  expect_identical(tr$A$origin, "implicit")
  expect_identical(tr$A$G_row, 6L)
  expect_identical(tr$A$row, 1L)
  # Mapped back by x = x0 + Z y, the new equality is x2 = 1/2.
  expect_equal(as.numeric(exf$A %*% t(exf$Z)), c(0, 1))
  expect_equal(exf$B + as.numeric(exf$A %*% t(exf$Z) %*% exf$x0), 0.5)
})

test_that("lim.exfoliate refers to the original rows after a previous step", {
  # A record in which a previous step removed original row 2 (x2 >= 0) and absorbed the
  # equalities: current row k is original row k + 1 for k >= 2. The implicit equality
  # found at current row 5 must be recorded as coming from original row 6.
  red <- .lim_flat_red()
  L <- red
  full <- .lim_flat()
  tr0 <- .lim_trace_update(.lim_trace_init(full), "reduce", G_removed = 2,
                           reduced = TRUE)
  L$G <- red$G[-2, ]; L$H <- red$H[-2]; L$preprocess <- tr0
  exf <- lim.exfoliate(L)
  tr <- lim.trace(exf)
  expect_identical(tr$steps, c("reduce", "exfoliate"))
  expect_identical(tr$G$status, c("kept", "redundant", "kept", "redundant", "redundant",
                                  "implicit", "implicit"))
  expect_identical(tr$G$step, c(NA, "reduce", NA, "exfoliate", "exfoliate",
                                "exfoliate", "exfoliate"))
  expect_identical(tr$A$G_row, 6L)
  expect_identical(tr$G$row, c(1L, NA, 2L, NA, NA, NA, NA))
  .check_record(exf, full$G)
})

test_that("lim.exfoliate twice changes nothing but the list of steps", {
  for (L in list(.lim_flat(), .lim_flat_red())) {
    e1 <- lim.exfoliate(L)
    e2 <- lim.exfoliate(e1)
    expect_identical(e2[c("A", "B", "G", "H", "x0", "Z")], e1[c("A", "B", "G", "H", "x0", "Z")])
    t1 <- lim.trace(e1); t2 <- lim.trace(e2)
    expect_identical(t2$G, t1$G)
    expect_identical(t2$A, t1$A)
    expect_identical(t2$steps, c("exfoliate", "exfoliate"))
  }
})

test_that("lim.exfoliate refuses a malformed object, or a record that does not match it", {
  expect_error(lim.exfoliate(list(G = diag(2))), "components G and H")
  L <- lim.exfoliate(.lim_flat())
  L$G <- rbind(L$G, c(1, 1)); L$H <- c(L$H, 0)          # a row added by hand
  expect_error(lim.exfoliate(L), "record does not match")
  L <- lim.exfoliate(.lim_flat())
  L$A <- NULL; L$B <- NULL                               # an equality removed by hand
  expect_error(lim.exfoliate(L), "record does not match")
})
