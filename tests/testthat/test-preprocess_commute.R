# Tests: the pre-processing steps commute ----
#
# The three steps (lim.exfoliate(), lim.redpol(), lim.round()) are meant to be modular:
# the default path of rlim() is exfoliate, reduce, round (decision of 16/10/2026), but a
# user may apply them in another order, for instance to study the degradation of the
# sampling when a step is skipped or moved. This only makes sense if the order does not
# change the result where it should not: the same constraints are found redundant or
# implicit, and the polytope described at the end is the same set of fluxes. These tests
# check it on small polytopes built to exercise each kind of constraint, and on
# BOWF-short (inst/extdata).
#
# What is compared, and why:
# - the record (lim.trace()): the status of each original row of G, its current row, and
#   for the equalities their origin, the row of G they come from, their status and
#   current row. The columns `step` and `value` are not compared: `step` names the step
#   that settled the constraint, which is precisely what changes with the order (an
#   implicit equality is found by the exfoliation in one order, by the reduction in the
#   other), and `value` is the value b of g y = b in the coordinates of that step, which
#   are not the same in both orders;
# - the dimension, the number of columns of Z;
# - the affine space x0 + Im(Z): Z Z^T is the orthogonal projector onto Im(Z) (Z has
#   orthonormal columns after a reduction), so equal projectors mean equal directions,
#   and x0 may differ by a vector of Im(Z) only;
# - the polytope itself, through its support function h(u) = max { u'x : x in P } on
#   fixed random directions (set.seed), compared with the support function of the model
#   as declared. Two polytopes with the same support function on enough directions are
#   the same set, up to the tolerance of the linear programs.
# What is not compared: x0 itself, nor the draws of rlim(). The Chebyshev center chosen
# by lim.redpol() is not unique (a square has one, a rectangle a whole segment of them),
# and the rounding depends on the redundant rows still present (they move the analytic
# center), so two orders may describe the same polytope in different coordinates.


# Support function of the polytope held by a lim object at any stage: x = x0 + Z y with
# A y = B and G y >= H (x0 = 0 and Z the identity when no change of coordinates was
# applied). One linear program per direction, by .pol_lp() (GLPK), whose status is read
# so that an unbounded or failed program cannot pass for a value.
.support <- function(lim, U) {
  n <- ncol(lim$G)
  x0 <- if (is.null(lim$x0)) numeric(n) else as.numeric(lim$x0)
  Z <- if (is.null(lim$Z)) diag(n) else lim$Z
  # The equalities, if any, as two opposite inequalities, so that .pol_lp() sees one
  # system M y >= rhs.
  M <- lim$G; rhs <- lim$H
  if (length(lim$A) > 0L) {
    M <- rbind(M, lim$A, -lim$A); rhs <- c(rhs, lim$B, -lim$B)
  }
  apply(U, 2, function(u) {
    lp <- .pol_lp(as.numeric(crossprod(Z, u)), M, rhs, max = TRUE, free = n)
    if (lp$status != "optimal") stop("support function: ", lp$status)
    sum(u * x0) + lp$optimum
  })
}

# Fixed directions, drawn once with a fixed seed: the comparison must not depend on the
# random state left by another test.
.directions <- function(n, k = 20) {
  withr::with_seed(20261217, matrix(rnorm(n * k), n, k))
}

# The parts of the record that must not depend on the order of the steps (see the
# header). For the equalities, the rows are sorted by origin, then by row of G: the
# declared equalities keep their order whatever the steps, but the implicit ones are
# appended in the order in which a step finds them. Both orders run the same search
# (.pol_implicit(), one equality at a time, the closest first), so on these polytopes
# they are appended in the same order; sorting only keeps the comparison meaningful if
# a future change of the search appends them in another order, which would not change
# the polytope. The current rows (`row`) are then compared as a set of the same rows.
.record <- function(lim) {
  tr <- lim.trace(lim)
  A <- tr$A[order(tr$A$origin, tr$A$G_row), c("origin", "G_row", "status", "row")]
  rownames(A) <- NULL
  list(G = tr$G[, c("status", "row")], A = A)
}

# The comparison of two objects describing (supposedly) the same pre-processed
# polytope. `L` is the model as declared, the reference of the support function.
.expect_same_polytope <- function(P1, P2, L, tol = 1e-8) {
  expect_identical(.record(P1), .record(P2))
  # Same dimension, and the same affine space.
  expect_identical(ncol(P1$Z), ncol(P2$Z))
  expect_equal(P1$Z %*% t(P1$Z), P2$Z %*% t(P2$Z), tolerance = tol)
  d <- P1$x0 - P2$x0
  expect_lt(max(abs(d - P1$Z %*% crossprod(P1$Z, d))), tol * max(1, abs(P1$x0)))
  # Same polytope, and the polytope of the model: the support functions agree on every
  # direction, relative to the size of the polytope.
  U <- .directions(ncol(L$G))
  s <- .support(L, U)
  scale <- max(1, abs(s))
  expect_lt(max(abs(.support(P1, U) - s)), tol * scale)
  expect_lt(max(abs(.support(P2, U) - s)), tol * scale)
}

# Exfoliate then reduce, against reduce then exfoliate. After a reduction with
# test = TRUE no equality is left to find, so the second path ends reduced; if the
# exfoliation did find equalities in the reduced coordinates, the object would no longer
# be reduced, and it is reduced again, as rlim() would do.
.both_orders <- function(L) {
  er <- lim.redpol(lim.exfoliate(L))
  re <- lim.exfoliate(lim.redpol(L))
  if (length(re$A) > 0L) re <- lim.redpol(re)
  list(er = er, re = re)
}

# The test polytopes, one per kind of constraint:
# - the square [0, 1]^2 with x1 >= -1 (redundant, implied by x1 >= 0) and x2 >= 0
#   declared twice (one copy redundant): no equality at all;
# - the cube [0, 1]^3 with x1 + x2 = 1 hidden as x1 + x2 >= 1 and -x1 - x2 >= -1: an
#   implicit equality that fixes no unknown, a combination of two of them;
# - the cube [0, 1]^3 with the flux x3 fixed to 0.3 by x3 >= 0.3 and -x3 >= -0.3: an
#   implicit equality that fixes one unknown, and makes x3 >= 0 and x3 <= 1 redundant;
# - the cube [0, 1]^3 with x1 + x2 = 1 declared twice (the second copy doubled, hence
#   redundant) and three rows constant on {Ax = B}: x1 + x2 >= 0.5 (strict, redundant),
#   -x1 - x2 >= -1 and x1 + x2 >= 1 (tight, implicit equalities implied by A).
.toys <- function() list(
  square = list(G = rbind(diag(2), -diag(2), c(1, 0), c(0, 1)),
                H = c(0, 0, -1, -1, -1, 0)),
  hidden = list(G = rbind(diag(3), -diag(3), c(1, 1, 0), c(-1, -1, 0)),
                H = c(0, 0, 0, -1, -1, -1, 1, -1)),
  fixed = list(G = rbind(diag(3), -diag(3), c(0, 0, 1), c(0, 0, -1)),
               H = c(0, 0, 0, -1, -1, -1, 0.3, -0.3)),
  constant = list(A = rbind(c(1, 1, 0), c(2, 2, 0)), B = c(1, 2),
                  G = rbind(diag(3), -diag(3), c(1, 1, 0), c(-1, -1, 0), c(1, 1, 0)),
                  H = c(0, 0, 0, -1, -1, -1, 0.5, -1, 1))
)

.bowf <- function() {
  df2lim(system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim"))
}


test_that("exfoliate then reduce, or reduce then exfoliate: same result on small polytopes", {
  toys <- .toys()
  # The expected statuses, written out once, so that the test does not only say that
  # both orders agree, but also that they agree on the right answer. When two rows are
  # equivalent on the polytope, only one of them is redundant, and which one is a
  # convention: .pol_redundant() tests the rows in their order, each against the rows
  # still kept, so the first of two equivalent rows is found implied by the second and
  # removed, and the second, tested once the first is gone, is kept. Hence, in the
  # square, x2 >= 0 (row 2) is redundant and its copy (row 6) kept; on x1 + x2 = 1,
  # x1 >= 0 (row 1) is equivalent to -x2 >= -1 (row 5), and x2 >= 0 (row 2) to
  # -x1 >= -1 (row 4), so rows 1 and 2 are redundant. Both orders of the steps follow
  # the same convention, which the comparison of the records below checks.
  expected <- list(
    square = c("kept", "redundant", "kept", "kept", "redundant", "kept"),
    hidden = c("redundant", "redundant", "kept", "kept", "kept", "kept",
               "implicit", "implicit"),
    fixed = c("kept", "kept", "redundant", "kept", "kept", "redundant",
              "implicit", "implicit"),
    constant = c("redundant", "redundant", "kept", "kept", "kept", "kept",
                 "redundant", "implicit", "implicit"))
  dims <- c(square = 2L, hidden = 2L, fixed = 2L, constant = 2L)
  for (nm in names(toys)) {
    L <- toys[[nm]]
    p <- .both_orders(L)
    expect_identical(lim.trace(p$er)$G$status, expected[[nm]], label = nm)
    expect_identical(ncol(p$er$Z), dims[[nm]], label = nm)
    .expect_same_polytope(p$er, p$re, L)
    # Both end reduced, with every step recorded in the order applied.
    expect_null(p$er$A); expect_null(p$re$A)
    expect_identical(lim.trace(p$er)$steps, c("exfoliate", "reduce"))
    expect_identical(lim.trace(p$re)$steps, c("reduce", "exfoliate"))
  }
  # The equalities: one implicit equality for the hidden and the fixed ones, coming from
  # the first of the two opposite rows (row 7), kept and absorbed by the reduction; for
  # the declared pair, the doubled copy is redundant and no implicit equality is
  # appended, since the tight rows are implied by A.
  for (nm in c("hidden", "fixed")) {
    p <- .both_orders(toys[[nm]])
    A <- lim.trace(p$re)$A
    expect_identical(A$origin, "implicit")
    expect_identical(A$G_row, 7L)
    expect_identical(A$status, "kept")
    expect_identical(A$row, NA_integer_)
  }
  p <- .both_orders(toys$constant)
  A <- lim.trace(p$re)$A
  expect_identical(A$origin, c("declared", "declared"))
  expect_identical(A$status, c("kept", "redundant"))
})

test_that("exfoliate then reduce, or reduce then exfoliate: same result on BOWF-short", {
  L <- .bowf()
  p <- .both_orders(L)
  # 44 rows of G kept, 28 redundant, no implicit equality; the 6 declared equalities
  # independent and kept; dimension 28 - 6 = 22.
  tr <- lim.trace(p$er)
  expect_identical(sum(tr$G$status == "kept"), 44L)
  expect_identical(sum(tr$G$status == "redundant"), 28L)
  expect_identical(sum(tr$G$status == "implicit"), 0L)
  expect_identical(tr$A$status, rep("kept", 6))
  expect_identical(ncol(p$er$Z), 22L)
  # The support function of BOWF-short reaches a few hundred: the relative tolerance
  # of .expect_same_polytope() allows for the accumulated rounding errors of the
  # changes of coordinates (about 2e-11 here).
  .expect_same_polytope(p$er, p$re, L)
})

test_that("a reduction that missed an equality: exfoliate, then reduce again", {
  # The segment [0, 1] x {1/2}, as the square [0, 1]^2 with x1 >= -1 (redundant) and
  # x2 = 1/2 hidden as x2 >= 1/2 and -x2 >= -1/2. lim.redpol() would find the hidden
  # equality itself; a reduction that did not look for it (built by hand here, moving
  # the origin to (1/2, 1/2) with Z the identity, as a former version without the test
  # would) leaves a flat polytope. The exfoliation finds y2 = 0 in the reduced
  # coordinates, and a second reduction gives the same result as the default order.
  seg <- list(G = rbind(diag(2), -diag(2), c(1, 0), c(0, 1), c(0, -1)),
              H = c(0, 0, -1, -1, -1, 0.5, -0.5))
  x0 <- c(0.5, 0.5)
  red <- list(G = seg$G, H = seg$H - as.numeric(seg$G %*% x0), x0 = x0, Z = diag(2))
  red$preprocess <- .lim_trace_update(.lim_trace_init(red), "reduce", reduced = TRUE)
  flat <- lim.exfoliate(red)
  expect_identical(nrow(flat$A), 1L)          # the object is no longer reduced
  again <- lim.redpol(flat)
  default <- lim.redpol(lim.exfoliate(seg))
  expect_identical(lim.trace(again)$steps, c("reduce", "exfoliate", "reduce"))
  expect_identical(lim.trace(again)$G$status,
                   c("kept", "redundant", "kept", "redundant", "redundant",
                     "implicit", "implicit"))
  expect_identical(ncol(again$Z), 1L)
  .expect_same_polytope(again, default, seg)
  # The values of the implicit equalities differ, and rightly so: y2 = 0 in the
  # coordinates of the first reduction, x2 = 1/2 in the unknowns.
  expect_equal(lim.trace(again)$G$value[6:7], c(0, 0))
  expect_equal(lim.trace(default)$G$value[6:7], c(0.5, -0.5))
})

test_that("exfoliating before or after the rounding gives the same statuses", {
  # The rounding keeps every row of G (it only changes coordinates, G Z), so it must not
  # change which rows the exfoliation finds redundant or implicit. The two orders do not
  # give the same coordinates (the redundant rows move the analytic center at which the
  # rounding is made), hence only the record and the polytope are compared, not x0 or Z.
  # The rounding needs a polytope without equality: the models are reduced first.
  check <- function(L, start) {
    before <- lim.round(lim.exfoliate(start))
    after <- lim.exfoliate(lim.round(start))
    expect_identical(lim.trace(before)$G[, c("status", "row")],
                     lim.trace(after)$G[, c("status", "row")])
    expect_identical(lim.trace(before)$A[, c("origin", "G_row", "status", "row")],
                     lim.trace(after)$A[, c("origin", "G_row", "status", "row")])
    expect_identical(ncol(before$Z), ncol(after$Z))
    # Both are the polytope of the model, and so is the default path applied by hand.
    U <- .directions(ncol(L$G))
    s <- .support(L, U)
    tol <- 1e-8 * max(1, abs(s))
    expect_lt(max(abs(.support(before, U) - s)), tol)
    expect_lt(max(abs(.support(after, U) - s)), tol)
    expect_identical(lim.trace(before)$G$status,
                     lim.trace(lim.round(lim.redpol(lim.exfoliate(L))))$G$status)
  }
  toys <- .toys()
  # The square has no equality: it can be rounded as it is, without reduction.
  check(toys$square, toys$square)
  for (nm in names(toys)) check(toys[[nm]], lim.redpol(toys[[nm]]))
  L <- .bowf()
  check(L, lim.redpol(L))
})
