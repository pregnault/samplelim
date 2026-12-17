# Tests on the behaviour of the pol.exfoliate function and of its internal steps ----

# The square [-1, 1]^2, as Gx >= H.
.square <- function() list(G = rbind(c(-1, 0), c(0, -1), c(1, 0), c(0, 1)),
                           H = c(-1, -1, -1, -1))

# Support function of {Gx >= H} in direction u: two descriptions define the same
# polytope if and only if they have the same support function in every direction.
.support <- function(G, H, u) {
  d <- ncol(G)
  sol <- Rglpk::Rglpk_solve_LP(u, G, rep(">=", nrow(G)), H, max = TRUE,
                               bounds = list(lower = list(ind = seq_len(d),
                                                          val = rep(-Inf, d))))
  if (sol$status != 0L) NA_real_ else sol$optimum
}

.same_polytope <- function(G1, H1, G2, H2, n = 50, seed = 1) {
  set.seed(seed)
  U <- matrix(rnorm(n * ncol(G1)), ncol = ncol(G1))
  max(vapply(seq_len(n), function(i)
    abs(.support(G1, H1, U[i, ]) - .support(G2, H2, U[i, ])), numeric(1)))
}

# .pol_eq_independent ----

test_that(".pol_eq_independent keeps the first independent rows, in their order", {
  # row 2 = 2 * row 1, row 4 = row 1 + row 3, row 5 is zero: rows 1 and 3 are kept
  A <- rbind(c(1, 1, 0), c(2, 2, 0), c(0, 1, 1), c(1, 2, 1), c(0, 0, 0))
  B <- c(1, 2, 3, 4, 0)
  eq <- .pol_eq_independent(A, B)
  expect_equal(eq$redundant_eq, c(FALSE, TRUE, FALSE, TRUE, TRUE))
  expect_equal(eq$A, A[c(1, 3), ])
  expect_equal(eq$B, B[c(1, 3)])
  # the result does not depend on the scale of the rows
  eq <- .pol_eq_independent(A * c(1e-6, 1, 1e6, 1, 1), B * c(1e-6, 1, 1e6, 1, 1))
  expect_equal(eq$redundant_eq, c(FALSE, TRUE, FALSE, TRUE, TRUE))
})

test_that(".pol_eq_independent handles no equality, independent rows, only zero rows", {
  expect_identical(.pol_eq_independent(NULL, NULL),
                   list(A = NULL, B = NULL, redundant_eq = logical(0)))
  A <- rbind(c(1, 0, 0), c(0, 1, 0))
  eq <- .pol_eq_independent(A, c(1, 2))
  expect_identical(eq$A, A)
  expect_false(any(eq$redundant_eq))
  eq <- .pol_eq_independent(matrix(0, 2, 3), c(0, 0))     # "0 = 0", twice
  expect_null(eq$A); expect_null(eq$B)
  expect_equal(eq$redundant_eq, c(TRUE, TRUE))
})

test_that(".pol_eq_independent refuses an incompatible system", {
  # x1 + x2 = 1 and 2 x1 + 2 x2 = 3
  expect_error(.pol_eq_independent(rbind(c(1, 1), c(2, 2)), c(1, 3)), "row\\(s\\) 2")
  expect_error(.pol_eq_independent(matrix(0, 1, 2), 1), "no solution")
})

# pol.exfoliate ----

test_that("pol.exfoliate removes an implied constraint and the first of two copies", {
  sq <- .square()
  # x1 <= 5 (row 5) is implied by x1 <= 1 (row 1), which is written again as row 6
  G <- rbind(sq$G, c(-1, 0), c(-1, 0)); H <- c(sq$H, -5, -1)
  exf <- pol.exfoliate(G = G, H = H)
  expect_equal(exf$redundant, c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE))
  expect_false(any(exf$implicit))
  expect_true(all(is.na(exf$value)))
  expect_equal(exf$G, G[c(2, 3, 4, 6), ])
  expect_equal(exf$H, H[c(2, 3, 4, 6)])
  expect_lt(.same_polytope(G, H, exf$G, exf$H), 1e-9)
})

test_that("pol.exfoliate leaves a description without redundancy untouched", {
  sq <- .square()
  exf <- pol.exfoliate(G = sq$G, H = sq$H)
  expect_false(any(exf$redundant))
  expect_false(any(exf$implicit))
  expect_null(exf$A); expect_null(exf$B)
  expect_identical(exf$redundant_eq, logical(0))
  expect_equal(exf$G, sq$G)
  expect_named(exf, c("A", "B", "G", "H", "implicit", "redundant", "value",
                      "redundant_eq"))
  expect_identical(attr(exf, "implicit_rows"), integer(0))
})

test_that("pol.exfoliate removes a redundant equality and tests within {Ax = B}", {
  # square of R^3 in the plane x3 = 1/2, the plane written twice (2 x3 = 1 second);
  # x1 + x3 >= -1, that is x1 >= -3/2 on the plane, is implied by x1 >= -1 there, but
  # not in R^3, where x3 is free
  A <- rbind(c(0, 0, 1), c(0, 0, 2)); B <- c(0.5, 1)
  G <- rbind(cbind(.square()$G, 0), c(1, 0, 1)); H <- c(.square()$H, -1)
  exf <- pol.exfoliate(A = A, B = B, G = G, H = H)
  expect_equal(exf$redundant_eq, c(FALSE, TRUE))
  expect_equal(exf$A, A[1, , drop = FALSE])
  expect_equal(exf$B, 0.5)
  expect_equal(exf$redundant, c(FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_false(pol.exfoliate(G = G, H = H)$redundant[5])      # without the plane
})

test_that("pol.exfoliate settles the rows constant on {Ax = B}", {
  # x1 + x2 = 1 within [0, 1]^2; x1 + x2 >= 1 holds as an equality (implicit, value 1),
  # 2 x1 + 2 x2 >= 0 holds strictly (redundant), and x1 + x2 >= 2 empties the polytope
  A <- matrix(c(1, 1), 1); B <- 1
  G <- rbind(diag(2), -diag(2), c(1, 1), c(2, 2)); H <- c(0, 0, -1, -1, 1, 0)
  exf <- pol.exfoliate(A = A, B = B, G = G, H = H)
  expect_equal(exf$implicit, c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE))
  expect_equal(exf$value[5], 1)
  expect_true(all(is.na(exf$value[-5])))
  expect_true(exf$redundant[6])
  expect_false(any(exf$implicit & exf$redundant))
  # on the segment, x1 >= 0 and -x2 >= -1 are the same constraint (x2 = 1 - x1), and so
  # are x2 >= 0 and -x1 >= -1: the first copy of each pair is removed
  expect_equal(exf$redundant[1:4], c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(nrow(exf$G), 2)
  expect_error(pol.exfoliate(A = A, B = B, G = rbind(G, c(1, 1)), H = c(H, 2)), "empty")
})

test_that("pol.exfoliate removes a zero row, which always holds", {
  sq <- .square()
  exf <- pol.exfoliate(G = rbind(sq$G, c(0, 0)), H = c(sq$H, -1))
  expect_equal(exf$redundant, c(FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_error(pol.exfoliate(G = rbind(sq$G, c(0, 0)), H = c(sq$H, 1)), "empty")
})

test_that("pol.exfoliate refuses incompatible equalities and malformed input", {
  sq <- .square()
  A <- rbind(c(1, 1), c(2, 2))
  expect_error(pol.exfoliate(A = A, B = c(0, 1), G = sq$G, H = sq$H), "no solution")
  expect_error(pol.exfoliate(G = sq$G, H = sq$H[-1]), "incompatible")
  expect_error(pol.exfoliate(G = NULL, H = sq$H), "0 dimensions")
  expect_error(pol.exfoliate(A = matrix(1, 1, 3), B = 1, G = sq$G, H = sq$H),
               "incompatible")
})

test_that("pol.exfoliate refuses an empty polytope found by a linear program", {
  # x1 >= 1 and -x1 >= 0 have no common point: testing x2 >= 0 against them, the
  # linear program is infeasible
  expect_error(pol.exfoliate(G = rbind(c(1, 0), c(-1, 0), c(0, 1)), H = c(1, 0, 0)),
               "no common point")
})

test_that("pol.exfoliate measures within {Ax = B}: a row almost along A is kept", {
  # simplex x1 + x2 + x3 = 1, x >= 0, and g x >= M - 0.9 with g = M (1, 1, 1) + (1, -1, 0),
  # that is x1 - x2 >= -0.9 on the simplex: not redundant, whatever M
  for (M in c(0, 1e3, 1e8)) {
    G <- rbind(diag(3), M * c(1, 1, 1) + c(1, -1, 0)); H <- c(0, 0, 0, M - 0.9)
    exf <- pol.exfoliate(A = matrix(1, 1, 3), B = 1, G = G, H = H)
    expect_false(exf$redundant[4])
    expect_false(exf$implicit[4])
  }
})

test_that("pol.exfoliate works at a point of {Ax = B} whatever the scales of A", {
  # x1 = 1/2 and x2 = 1/2 written with coefficients s^-1 and s, on the cube [0, 1]^3:
  # the segment x1 = x2 = 1/2, x3 in [0, 1]. x1 >= 0, x2 >= 0, x1 <= 1, x2 <= 1 hold
  # strictly there (redundant), x3 >= 0 and x3 <= 1 are kept. ginv() drops the small
  # row from a ratio of 1e8 on, and an origin x0 = (0, 1/2, 0) off {Ax = B} made
  # x1 >= 0 an implicit equality of value 0.
  G <- rbind(diag(3), -diag(3)); H <- c(0, 0, 0, -1, -1, -1)
  for (s in c(1, 1e3, 1e4, 1e5, 1e6)) {
    A <- rbind(c(1 / s, 0, 0), c(0, s, 0)); B <- c(0.5 / s, 0.5 * s)
    exf <- pol.exfoliate(A, B, G, H)
    expect_false(any(exf$implicit))
    expect_equal(exf$redundant, c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE))
    expect_equal(exf$redundant_eq, c(FALSE, FALSE))
  }
})

test_that("pol.exfoliate handles unbounded polyhedra", {
  exf <- pol.exfoliate(G = diag(2), H = c(0, 0))                    # the orthant
  expect_false(any(exf$redundant | exf$implicit))
  exf <- pol.exfoliate(G = rbind(diag(2), c(1, 1)), H = c(0, 0, -1))
  expect_equal(exf$redundant, c(FALSE, FALSE, TRUE))
})

test_that("pol.exfoliate finds the 28 redundant constraints of BOWF-short", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  BOWF <- df2lim(DF)
  red <- lim.redpol(BOWF)
  exf <- pol.exfoliate(G = red$G, H = red$H)
  expect_equal(nrow(red$G), 72)
  expect_equal(sum(exf$redundant), 28)
  expect_lt(.same_polytope(red$G, red$H, exf$G, exf$H, n = 30), 1e-6)
  # on the full polytope, with Ax = B in every program: the same 28 constraints
  full <- pol.exfoliate(A = BOWF$A, B = BOWF$B, G = BOWF$G, H = BOWF$H)
  expect_identical(full$redundant, exf$redundant)
  expect_false(any(full$implicit))
  expect_false(any(full$redundant_eq))
  expect_identical(attr(full, "implicit_rows"), integer(0))
  expect_identical(full$A, BOWF$A)
  # without the equalities, the programs miss some of them
  expect_lt(sum(pol.exfoliate(G = BOWF$G, H = BOWF$H)$redundant), 28)
})

# Implicit equalities (.pol_implicit) ----

test_that("pol.exfoliate moves a hidden implicit equality to A", {
  # x1 + x2 + x3 + x4 = 2, x1 + x2 >= 1, x3 + x4 >= 1, 0 <= x <= 1 force x1 + x2 = 1
  # and x3 + x4 = 1, a fixed combination of unknowns, none of them fixed
  A <- matrix(1, 1, 4); B <- 2
  G <- rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4))
  H <- c(1, 1, rep(0, 4), rep(-1, 4))
  exf <- pol.exfoliate(A = A, B = B, G = G, H = H)
  expect_equal(exf$implicit, c(TRUE, TRUE, rep(FALSE, 8)))
  # x3 + x4 = 1 follows from the two others: only x1 + x2 = 1 is appended
  expect_equal(exf$A, rbind(A, G[1, ]))
  expect_equal(exf$B, c(B, 1))
  expect_identical(attr(exf, "implicit_rows"), 1L)
  expect_equal(exf$value[1:2], c(1, 1))
  expect_true(all(is.na(exf$value[-(1:2)])))
  # then x1 <= 1 follows from x1 + x2 = 1 and x2 >= 0, and so on: 4 of the 8 bounds
  expect_equal(sum(exf$redundant), 4)
  expect_false(any(exf$implicit & exf$redundant))
  expect_equal(nrow(exf$G), 4)
  # the polytope now has an interior point within {Ax = B}
  expect_gt(pol.center(A = exf$A, B = exf$B, G = exf$G, H = exf$H,
                       type = "chebyshev")$radius, 0.1)
})

test_that("pol.exfoliate moves a fixed flux, written as two inequalities, once", {
  # the segment {x2 = 0, -1 <= x1 <= 1}, written x2 >= 0 and -x2 >= 0
  G <- rbind(c(-1, 0), c(1, 0), c(0, 1), c(0, -1)); H <- c(-1, -1, 0, 0)
  exf <- pol.exfoliate(G = G, H = H)
  expect_equal(exf$implicit, c(FALSE, FALSE, TRUE, TRUE))
  expect_equal(exf$A, matrix(c(0, 1), 1))     # one of the two, A keeping full rank
  expect_equal(exf$B, 0)
  expect_identical(attr(exf, "implicit_rows"), 3L)
  expect_equal(exf$value[3:4], c(0, 0))
  expect_equal(nrow(exf$G), 2)
  # the same with declared equalities: the implicit one is appended after them
  A <- matrix(c(1, 0, 0), 1); B <- 0.5
  exf <- pol.exfoliate(A = A, B = B, G = cbind(G, 0), H = H)
  expect_equal(exf$A, rbind(A, c(0, 1, 0)))
  expect_identical(attr(exf, "implicit_rows"), 3L)
})

test_that("pol.exfoliate appends an implicit equality whatever the scale of the rows", {
  # 1e4 (x1 + x2) = 2e4, 1e-4 (x1 - x2) >= 0 and 1e-4 (x2 - x1) >= 0: x1 = x2 = 1
  G <- rbind(1e-4 * c(1, -1, 0), 1e-4 * c(-1, 1, 0), rbind(diag(3), -diag(3)))
  H <- c(0, 0, 0, 0, 0, -3, -3, -1)
  exf <- pol.exfoliate(A = 1e4 * matrix(c(1, 1, 0), 1), B = 2e4, G = G, H = H)
  expect_equal(exf$implicit[1:2], c(TRUE, TRUE))
  expect_equal(qr(exf$A / sqrt(rowSums(exf$A^2)))$rank, 2)
  expect_gt(max(abs(exf$A %*% c(2, 0, 0.5) - exf$B)), 1e-6)   # (2, 0, .) is not in P
})

test_that("pol.exfoliate keeps a row almost constant on {Ax = B} that cuts the polytope", {
  # x1 + x3 = 0 and (1 + 1e-8) x1 + x3 >= 0, that is 1e-8 x1 >= 0
  G <- rbind(c(1 + 1e-8, 0, 1), rbind(diag(3), -diag(3))); H <- c(0, rep(-1, 6))
  exf <- pol.exfoliate(A = matrix(c(1, 0, 1), 1), B = 0, G = G, H = H)
  expect_false(exf$redundant[1])
  expect_false(exf$implicit[1])
})

test_that("pol.exfoliate takes as value of an implicit equality the middle of its range", {
  # 1e-10 <= x1 <= 2e-10, 0 <= x2 <= 1, and the redundant x1 >= 0 first
  G <- rbind(c(1, 0), c(1, 0), c(-1, 0), c(0, 1), c(0, -1)); H <- c(0, 1e-10, -2e-10, 0, -1)
  exf <- pol.exfoliate(G = G, H = H)
  expect_equal(nrow(exf$A), 1)
  v <- exf$B / exf$A[1, 1]
  expect_gte(v, 1e-10); expect_lte(v, 2e-10)
  expect_equal(exf$value[attr(exf, "implicit_rows")], exf$B)
})

test_that("pol.exfoliate flattens a thin polygon to its middle", {
  # the rectangle [0, 1] x [0, 1e-8]: Chebyshev radius 5e-9, below the threshold
  # 2 sqrt(eps) = 3e-8, and x2 >= 0 has a gap of 1e-8: x2 = 5e-9 is appended, and
  # -x2 >= -1e-8 is then constant and tight on it, up to the margin of the solver
  G <- rbind(c(1, 0), c(-1, 0), c(0, 1), c(0, -1)); H <- c(0, -1, 0, -1e-8)
  exf <- pol.exfoliate(G = G, H = H)
  expect_equal(exf$implicit, c(FALSE, FALSE, TRUE, TRUE))
  expect_identical(attr(exf, "implicit_rows"), 3L)
  expect_equal(exf$B, 5e-9, tolerance = 1e-6)
  expect_equal(exf$G, G[1:2, ])
})

test_that("pol.exfoliate moves one implicit equality at a time", {
  # x2 = 0, written x2 >= 0 and -x2 >= 0, 0 <= x1 <= 1 and x1 + M x2 >= 0.05: the segment
  # [0.05, 1] x {0}. Within R^2, the last row is almost along x2 = 0, and nearly tight on
  # the polytope; once x2 = 0 is in A, it is the bound x1 >= 0.05, far from tight.
  G <- rbind(c(0, 1), c(0, -1), c(1, 0), c(-1, 0), c(1, 1e8)); H <- c(0, 0, 0, -1, 0.05)
  exf <- pol.exfoliate(G = G, H = H)
  expect_equal(exf$implicit, c(TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(exf$redundant, c(FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_equal(exf$A, matrix(c(0, 1), 1))
  expect_equal(exf$B, 0)
  expect_equal(exf$G, G[4:5, ])
  # the segment [0.05, 1] is kept: on x2 = 0, the kept rows read -x1 >= -1, x1 >= 0.05
  # (GLPK, given the row of coefficient 1e8 with x2 = 0 as two inequalities, returns no
  # optimum, hence the check on x1 alone)
  G1 <- exf$G[, 1, drop = FALSE]
  expect_equal(.support(G1, exf$H, 1), 1)
  expect_equal(-.support(G1, exf$H, -1), 0.05)
})

test_that("pol.exfoliate refuses, in bounded time, a polytope too small for the tolerances", {
  # equilateral triangle of inradius 2.5e-8 (width 7.5e-8): no ball of radius 3e-8, and
  # no constraint within 6e-8 of an implicit equality
  G <- rbind(c(0, 1), c(-sqrt(3) / 2, -1 / 2), c(sqrt(3) / 2, -1 / 2)); H <- rep(-2.5e-8, 3)
  elapsed <- system.time(expect_error(pol.exfoliate(G = G, H = H), "Chebyshev radius"))
  expect_lt(elapsed[["elapsed"]], 5)
  expect_false(any(pol.exfoliate(G = G, H = 1e6 * H)$implicit))     # rescaled
})

test_that(".pol_implicit returns the affine space and the rows left to test", {
  G <- rbind(c(-1, 0), c(1, 0), c(0, 1), c(0, -1)); H <- c(-1, -1, 0, 0)
  imp <- .pol_implicit(NULL, NULL, G, H)
  expect_equal(imp$rows, 3L)
  expect_equal(imp$live, c(TRUE, TRUE, FALSE, FALSE))
  expect_equal(imp$folds, 1L)
  expect_equal(ncol(imp$aff$Z), 1L)
  expect_equal(abs(as.numeric(imp$aff$Z)), c(1, 0))   # the line x2 = 0
  expect_equal(imp$aff$x0[2], 0)
  # a full-dimensional polytope: nothing moved, x0 at the Chebyshev center
  sq <- .square()
  imp <- .pol_implicit(NULL, NULL, sq$G, sq$H)
  expect_identical(imp$rows, integer(0))
  expect_null(imp$A)
  expect_equal(imp$aff$x0, c(0, 0), tolerance = 1e-12)
})
