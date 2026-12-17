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
  expect_identical(full$A, BOWF$A)
  # without the equalities, the programs miss some of them
  expect_lt(sum(pol.exfoliate(G = BOWF$G, H = BOWF$H)$redundant), 28)
})
