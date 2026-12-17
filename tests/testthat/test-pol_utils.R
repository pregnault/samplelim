# Unit tests of the internal utilities of the pre-processing (R/pol_utils.R).

# .pol_check ----

test_that(".pol_check turns its inputs into a matrix and a vector", {
  G <- data.frame(a = c(1, 0), b = c(0, 1))
  chk <- .pol_check(G, matrix(c(0, 0), ncol = 1))
  expect_true(is.matrix(chk$G))
  expect_equal(dim(chk$G), c(2L, 2L))
  expect_identical(chk$H, c(0, 0))
  # a single row given as a vector is one constraint, not one column
  chk <- .pol_check(c(1, 2, 3), 1)
  expect_equal(dim(chk$G), c(1L, 3L))
})

test_that(".pol_check refuses malformed or empty descriptions", {
  expect_error(.pol_check(NULL, 1), "0 dimensions")
  expect_error(.pol_check(diag(2), c(0, 0, 0)), "incompatible dimensions")
  expect_error(.pol_check(diag(2), c(0, Inf)), "finite")
  expect_error(.pol_check(rbind(c(1, NA), c(0, 1)), c(0, 0)), "finite")
  # a zero row reads 0 >= H: harmless with H <= 0, an empty polytope with H > 0
  expect_silent(.pol_check(rbind(c(1, 0), c(0, 0)), c(0, -1)))
  expect_error(.pol_check(rbind(c(1, 0), c(0, 0)), c(0, 1)), "empty")
})

# .pol_check_eq ----

test_that(".pol_check_eq accepts no equality constraint", {
  G <- diag(3)
  expect_identical(.pol_check_eq(NULL, NULL, G), list(A = NULL, B = NULL))
  expect_identical(.pol_check_eq(matrix(0, 0, 3), numeric(0), G), list(A = NULL, B = NULL))
})

test_that(".pol_check_eq checks the dimensions against G", {
  G <- diag(3)
  eq <- .pol_check_eq(c(1, 1, 1), 1, G)
  expect_equal(dim(eq$A), c(1L, 3L))
  expect_identical(eq$B, 1)
  expect_error(.pol_check_eq(c(1, 1), 1, G), "incompatible dimensions")
  expect_error(.pol_check_eq(rbind(c(1, 1, 1), c(1, 0, 0)), 1, G), "incompatible dimensions")
  expect_error(.pol_check_eq(c(1, 1, NaN), 1, G), "finite")
})

# .pol_affine ----

test_that(".pol_affine without equality is R^n itself", {
  aff <- .pol_affine(NULL, NULL, 3)
  expect_identical(aff$x0, numeric(3))
  expect_equal(aff$Z, diag(3))
})

test_that(".pol_affine gives the least-norm point and an orthonormal kernel basis", {
  # x1 + x2 + x3 = 3: least-norm point (1, 1, 1), kernel of dimension 2
  A <- matrix(1, 1, 3); B <- 3
  aff <- .pol_affine(A, B, 3)
  expect_equal(aff$x0, c(1, 1, 1))
  expect_equal(dim(aff$Z), c(3L, 2L))
  expect_equal(crossprod(aff$Z), diag(2))          # orthonormal columns
  expect_equal(max(abs(A %*% aff$Z)), 0)           # in the kernel of A
  # any x0 + Z z solves Ax = B
  z <- c(0.3, -1.7)
  expect_equal(as.numeric(A %*% (aff$x0 + aff$Z %*% z)), B)
})

test_that(".pol_affine accepts dependent equalities and refuses incompatible ones", {
  # the same equality twice, the second scaled: still a plane of R^3
  A <- rbind(c(1, 1, 0), c(2, 2, 0)); B <- c(1, 2)
  aff <- .pol_affine(A, B, 3)
  expect_equal(ncol(aff$Z), 2L)
  expect_equal(as.numeric(A %*% aff$x0), B)
  # x1 + x2 = 1 and x1 + x2 = 2: no solution
  expect_error(.pol_affine(A, c(1, 3), 3), "no solution")
  # full column rank: a single point, Z without column
  aff <- .pol_affine(diag(2), c(1, 2), 2)
  expect_equal(aff$x0, c(1, 2))
  expect_equal(ncol(aff$Z), 0L)
})

test_that(".pol_affine gives a point of {Ax = B} whatever the scales of the rows", {
  # x1 = 1 and x2 = 1/2, with coefficients 1e-4 and 1e4: ginv() would drop the first
  # row (x0 = (0, 1/2, 0)) and the residual 1e-4 then wrongly refused the system
  A <- rbind(c(1e-4, 0, 0), c(0, 1e4, 0)); B <- c(1e-4, 0.5e4)
  aff <- .pol_affine(A, B, 3)
  expect_equal(aff$x0, c(1, 0.5, 0))
  expect_equal(abs(as.numeric(aff$Z)), c(0, 0, 1))
  # the same rows with a contradicting third one are still refused
  expect_error(.pol_affine(rbind(A, c(1, 0, 0)), c(B, 2), 3), "no solution")
})

test_that(".pol_affine reads an all-zero A as R^n, or as no solution", {
  # "0 = 0" constrains nothing: R^3, not a line (MASS::Null would give one column)
  aff <- .pol_affine(rbind(c(0, 0, 0)), 0, 3)
  expect_equal(aff$x0, numeric(3))
  expect_equal(dim(aff$Z), c(3L, 3L))
  expect_equal(crossprod(aff$Z), diag(3))
  aff <- .pol_affine(matrix(0, 2, 2), c(0, 0), 2)
  expect_equal(dim(aff$Z), c(2L, 2L))
  # "0 = 1" has no solution
  expect_error(.pol_affine(rbind(c(0, 0, 0)), 1, 3), "no solution")
  # a zero row next to a genuine equality is simply ignored: still a plane of R^3
  aff <- .pol_affine(rbind(c(1, 1, 1), c(0, 0, 0)), c(3, 0), 3)
  expect_equal(aff$x0, c(1, 1, 1))
  expect_equal(ncol(aff$Z), 2L)
  expect_equal(max(abs(c(1, 1, 1) %*% aff$Z)), 0)
})

# .pol_lp ----

test_that(".pol_lp reads the status of GLPK", {
  # the unit square 0 <= x <= 1, as Mx >= rhs
  M <- rbind(diag(2), -diag(2)); rhs <- c(0, 0, -1, -1)
  lp <- .pol_lp(c(1, 1), M, rhs)
  expect_identical(lp$status, "optimal")
  expect_equal(lp$optimum, 0)
  expect_equal(lp$solution, c(0, 0))
  expect_length(lp$dual, nrow(M))
  lp <- .pol_lp(c(1, 1), M, rhs, max = TRUE)
  expect_identical(lp$status, "optimal")
  expect_equal(lp$optimum, 2)
  # x >= 0 only: the maximum of x1 is unbounded (optimum 0 by GLPK, not to be used)
  lp <- .pol_lp(c(1, 0), diag(2), c(0, 0), max = TRUE)
  expect_identical(lp$status, "unbounded")
  # x1 >= 1 and x1 <= 0: empty
  lp <- .pol_lp(c(1, 0), rbind(c(1, 0), c(-1, 0)), c(1, 0))
  expect_identical(lp$status, "infeasible")
})

test_that(".pol_lp keeps the variables beyond `free` nonnegative", {
  # min x2 subject to x1 + x2 >= -5, x1 free: with x2 free, unbounded (x1 grows);
  # with x2 >= 0, the minimum is 0
  M <- rbind(c(1, 1)); rhs <- -5
  expect_identical(.pol_lp(c(0, 1), M, rhs)$status, "unbounded")
  lp <- .pol_lp(c(0, 1), M, rhs, free = 1)
  expect_identical(lp$status, "optimal")
  expect_equal(lp$optimum, 0)
})

test_that(".pol_lp gives the dual values of the constraints", {
  # min x1 subject to x1 >= 2 and x1 >= 1: only the first constraint is tight
  lp <- .pol_lp(1, rbind(1, 1), c(2, 1))
  expect_equal(lp$optimum, 2)
  expect_equal(lp$dual, c(1, 0))
})

test_that("the time limit of the linear programs is 10 s", {
  expect_identical(.pol_tm_limit, 10000L)
})
