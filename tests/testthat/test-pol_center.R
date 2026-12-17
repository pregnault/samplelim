# Tests on the behaviour of the pol.center function ----

# The square [-1, 1]^2, as Gx >= H.
.square <- function() list(G = rbind(c(-1, 0), c(0, -1), c(1, 0), c(0, 1)),
                           H = c(-1, -1, -1, -1))

# The same square in the plane x3 = 1/2 of R^3, with 0 <= x3 <= 1: these two bounds are
# constant on {Ax = B}, and must be ignored.
.square3 <- function() list(A = matrix(c(0, 0, 1), 1), B = 0.5,
                            G = rbind(cbind(.square()$G, 0), c(0, 0, 1), c(0, 0, -1)),
                            H = c(.square()$H, 0, -1))

# Norm of the gradient of the log-barrier, which vanishes at the analytic center.
.grad <- function(G, H, x) sqrt(sum(crossprod(G, 1 / (as.numeric(G %*% x) - H))^2))

test_that("pol.center finds the centers of the square", {
  sq <- .square()
  ch <- pol.center(G = sq$G, H = sq$H, type = "chebyshev")
  expect_equal(ch$center, c(0, 0), tolerance = 1e-8)
  expect_equal(ch$radius, 1, tolerance = 1e-8)
  expect_equal(pol.center(G = sq$G, H = sq$H, x0 = c(0.4, -0.3)), c(0, 0), tolerance = 1e-6)
})

test_that("pol.center returns the same analytic center from any starting point", {
  set.seed(3)
  G <- matrix(rnorm(40 * 5), ncol = 5); G <- G / sqrt(rowSums(G^2)); H <- rep(-1, 40)
  c1 <- pol.center(G = G, H = H)
  c2 <- pol.center(G = G, H = H, x0 = c1 / 10)
  expect_lt(.grad(G, H, c1), 1e-6)
  expect_lt(max(abs(c1 - c2)), 1e-6)
  # and the same after scaling the rows
  expect_lt(max(abs(c1 - pol.center(G = G * (1:40), H = H * (1:40)))), 1e-6)
})

test_that("pol.center returns an analytic center that a redundant constraint moves", {
  sq <- .square()
  G2 <- rbind(sq$G, sq$G[1, ]); H2 <- c(sq$H, sq$H[1])   # same polytope
  expect_gt(max(abs(pol.center(G = G2, H = H2))), 1e-3)
})

test_that("pol.center ignores a zero row, which always holds", {
  sq <- .square()
  G <- rbind(sq$G, c(0, 0)); H <- c(sq$H, -1)
  expect_equal(pol.center(G = G, H = H, type = "chebyshev")$radius, 1, tolerance = 1e-8)
  expect_equal(pol.center(G = G, H = H), c(0, 0), tolerance = 1e-6)
})

test_that("pol.center finds the centers within the affine space {Ax = B}", {
  sq <- .square3()
  ch <- pol.center(A = sq$A, B = sq$B, G = sq$G, H = sq$H, type = "chebyshev")
  expect_equal(ch$center, c(0, 0, 0.5), tolerance = 1e-8)
  expect_equal(ch$radius, 1, tolerance = 1e-8)
  expect_equal(pol.center(A = sq$A, B = sq$B, G = sq$G, H = sq$H), c(0, 0, 0.5),
               tolerance = 1e-6)
})

test_that("pol.center rejects a bad starting point", {
  sq <- .square()
  expect_error(pol.center(G = sq$G, H = sq$H, x0 = c(1, 0)), "strictly interior")
  sq <- .square3()
  expect_error(pol.center(A = sq$A, B = sq$B, G = sq$G, H = sq$H, x0 = c(0, 0, 0.6)),
               "Ax = B")
})

test_that("pol.center refuses a polytope without interior point", {
  # x1 + x2 + x3 + x4 = 2, x1 + x2 >= 1, x3 + x4 >= 1, 0 <= x <= 1 force x1 + x2 = 1
  G <- rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4))
  H <- c(1, 1, rep(0, 4), rep(-1, 4))
  expect_error(pol.center(A = matrix(1, 1, 4), B = 2, G = G, H = H, type = "chebyshev"),
               "No interior point")
})

test_that("pol.center finds an interior point once the implicit equalities are in A", {
  # x1 + x2 + x3 + x4 = 2, x1 + x2 >= 1, x3 + x4 >= 1, 0 <= x <= 1 force x1 + x2 = 1
  A <- matrix(1, 1, 4); B <- 2
  G <- rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4))
  H <- c(1, 1, rep(0, 4), rep(-1, 4))
  expect_error(pol.center(A = A, B = B, G = G, H = H, type = "chebyshev"),
               "lim.exfoliate\\(\\) or lim.redpol\\(\\)")
  # The implicit equality x1 + x2 = 1 added to A, as the exfoliation will do: the two
  # inequalities x1 + x2 >= 1 and x3 + x4 >= 1 are then constant on {Ax = B}, and what
  # remains is the product of the segments x1 + x2 = 1 and x3 + x4 = 1 of [0, 1]^2, each
  # of half-length sqrt(2)/2: the inscribed disc has radius sqrt(2)/2.
  A2 <- rbind(A, c(1, 1, 0, 0)); B2 <- c(B, 1)
  ch <- pol.center(A = A2, B = B2, G = G, H = H, type = "chebyshev")
  expect_equal(ch$radius, sqrt(2) / 2, tolerance = 1e-8)
  expect_lt(max(abs(A2 %*% ch$center - B2)), 1e-12)
  expect_gt(min((G %*% ch$center - H)[3:10]), 0)
  # pol.exfoliate() finds this equality itself, and appends it in the same form
  exf <- pol.exfoliate(A = A, B = B, G = G, H = H)
  expect_equal(exf$A, A2)
  expect_equal(exf$B, B2)
})

test_that("pol.center satisfies Ax = B on a row with coefficients of very different sizes", {
  # f2 = 0, 0 <= f1 <= 1 and f1 + 1e8 f2 >= 0.05: the segment [0.05, 1] x {0}. The
  # solver meets f2 = 0 to 4.5e-9 only, which the coefficient 1e8 turns into 0.45.
  A <- matrix(c(0, 1), 1); B <- 0
  G <- rbind(c(1, 0), c(-1, 0), c(1, 1e8)); H <- c(0, -1, 0.05)
  ch <- pol.center(A = A, B = B, G = G, H = H, type = "chebyshev")
  expect_lt(abs(ch$center[2]), 1e-15)
  expect_gt(ch$radius, 0.4)
  expect_gt(min(G %*% ch$center - H), 0.4)
  # Without f1 >= 0, implied on f2 = 0 (as the exfoliation leaves it), the segment is
  # bounded below by the ill-scaled row alone. The program is solved in the coordinates
  # of {Ax = B}, where that row is f1 >= 0.05: the center (0.525, 0), of radius 0.475.
  ch <- pol.center(A = A, B = B, G = G[-1, ], H = H[-1], type = "chebyshev")
  expect_equal(ch$center, c(0.525, 0), tolerance = 1e-12)
  expect_equal(ch$radius, 0.475, tolerance = 1e-12)
  expect_equal(pol.center(A = A, B = B, G = G[-1, ], H = H[-1]), c(0.525, 0),
               tolerance = 1e-8)
})

# Tests on the behaviour of the lim.center function ----

test_that("lim.center gives on the full polytope the centers of the reduced one", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  BOWF <- df2lim(DF)
  red <- lim.redpol(BOWF)
  # Chebyshev: same radius, at a point of {Ax = B}
  ch <- lim.center(BOWF, type = "chebyshev")
  expect_equal(ch$radius, lim.center(red, type = "chebyshev")$radius, tolerance = 1e-8)
  expect_lt(max(abs(BOWF$A %*% ch$center - BOWF$B)), 1e-8)
  # Analytic: the same point, the analytic center being affinely invariant
  an <- lim.center(BOWF)
  expect_lt(max(abs(BOWF$A %*% an - BOWF$B)), 1e-8)
  expect_equal(an, as.numeric(red2full(t(lim.center(red)), red$x0, red$Z)),
               tolerance = 1e-6)
  expect_error(lim.center(list(x0 = 1)), "components G and H")
})
