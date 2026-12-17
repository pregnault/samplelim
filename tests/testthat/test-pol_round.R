# Tests on the behaviour of the pol.round function ----

# A 40:1 rectangle rotated by 0.6 rad, as Gx >= H.
.sliver <- function(theta = 0.6) {
  R <- matrix(c(cos(theta), -sin(theta), sin(theta), cos(theta)), 2)
  list(G = rbind(c(-1, 0), c(0, -1), c(1, 0), c(0, 1)) %*% t(R), H = c(-40, -1, -40, -1))
}

.anisotropy <- function(G, H) { r <- pol.ranges(G = G, H = H)[, 3]; max(r) / min(r) }

test_that("pol.round maps the Dikin ellipsoid onto the unit ball", {
  sl <- .sliver()
  # before: the Dikin ellipsoid at the analytic center has semi-axes in ratio 40
  d <- as.numeric(sl$G %*% pol.center(G = sl$G, H = sl$H)) - sl$H
  ev <- eigen(crossprod(sl$G, sl$G / d^2))$values
  expect_equal(sqrt(max(ev) / min(ev)), 40, tolerance = 1e-6)
  # after: the Hessian of the log-barrier at the origin is the identity
  rnd <- pol.round(sl$G, sl$H)
  expect_equal(crossprod(rnd$G, rnd$G / rnd$H^2), diag(2), tolerance = 1e-8)
})

test_that("pol.round maps the rounded polytope onto the original one", {
  sl <- .sliver()
  rnd <- pol.round(sl$G, sl$H)
  set.seed(1)
  Y <- matrix(runif(2000, -1, 1), ncol = 2)
  inside <- apply(rnd$G %*% t(Y) >= rnd$H, 2, all)
  X <- red2full(Y, rnd$x0, rnd$Z)
  expect_identical(apply(sl$G %*% t(X) >= sl$H - 1e-9, 2, all), inside)
  expect_lt(max(abs(full2red(X, rnd$x0, rnd$Z) - Y)), 1e-9)
})

test_that("pol.round collapses the anisotropy of BOWF-short", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  exf <- lim.redpol(lim.exfoliate(df2lim(DF)))
  rnd <- pol.round(exf$G, exf$H)
  expect_gt(.anisotropy(exf$G, exf$H), 100)
  expect_lt(.anisotropy(rnd$G, rnd$H), 6)
})

test_that("pol.round ignores a zero row, which always holds", {
  sl <- .sliver()
  rnd <- pol.round(rbind(sl$G, c(0, 0)), c(sl$H, -1))
  expect_equal(rnd$Z, pol.round(sl$G, sl$H)$Z, tolerance = 1e-8)
})

test_that("pol.round rejects malformed input", {
  sl <- .sliver()
  expect_error(pol.round(sl$G, sl$H[-1]), "incompatible")
  expect_error(pol.round(NULL, sl$H), "0 dimensions")
})

# Tests on the behaviour of the lim.round function ----

.bowf <- function() {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  df2lim(DF)
}

test_that("lim.round composes the rounding with the reduction", {
  BOWF <- .bowf()
  red <- lim.redpol(lim.exfoliate(BOWF))
  rnd <- lim.round(red)
  # the origin of the rounded polytope is the analytic center, mapped onto the unknowns
  x <- as.numeric(red2full(t(numeric(ncol(rnd$Z))), rnd$x0, rnd$Z))
  expect_lt(max(abs(BOWF$A %*% x - BOWF$B)), 1e-8)
  expect_gt(min(BOWF$G %*% x - BOWF$H), 0)
  # x0 and Z are those of the reduction composed with those of pol.round()
  p <- pol.round(red$G, red$H)
  expect_equal(rnd$x0, as.numeric(red$x0 + red$Z %*% p$x0), tolerance = 1e-10)
  expect_equal(rnd$Z, red$Z %*% p$Z, tolerance = 1e-10)
  expect_equal(rnd$G, p$G)
  expect_equal(rnd$H, p$H)
})

test_that("red2full maps the rounded BOWF-short into the original polytope", {
  BOWF <- .bowf()
  rnd <- lim.round(lim.redpol(lim.exfoliate(BOWF)))
  # points of the rounded polytope: the unit ball (Dikin ellipsoid) lies inside it
  set.seed(2)
  d <- ncol(rnd$Z)
  U <- matrix(rnorm(200 * d), ncol = d)
  Y <- U / sqrt(rowSums(U^2)) * runif(200)^(1 / d)
  expect_true(all(rnd$G %*% t(Y) >= rnd$H))
  # mapped back, they satisfy every declared constraint, the equalities included,
  # redundant inequalities removed by the exfoliation included
  X <- red2full(Y, rnd$x0, rnd$Z)
  expect_lt(max(abs(BOWF$A %*% t(X) - BOWF$B)), 1e-8)
  expect_gt(min(BOWF$G %*% t(X) - BOWF$H), -1e-8)
})

test_that("lim.round works on an object with neither x0 nor Z", {
  # a raw object without equalities, never reduced: it is in the coordinates of the
  # unknowns, and its x0 and Z are those of pol.round()
  sl <- .sliver()
  L <- list(G = sl$G, H = sl$H, names = "kept as is")
  rnd <- lim.round(L)
  p <- pol.round(sl$G, sl$H)
  expect_equal(rnd$x0, p$x0)
  expect_equal(rnd$Z, p$Z)
  expect_identical(rnd$names, "kept as is")
  set.seed(3)
  Y <- matrix(runif(2000, -1, 1), ncol = 2)
  inside <- apply(rnd$G %*% t(Y) >= rnd$H, 2, all)
  X <- red2full(Y, rnd$x0, rnd$Z)
  expect_identical(apply(sl$G %*% t(X) >= sl$H - 1e-9, 2, all), inside)
  # the record is created, with the step "round" and no constraint removed
  tr <- lim.trace(rnd)
  expect_identical(tr$steps, "round")
  expect_identical(tr$G$status, rep("kept", 4))
  expect_identical(tr$G$row, 1:4)
  expect_identical(nrow(tr$A), 0L)
})

test_that("lim.round twice changes almost nothing but the list of steps", {
  # the second rounding starts from a polytope whose Dikin ellipsoid at the analytic
  # center (the origin) is already the unit ball: its Z is the identity
  rnd <- lim.round(lim.redpol(lim.exfoliate(.bowf())))
  rnd2 <- lim.round(rnd)
  expect_identical(lim.trace(rnd2)$steps, c("exfoliate", "reduce", "round", "round"))
  # in the rounded coordinates, the second change of coordinates is close to x = y
  # (the analytic center is only known up to the tolerance of the Newton iterations)
  p <- pol.round(rnd$G, rnd$H)
  expect_lt(max(abs(p$Z - diag(ncol(p$Z)))), 1e-6)
  expect_lt(max(abs(p$x0)), 1e-6)
  # composed with the previous one, it changes the unknowns by little, relatively
  expect_lt(max(abs(rnd2$x0 - rnd$x0)) / max(abs(rnd$x0)), 1e-6)
  expect_identical(lim.trace(rnd2)$G, lim.trace(rnd)$G)
})

test_that("the exfoliation gives the same record before and after the rounding", {
  # The rounding removes no constraint and keeps the order of the rows: exfoliating a
  # reduced BOWF-short before or after it must settle every constraint the same way.
  red <- lim.redpol(.bowf())
  a <- lim.round(lim.exfoliate(red))
  b <- lim.exfoliate(lim.round(red))
  ta <- lim.trace(a); tb <- lim.trace(b)
  expect_identical(ta$steps, c("reduce", "exfoliate", "round"))
  expect_identical(tb$steps, c("reduce", "round", "exfoliate"))
  expect_identical(ta$G[c("status", "step", "row")], tb$G[c("status", "step", "row")])
  expect_identical(ta$A, tb$A)
  expect_identical(sum(ta$G$status == "redundant"), 28L)
  # and the same as the default order, exfoliate, reduce, round
  tc <- lim.trace(lim.round(lim.redpol(lim.exfoliate(.bowf()))))
  expect_identical(tc$G$status, ta$G$status)
  expect_identical(tc$G$row, ta$G$row)
})

test_that("lim.round refuses equalities, a malformed object or a record modified by hand", {
  BOWF <- .bowf()
  expect_error(lim.round(BOWF), "apply lim.redpol\\(\\) first")
  # an exfoliated object keeps its declared equalities
  expect_error(lim.round(lim.exfoliate(BOWF)), "apply lim.redpol\\(\\) first")
  expect_error(lim.round(list(G = .sliver()$G)), "components G and H")
  red <- lim.redpol(BOWF)
  red$G <- red$G[-1, ]; red$H <- red$H[-1]
  expect_error(lim.round(red), "does not match")
})

test_that("lim.round reads a missing x0 with the length of the unknowns", {
  # The unit square in y, embedded in R^3 by x = Z y with a non-square Z (3 x 2) and no
  # x0: the missing x0 is the zero vector of R^3, not of R^2, and no recycling warning
  # may appear. The analytic center of the square is (1/2, 1/2), hence x0 = Z (1/2, 1/2).
  G <- rbind(diag(2), -diag(2)); H <- c(0, 0, -1, -1)
  Z <- rbind(diag(2), c(1, 1))
  rnd <- expect_no_warning(lim.round(list(G = G, H = H, Z = Z)))
  expect_equal(rnd$x0, c(0.5, 0.5, 1), tolerance = 1e-8)
  expect_equal(dim(rnd$Z), c(3L, 2L))
  # an x0 that does not have one entry per row of Z is refused, not recycled
  expect_error(lim.round(list(G = G, H = H, Z = Z, x0 = c(1, 2))),
               "one entry per row of lim\\$Z")
})
