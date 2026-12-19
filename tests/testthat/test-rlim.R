# Tests on the behaviour of rlim ----

#### Using rlim() for sampling LIM ####

# A function to check if points are within range
is_within_range <- function(point, ranges) {
  all(ranges[, 1] <= point & point <= ranges[, 2])
}


test_that("rlim() works as expected for LIM object", {
  # lim is mandatory
  expect_error(rlim())
  # Create a LIM object from a Declaration File
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  BOWF <- df2lim(DF)
  nsamp <- 20
  burn <- 0
  thin <- 1
  samp <- rlim(lim = BOWF, nsamp = nsamp, burn = burn, thin = thin,
               seed = 456)
  # Check dimensions of sample are correct
  expect_equal(dim(samp), c(nsamp,ncol(BOWF$A)))
  
  # Check type is correct
  expect_type(samp, "double")
  
  # Check if every point lies within the polytope i.e satistifies both equalities and inequalities
  
  ## Check if every point satisfies all the equalities
  eq_lin_combs <- BOWF$A %*% t(samp)
  apply(eq_lin_combs, 2, function(col) {
    expect_equal(col, BOWF$B)
  })
  
  ## Check if every point satisfies all the inequalities
  ineq_lin_combs <- BOWF$G %*% t(samp)
  apply(ineq_lin_combs, 2, function(col) {
    expect_true(all(col >= BOWF$H))
  })
  
  # Check if every points are within the ranges
  ranges <- lim.ranges(BOWF)
  result <- apply(samp, 1, is_within_range, ranges=ranges)
  expect_true(all(result))
  
  # Check if seed work as expected
  # same seed returns the same values 
  samp2 <- rlim(lim = BOWF, nsamp = nsamp, burn = burn, thin = thin,
             seed = 456)
  expect_equal(samp2,samp)
  #different seed returns a different value
  samp3 <- rlim(lim = BOWF, nsamp = nsamp, burn = burn, thin = thin,
              seed = 123)
  expect_true(any(samp3 != samp))

  # Check if all type of walk work
  # Billard Walk
  samp_BiW <- rlim(lim = BOWF, type = "BiW", nsamp = nsamp, seed = 123)
  expect_equal(dim(samp_BiW), c(nsamp,ncol(BOWF$A)))
  expect_type(samp_BiW, "double")
  
  # Mirror Walk
  samp_MiW <- rlim(lim = BOWF, type = "MiW", nsamp = nsamp, seed = 123)
  expect_equal(dim(samp_MiW), c(nsamp,ncol(BOWF$A)))
  expect_type(samp_MiW, "double")
  
  # Nothing specified (expect to be equal to Mirror Walk)
  samp_None <- rlim(lim = BOWF, nsamp = nsamp, seed = 123)
  expect_equal(samp_None, samp_MiW)

  # Non-existing walk
  expect_error(rlim(lim = BOWF, type = "This_walk_type_does_not_exist", nsamp = nsamp, seed = 123), "walk type")
  
  
  #Test that thinning works
  no_thin <- rlim(lim = BOWF, nsamp = nsamp, thin=1, seed = 123)
  with_thin <-  rlim(lim = BOWF, nsamp = nsamp, thin = 2, seed = 123)
    
  keeped_rows <- seq(2,dim(no_thin)[1]/2,2)
  expect_equal(with_thin[1:length(keeped_rows),],no_thin[keeped_rows,])
  
})


test_that("rlim() works as expected for Hpol object", {

  A <- matrix(c(-1,0,0,-1,1,1), ncol=2, nrow=3, byrow=TRUE)
  b <- c(0,0,1)
  P <- Hpolytope(A = A, b = b)
  nsamp <- 20
  burn <- 0
  thin <- 1
  
  #if there is Hpolytope object, lim must be NULL and an error is expected
  expect_error(rlim(Hpol = P, nsamp = nsamp, burn = burn, thin = thin, seed = 456))
  
  #if there is Hpolytope object and lim is set to NULL an warning must appear
  expect_warning(samp <- rlim(lim = NULL, Hpol = P, nsamp = nsamp, burn = burn, thin = thin, 
                              seed = 456))

  # Check dimensions of sample are correct
  expect_equal(dim(samp), c(nsamp,ncol(P@A)))
  
  # Check type is correct
  expect_type(samp, "double")
  
  # Check if seed work as expected
  # same seed returns the same values 
  expect_warning(samp2 <- rlim(lim = NULL, Hpol = P, nsamp = nsamp, burn = burn, thin = thin, 
                              seed = 456))
  expect_equal(samp2,samp)
  #different seed returns a different value
  expect_warning(samp3 <- rlim(lim = NULL, Hpol = P, nsamp = nsamp, burn = burn, thin = thin, 
                               seed = 123))
  expect_true(any(samp3 != samp))
  
  
  
})














test_that("rlim() stays in the polytope where volesti's lp_solve fails", {
  # BOWF-short with face 35 turned into an equality: lp_solve fails on the inner ball
  # of the reduced polytope, whose Chebyshev center lim.redpol() puts at the origin
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  BOWF <- df2lim(DF)
  BOWF$A <- rbind(BOWF$A, BOWF$G[35, ]); BOWF$B <- c(BOWF$B, BOWF$H[35])
  for (type in c("BiW", "MiW")) {
    samp <- rlim(BOWF, nsamp = 100, seed = 1, type = type)
    expect_lt(max(abs(BOWF$A %*% t(samp) - BOWF$B)), 1e-8)
    expect_gt(min(BOWF$G %*% t(samp) - BOWF$H), -1e-8)
  }
})

# Tests on the pre-processing steps of rlim ----

# Largest violation of the equalities, smallest margin of the inequalities
.viol <- function(lim, x) c(if (length(lim$A)) max(abs(lim$A %*% t(x) - lim$B)) else 0,
                            min(lim$G %*% t(x) - lim$H))

test_that("rlim() samples the polytope with any combination of steps", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  BOWF <- df2lim(DF)
  square <- list(G = rbind(diag(2), -diag(2), c(1, 1)), H = c(0, 0, -1, -1, -1))
  # x1 + x2 >= 1 and x3 + x4 >= 1 force x1 + x2 = 1: found without exfoliation too
  hidden <- list(A = matrix(1, 1, 4), B = 2,
                 G = rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4)),
                 H = c(1, 1, rep(0, 4), rep(-1, 4)))
  for (type in c("BiW", "MiW")) for (e in c(TRUE, FALSE)) for (o in c(TRUE, FALSE)) {
    v <- .viol(BOWF, rlim(BOWF, nsamp = 100, seed = 1, type = type, exfoliate = e, round = o))
    expect_lt(v[1], 1e-8)
    expect_gt(v[2], -1e-8)
    expect_error(rlim(BOWF, nsamp = 10, type = type, exfoliate = e, reduce = FALSE, round = o),
                 "reduce = TRUE")
    x <- rlim(hidden, nsamp = 100, seed = 1, type = type, exfoliate = e, round = o)
    expect_lt(max(abs(x[, 1] + x[, 2] - 1)), 1e-8)
    expect_gt(.viol(hidden, x)[2], -1e-8)
    # without equalities, the reduction has nothing to do
    for (r in c(TRUE, FALSE)) {
      x <- rlim(square, nsamp = 100, seed = 1, type = type, exfoliate = e, reduce = r, round = o)
      expect_gt(.viol(square, x)[2], -1e-8)
    }
  }
})

test_that("the steps can be applied by hand in any order before rlim()", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  hidden <- list(A = matrix(1, 1, 4), B = 2,
                 G = rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4)),
                 H = c(1, 1, rep(0, 4), rep(-1, 4)))
  E <- lim.exfoliate; R <- lim.redpol; O <- lim.round
  for (lim in list(df2lim(DF), hidden)) {
    status <- E(lim)$status
    for (pre in list(O(R(E(lim))), O(E(R(lim))), E(O(R(lim))))) {
      expect_identical(pre$status, status)
      for (type in c("BiW", "MiW")) {
        y <- rlim(pre, nsamp = 100, seed = 1, type = type,
                  exfoliate = FALSE, reduce = FALSE, round = FALSE)
        v <- .viol(lim, red2full(y, pre$x0, pre$Z))
        expect_lt(v[1], 1e-8)
        expect_gt(v[2], -1e-8)
      }
    }
  }
  # the default of rlim() is exfoliate, reduce, round
  BOWF <- df2lim(DF)
  pre <- O(R(E(BOWF), test = FALSE))
  for (type in c("BiW", "MiW")) {
    y <- rlim(pre, nsamp = 100, seed = 1, type = type,
              exfoliate = FALSE, reduce = FALSE, round = FALSE)
    expect_equal(unname(rlim(BOWF, nsamp = 100, seed = 1, type = type)),
                 unname(red2full(y, pre$x0, pre$Z)))
  }
  pre <- O(R(BOWF))
  y <- rlim(pre, nsamp = 100, seed = 1, exfoliate = FALSE, reduce = FALSE, round = FALSE)
  expect_equal(unname(rlim(BOWF, nsamp = 100, seed = 1, exfoliate = FALSE)),
               unname(red2full(y, pre$x0, pre$Z)))
})

test_that("starting_point is given in the coordinates of the unknowns", {
  lim <- list(A = matrix(1, 1, 3), B = 1, G = diag(3), H = rep(0, 3))
  p <- c(0.2, 0.3, 0.5)
  for (o in c(TRUE, FALSE)) {
    # a tiny jump: the first point stays next to the starting point
    x <- rlim(lim, nsamp = 1, seed = 1, jmp = rep(1e-9, 2), starting_point = p, round = o)
    expect_equal(as.numeric(x), p, tolerance = 1e-6)
  }
  start <- function(p) rlim(lim, nsamp = 1, starting_point = p)
  expect_error(start(0.2), "one finite coordinate per unknown")
  expect_error(start(c(0.2, 0.3, NA)), "one finite coordinate per unknown")
  expect_error(start(c(3, 3, 3)), "equality constraints")
  expect_error(start(c(1, 0, 0)), "strictly inside")
  expect_error(start(c(2, -0.5, -0.5)), "strictly inside")
})

test_that("the billiard walk moves from a given starting point", {
  square <- list(G = rbind(diag(2), -diag(2)), H = c(0, 0, -1, -1))
  simplex <- list(A = matrix(1, 1, 2), B = 1, G = diag(2), H = c(0, 0))
  for (lim in list(square, simplex)) for (o in c(TRUE, FALSE)) {
    x <- rlim(lim, nsamp = 500, seed = 1, type = "BiW", round = o, starting_point = c(0.3, 0.7))
    expect_gt(min(apply(x, 2, sd)), 0.2)
  }
  # the step length is 4 sqrt(d) r: the square [-1, 3]^2 has a radius r = 2, although the
  # walk starts at the origin, at a distance 1 from its sides
  square$H <- c(-1, -1, -3, -3)
  f <- function(...) rlim(square, nsamp = 20, seed = 1, type = "BiW", round = FALSE, ...)
  expect_equal(f(), f(jmp = 8 * sqrt(2)), tolerance = 1e-8)
  P <- Hpolytope(A = -square$G, b = -square$H)
  x <- suppressWarnings(rlim(NULL, Hpol = P, nsamp = 500, seed = 1, type = "BiW",
                             starting_point = c(0.3, 0.7)))
  expect_gt(min(apply(x, 2, sd)), 0.2)
})

test_that("a flat polytope, or a default jump with an infinite range, is not badly sampled", {
  # the segment x1 = x2 of the unit square, written with two inequalities
  flat <- list(G = rbind(c(1, -1), c(-1, 1), diag(2), -diag(2)), H = c(0, 0, 0, 0, -1, -1))
  strip <- list(G = rbind(c(1, 0), c(-1, 0)), H = c(0, -1))
  for (type in c("BiW", "MiW")) for (e in c(TRUE, FALSE)) for (o in c(TRUE, FALSE)) {
    expect_error(rlim(flat, nsamp = 10, type = type, exfoliate = e, reduce = FALSE, round = o),
                 "reduce = TRUE|lim.exfoliate")
    # reduced without exfoliation too, although it declares no equality
    x <- rlim(flat, nsamp = 100, seed = 1, type = type, exfoliate = e, round = o)
    expect_lt(max(abs(x[, 1] - x[, 2])), 1e-8)
    expect_gt(sd(x[, 1]), 0.1)
  }
  expect_error(suppressWarnings(rlim(strip, nsamp = 10, round = FALSE)), "No default jump")
})

test_that("exfoliate, reduce and round are TRUE or FALSE", {
  square <- list(G = rbind(diag(2), -diag(2)), H = rep(-1, 4))
  for (step in c("exfoliate", "reduce", "round")) for (value in list(2, "no", NA, c(TRUE, FALSE), NULL))
    expect_error(do.call(rlim, c(list(square, nsamp = 1), stats::setNames(list(value), step))),
                 "must be TRUE or FALSE")
})

test_that("a starting point is accepted on an elongated polytope", {
  # x1 + x2 + x3 = 1e6, 0 <= x1 <= 1
  lim <- list(A = matrix(1, 1, 3), B = 1e6, G = rbind(diag(3), c(-1, 0, 0)), H = c(0, 0, 0, -1))
  p <- c(0.5, 4e5, 6e5 - 0.5)
  x <- rlim(lim, nsamp = 1, seed = 1, starting_point = p, jmp = c(1e-9, 1e-9))
  expect_lt(max(abs(x - p)), 0.01)
})
