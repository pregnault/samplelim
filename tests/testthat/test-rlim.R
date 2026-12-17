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


#### Pre-processing in rlim(): exfoliate, reduce, round ####

# Every point of a sample, mapped back to the unknowns, must satisfy the constraints of
# the model as declared: equalities to 1e-8, inequalities (redundant ones included)
# up to 1e-8, whatever the steps applied.
expect_in_polytope <- function(x, lim, tol = 1e-8) {
  expect_true(all(is.finite(x)))
  if (length(lim$A) > 0L)
    expect_lt(max(abs(lim$A %*% t(x) - lim$B)), tol)
  expect_gt(min(lim$G %*% t(x) - lim$H), -tol)
}

# The eight combinations of the three arguments.
combinations <- expand.grid(exfoliate = c(TRUE, FALSE), reduce = c(TRUE, FALSE),
                            round = c(TRUE, FALSE))

test_that("rlim() samples BOWF-short with each combination of the steps", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  BOWF <- df2lim(DF)
  for (i in seq_len(nrow(combinations))) {
    a <- combinations[i, ]
    run <- function(type) rlim(BOWF, type = type, nsamp = 30, seed = 1,
                               exfoliate = a$exfoliate, reduce = a$reduce, round = a$round)
    if (a$reduce) {
      for (type in c("MiW", "BiW")) {
        x <- run(type)
        expect_equal(dim(x), c(30, ncol(BOWF$A)))
        expect_equal(colnames(x), BOWF$Unknowns)
        expect_in_polytope(x, BOWF)
      }
    } else {
      # BOWF-short has 6 declared equalities: the reduction cannot be skipped.
      expect_error(run("MiW"), "reduce = TRUE")
    }
  }
})

test_that("rlim() samples a polytope without equalities with each combination", {
  # The square [0, 1]^2, with x1 >= -1 (redundant) and x2 >= 0 declared twice: no
  # equality, so that every combination applies, reduce = FALSE included. The origin
  # is a vertex, not an interior point: without reduction nor rounding, volesti chooses
  # the starting point.
  sq <- list(G = rbind(diag(2), -diag(2), c(1, 0), c(0, 1)),
             H = c(0, 0, -1, -1, -1, 0))
  for (i in seq_len(nrow(combinations))) {
    a <- combinations[i, ]
    for (type in c("MiW", "BiW")) {
      x <- rlim(sq, type = type, nsamp = 50, seed = 2, exfoliate = a$exfoliate,
                reduce = a$reduce, round = a$round)
      expect_equal(dim(x), c(50, 2))
      expect_in_polytope(x, sq)
    }
  }
})

test_that("rlim() handles an equality hidden in the inequalities", {
  # x1 + x2 = 1 written as two inequalities, inside [0, 1]^2: a segment. The
  # exfoliation (or the reduction) finds the equality, and the sample lies on it.
  seg <- list(G = rbind(diag(2), -diag(2), c(1, 1), c(-1, -1)),
              H = c(0, 0, -1, -1, 1, -1))
  for (e in c(TRUE, FALSE)) for (r in c(TRUE, FALSE)) {
    x <- rlim(seg, nsamp = 50, seed = 3, exfoliate = e, round = r)
    expect_in_polytope(x, seg)
    expect_lt(max(abs(rowSums(x) - 1)), 1e-8)
  }
  # The exfoliation moves the hidden equality to A, which then needs the reduction.
  expect_error(rlim(seg, nsamp = 10, seed = 3, reduce = FALSE), "reduce = TRUE")
})

test_that("rlim() does not apply twice a step already applied by hand", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  BOWF <- df2lim(DF)
  # Default path, applied by hand: rlim() then applies no step, and gives the same
  # draws as from the raw object.
  pre <- lim.round(lim.redpol(lim.exfoliate(BOWF)))
  expect_equal(rlim(pre, nsamp = 30, seed = 4), rlim(BOWF, nsamp = 30, seed = 4))
  # Nor does it with every argument FALSE, since the object has no equality left.
  expect_equal(rlim(pre, nsamp = 30, seed = 4, exfoliate = FALSE, reduce = FALSE,
                    round = FALSE),
               rlim(BOWF, nsamp = 30, seed = 4))
})

test_that("rlim() accepts an object pre-processed by hand in another order", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  BOWF <- df2lim(DF)
  # Reduce, then exfoliate: the other order. rlim() only rounds it, by default.
  pre <- lim.exfoliate(lim.redpol(BOWF))
  expect_equal(lim.trace(pre)$steps, c("reduce", "exfoliate"))
  tr <- lim.trace(pre)
  expect_equal(sum(tr$G$status == "kept"), 44)
  expect_equal(sum(tr$G$status == "redundant"), 28)
  x <- rlim(pre, nsamp = 30, seed = 5)
  expect_equal(dim(x), c(30, ncol(BOWF$A)))
  expect_equal(colnames(x), BOWF$Unknowns)
  expect_in_polytope(x, BOWF)
  # The same as rounding it by hand first.
  expect_equal(x, rlim(lim.round(pre), nsamp = 30, seed = 5))
  # Without rounding: the reduced, then exfoliated polytope as it is, with BiW too.
  x <- rlim(pre, type = "BiW", nsamp = 30, seed = 5, round = FALSE)
  expect_in_polytope(x, BOWF)
  # A segment reduced (by hand, as in test-redpol.R) without its hidden equality, hence
  # flat, then exfoliated: the implicit equality y2 = 0 is in A, in the reduced
  # coordinates. rlim() reduces again, although "reduce" is already in the record, then
  # maps the sample back onto the segment [0, 1] x {1/2}; reduce = FALSE is refused.
  seg <- list(G = rbind(diag(2), -diag(2), c(1, 0), c(0, 1), c(0, -1)),
              H = c(0, 0, -1, -1, -1, 0.5, -0.5))
  x0 <- c(0.5, 0.5)
  red <- list(G = seg$G, H = seg$H - as.numeric(seg$G %*% x0), x0 = x0, Z = diag(2))
  red$preprocess <- .lim_trace_update(.lim_trace_init(red), "reduce", reduced = TRUE)
  flat <- lim.exfoliate(red)
  expect_identical(lim.trace(flat)$steps, c("reduce", "exfoliate"))
  expect_true(length(flat$A) > 0)
  for (type in c("MiW", "BiW")) {
    x <- rlim(flat, type = type, nsamp = 30, seed = 6)
    expect_in_polytope(x, seg)
    expect_lt(max(abs(x[, 2] - 0.5)), 1e-8)
  }
  expect_error(rlim(flat, nsamp = 10, seed = 6, reduce = FALSE), "reduce = TRUE")
})

test_that("rlim() checks its pre-processing arguments and starting point", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  BOWF <- df2lim(DF)
  expect_error(rlim(BOWF, nsamp = 10, exfoliate = NA), "TRUE or FALSE")
  expect_error(rlim(BOWF, nsamp = 10, round = "yes"), "TRUE or FALSE")
  # A starting point is given in the coordinates of the unknowns, whatever the steps.
  inside <- colMeans(rlim(BOWF, nsamp = 200, seed = 7))
  for (type in c("MiW", "BiW")) {
    x <- rlim(BOWF, type = type, nsamp = 30, seed = 7, starting_point = inside)
    expect_in_polytope(x, BOWF)
  }
  expect_error(rlim(BOWF, nsamp = 10, starting_point = inside[-1]), "one entry per unknown")
  expect_error(rlim(BOWF, nsamp = 10, starting_point = inside + 1), "equality constraints")
})

test_that("rlim() samples a fixed flux and constant rows with each combination", {
  # Two small polytopes of the cube [0, 1]^3: the flux x3 fixed to 0.3 by x3 >= 0.3 and
  # -x3 >= -0.3 (an implicit equality that fixes one unknown, a flat polytope as
  # declared), and x1 + x2 = 1 declared twice with three rows constant on {Ax = B}
  # (x1 + x2 >= 0.5, strict; -x1 - x2 >= -1 and x1 + x2 >= 1, tight). With equalities
  # (declared, or found by the exfoliation), reduce = FALSE is refused; otherwise every
  # point satisfies the declared constraints, to 1e-8.
  toys <- list(
    fixed = list(G = rbind(diag(3), -diag(3), c(0, 0, 1), c(0, 0, -1)),
                 H = c(0, 0, 0, -1, -1, -1, 0.3, -0.3)),
    constant = list(A = rbind(c(1, 1, 0), c(2, 2, 0)), B = c(1, 2),
                    G = rbind(diag(3), -diag(3), c(1, 1, 0), c(-1, -1, 0), c(1, 1, 0)),
                    H = c(0, 0, 0, -1, -1, -1, 0.5, -1, 1))
  )
  for (nm in names(toys)) {
    L <- toys[[nm]]
    for (i in seq_len(nrow(combinations))) {
      a <- combinations[i, ]
      run <- function() rlim(L, nsamp = 30, seed = 7, exfoliate = a$exfoliate,
                             reduce = a$reduce, round = a$round)
      # reduce = FALSE is refused in every case: with equalities (declared, or the
      # fixed flux found by the exfoliation), because they must be reduced; without
      # (the fixed flux, exfoliate = FALSE), because the polytope is flat: lim.round()
      # finds no analytic center, and without rounding rlim() finds no interior point.
      # Without that last check, volesti sampled the flat polytope and returned points
      # outside it (up to 0.51 with MiW, seed 7, 30 points).
      if (!a$reduce) {
        msg <- if (nm == "fixed" && !a$exfoliate && !a$round) "no interior point" else ""
        expect_error(run(), msg, label = paste(nm, i))
        next
      }
      x <- run()
      expect_equal(dim(x), c(30L, 3L))
      expect_true(all(L$G %*% t(x) >= L$H - 1e-8), label = paste(nm, i))
      if (!is.null(L$A))
        expect_lt(max(abs(L$A %*% t(x) - L$B)), 1e-8)
      if (nm == "fixed") expect_lt(max(abs(x[, 3] - 0.3)), 1e-8)
      if (nm == "constant") expect_lt(max(abs(x[, 1] + x[, 2] - 1)), 1e-8)
    }
  }
})
