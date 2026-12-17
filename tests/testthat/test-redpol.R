# Tests on the behaviour of the lim.redpol function ----

# BOWF-short (inst/extdata), the model shipped with the package.
.bowf <- function() {
  df2lim(system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim"))
}

# x1 + x2 + x3 + x4 = 2, x1 + x2 >= 1 (row 1), x3 + x4 >= 1 (row 2) and 0 <= x <= 1
# force x1 + x2 = 1 and x3 + x4 = 1, a fixed combination of unknowns that the ranges of
# the unknowns do not reveal (each xi still ranges over [0, 1]): the polytope is the
# square [0, 1]^2 of (x1, x3), of dimension 2 and not 3.
.hidden_eq <- function() {
  list(A = matrix(1, 1, 4), B = 2,
       G = rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4)),
       H = c(1, 1, rep(0, 4), rep(-1, 4)))
}

test_that("lim.redpol returns the lim object updated, with the expected projection", {
  model <- .bowf()
  red <- lim.redpol(model)

  # The object itself, updated: the other components are kept, A and B removed.
  expect_null(red$A); expect_null(red$B)
  expect_identical(red$Unknowns, model$Unknowns)
  expect_identical(red$ineqnames, model$ineqnames)

  #Tests on the type of the outputs
  expect_type(red$G,"double")
  expect_type(red$H,"double")
  expect_type(red$x0,"double")
  expect_type(red$Z,"double")

  #Tests on the dimensions of G' (reduced): no inequality of BOWF-short is constant on
  #{Ax = B}, so that every row is kept
  rank=qr(model$A)$rank
  expect_equal(dim(red$G)[1],dim(model$G)[1])
  expect_equal(dim(red$G)[2],dim(model$G)[2]-rank)

  #Test on the length of H' (reduced)
  expect_equal(length(red$H),length(model$H))

  #Test on the length of x0
  expect_equal(length(red$x0),dim(model$G)[2])

  #Test on the dimensions of Z
  expect_equal(dim(red$Z)[1],dim(model$G)[2])
  expect_equal(dim(red$Z)[2],dim(red$G)[2])

  #Tests that matrices G' and H' respect decomposition properties
  expect_equal(red$G,model$G %*% red$Z)
  expect_equal(red$H,as.numeric(model$H-model$G %*% red$x0))

  # The record: one step, every row kept, the 6 equalities absorbed into x0 and Z.
  tr <- lim.trace(red)
  expect_identical(tr$steps, "reduce")
  expect_true(all(tr$G$status == "kept"))
  expect_identical(tr$G$row, seq_len(nrow(model$G)))
  expect_true(all(tr$A$status == "kept"))
  expect_true(all(is.na(tr$A$row)))
  # Nothing hidden in BOWF-short: test = FALSE gives the same reduction.
  red2 <- lim.redpol(model, test = FALSE)
  expect_identical(red2$G, red$G); expect_identical(red2$x0, red$x0)
})

test_that("lim.redpol reduces around a Chebyshev center", {
  model <- .bowf()
  red <- lim.redpol(model)
  # x0 satisfies the equalities, and strictly the inequalities
  expect_lt(max(abs(model$A %*% red$x0 - model$B)), 1e-8)
  expect_gt(min(model$G %*% red$x0 - model$H), 0)
  # Z is an orthonormal basis of the kernel of A
  expect_lt(max(abs(model$A %*% red$Z)), 1e-8)
  expect_equal(crossprod(red$Z), diag(ncol(red$Z)), tolerance = 1e-6)
  # the origin of the reduced polytope is a Chebyshev center
  r0 <- min(-red$H / sqrt(rowSums(red$G^2)))
  expect_equal(r0, lim.center(red, type = "chebyshev")$radius, tolerance = 1e-8)
})

test_that("lim.redpol finds a hidden equality that fixes no unknown", {
  lim_exm <- .hidden_eq()
  # The former test (ranges of the unknowns) saw no fixed unknown here.
  expect_true(all(suppressWarnings(pol.ranges(lim_exm$A, lim_exm$B, lim_exm$G,
                                              lim_exm$H))[, 3] > 0.5))
  red <- lim.redpol(lim_exm)
  # dimension 4 - 1 declared - 1 found = 2 (x3 + x4 = 1 then follows from them)
  expect_equal(ncol(red$G), 2)
  expect_gt(min(lim_exm$G %*% red$x0 - lim_exm$H), -1e-10)
  expect_lt(abs(sum(red$x0[1:2]) - 1), 1e-8)
  expect_lt(max(abs(lim_exm$A %*% red$Z)), 1e-8)
  expect_lt(max(abs(colSums(red$Z[1:2, , drop = FALSE]))), 1e-8)
  # The record: row 1 appended to A, row 2 implied by A once row 1 is in it, both with
  # value 1; the other rows kept, in their order.
  tr <- lim.trace(red)
  expect_identical(tr$G$status, c("implicit", "implicit", rep("kept", 8)))
  expect_identical(tr$G$step, c("reduce", "reduce", rep(NA, 8)))
  expect_identical(tr$G$row, c(NA, NA, 1:8))
  expect_equal(tr$G$value, c(1, 1, rep(NA, 8)))
  expect_identical(tr$A$origin, c("declared", "implicit"))
  expect_identical(tr$A$G_row, c(NA, 1L))
  expect_identical(tr$A$status, c("kept", "kept"))
  expect_identical(tr$A$row, c(NA_integer_, NA_integer_))
  # Without the search, the polytope has no interior point within {Ax = B}.
  expect_error(lim.redpol(lim_exm, test = FALSE), "No interior point")
  # Exfoliated first, the hidden equality is already in A: same dimension, the record
  # telling which step found it.
  red_e <- lim.redpol(lim.exfoliate(lim_exm), test = FALSE)
  expect_equal(ncol(red_e$G), 2)
  expect_identical(lim.trace(red_e)$A$step, c(NA, "exfoliate"))
})

test_that("lim.redpol removes the inequalities constant on {Ax = B}, and redundant equalities", {
  # x1 + x2 = 1 written twice (row 2 of A redundant); x1 + x2 >= 1 tight on it (row 3 of
  # G, an implicit equality implied by A); x1 + x2 >= 0 strict on it (row 4, redundant);
  # a zero row (row 5, redundant).
  lim <- list(A = rbind(c(1, 1), c(2, 2)), B = c(1, 2),
              G = rbind(diag(2), c(1, 1), c(1, 1), c(0, 0)), H = c(0, 0, 1, 0, 0))
  red <- lim.redpol(lim, test = FALSE)
  expect_equal(dim(red$G), c(2, 1))
  expect_false(any(rowSums(red$G != 0) == 0))
  tr <- lim.trace(red)
  expect_identical(tr$G$status, c("kept", "kept", "implicit", "redundant", "redundant"))
  expect_equal(tr$G$value, c(NA, NA, 1, NA, NA))
  expect_identical(tr$G$row, c(1L, 2L, NA, NA, NA))
  expect_identical(tr$A$status, c("kept", "redundant"))
  expect_identical(tr$A$step, c(NA, "reduce"))
  # The same with test = TRUE: nothing more to find.
  expect_identical(lim.trace(lim.redpol(lim))$G$status, tr$G$status)
  # The segment x1 + x2 = 1, 0 <= x: centre (1/2, 1/2), half-length sqrt(2)/2.
  expect_equal(red$x0, c(0.5, 0.5), tolerance = 1e-8)
  expect_equal(min(-red$H / sqrt(rowSums(red$G^2))), sqrt(2) / 2, tolerance = 1e-8)
})

test_that("lim.redpol without equalities only moves the origin to a Chebyshev center", {
  # The rectangle [0, 4] x [0, 1]: Z is the identity, x0 a Chebyshev center (1/2 away
  # from both long sides), and the step is recorded.
  sq <- list(G = rbind(diag(2), -diag(2)), H = c(0, 0, -4, -1))
  red <- lim.redpol(sq)
  expect_identical(red$Z, diag(2))
  expect_equal(red$x0[2], 0.5, tolerance = 1e-8)
  expect_equal(red$G, sq$G)
  expect_equal(red$H, sq$H - as.numeric(sq$G %*% red$x0))
  expect_equal(min(-red$H / sqrt(rowSums(red$G^2))), 0.5, tolerance = 1e-8)
  expect_identical(lim.trace(red)$steps, "reduce")
  expect_true(all(lim.trace(red)$G$status == "kept"))
  # BOWF-short reduced twice: the second reduction only re-centres, and x0 + Z y still
  # maps the polytope to the unknowns.
  model <- .bowf()
  red2 <- lim.redpol(lim.redpol(model))
  expect_identical(lim.trace(red2)$steps, c("reduce", "reduce"))
  expect_equal(ncol(red2$Z), ncol(model$G) - qr(model$A)$rank)
  expect_lt(max(abs(model$A %*% red2$x0 - model$B)), 1e-8)
  expect_gt(min(model$G %*% red2$x0 - model$H), 0)
})

test_that("lim.redpol composes its change of coordinates with a previous one", {
  # The segment [0, 1] x {1/2}, its equality x2 = 1/2 hidden as two inequalities, reduced
  # by hand to y = x - (0.5, 0.5) (Z the identity, no A): flat in y.
  L <- list(G = rbind(diag(2), -diag(2), c(1, 0), c(0, 1), c(0, -1)),
            H = c(0, 0, -1, -1, -1, 0.5, -0.5))
  x0 <- c(0.5, 0.5)
  red <- list(G = L$G, H = L$H - as.numeric(L$G %*% x0), x0 = x0, Z = diag(2))
  # Exfoliated, it gets y2 = 0 as an equality in the coordinates y; reduced again, the
  # new change of coordinates is composed with the previous one.
  rr <- lim.redpol(lim.exfoliate(red))
  expect_null(rr$A)
  expect_equal(dim(rr$Z), c(2, 1))
  expect_equal(rr$x0, c(0.5, 0.5), tolerance = 1e-8)
  # x = x0 + Z y maps the reduced segment onto [0, 1] x {1/2}.
  r <- suppressWarnings(pol.ranges(G = rr$G, H = rr$H))
  ends <- red2full(matrix(r[1, 1:2], ncol = 1), rr$x0, rr$Z)
  expect_equal(sort(ends[, 1]), c(0, 1), tolerance = 1e-8)
  expect_equal(ends[, 2], c(0.5, 0.5), tolerance = 1e-8)
  expect_identical(lim.trace(rr)$steps, c("exfoliate", "reduce"))
  # The same polytope reduced directly by lim.redpol(), which finds y2 = 0 itself:
  # row 6 is appended to A, row 7 is implied by it, and the bounds on x2 (rows 2 and 4)
  # become constant on y2 = 0 and hold strictly there, hence redundant.
  rd <- lim.redpol(red)
  expect_equal(rd$Z %*% t(rd$Z), rr$Z %*% t(rr$Z), tolerance = 1e-8)
  expect_identical(lim.trace(rd)$G$status, c("kept", "redundant", "kept", "redundant",
                                             "kept", "implicit", "implicit"))
  expect_identical(lim.trace(rd)$A$G_row, 6L)
})

test_that("lim.redpol refuses a malformed object or a record modified by hand", {
  expect_error(lim.redpol(list(G = diag(2))), "components G and H")
  red <- lim.redpol(.bowf())
  red$G <- red$G[-1, ]; red$H <- red$H[-1]
  expect_error(lim.redpol(red), "does not match")
  bad <- list(G = diag(2), H = c(0, 0), Z = diag(3))
  expect_error(lim.redpol(bad), "one column per column of G")
})

test_that("lim.redpol keeps the whole polytope on a row with coefficients of very different sizes", {
  # f2 = 0, 0 <= f1 <= 1 and f1 + 1e8 f2 >= 0.05: the reduced polytope is f1 in [0.05, 1]
  lim <- list(A = matrix(c(0, 1), 1), B = 0,
              G = rbind(c(1, 0), c(-1, 0), c(1, 1e8)), H = c(0, -1, 0.05))
  red <- suppressWarnings(lim.redpol(lim))
  r <- suppressWarnings(pol.ranges(G = red$G, H = red$H))
  expect_equal(sort(unname(red$x0[1] + red$Z[1, 1] * r[1, 1:2])), c(0.05, 1), tolerance = 1e-8)
  # The default path (exfoliate, reduce, round): the exfoliation first removes f1 >= 0
  # (implied by f1 + 1e8 f2 >= 0.05 on f2 = 0), and the reduction then computes the
  # Chebyshev center of [0.05, 1] described by -f1 >= -1 and f1 + 1e8 f2 >= 0.05 only.
  # It used to fail there (GLPK reported the program in x unbounded); in the
  # coordinates of {Ax = B}, the center is 0.525, of radius 0.475.
  exf <- lim.exfoliate(lim)
  expect_equal(lim.trace(exf)$G$status, c("redundant", "kept", "kept"))
  red2 <- lim.redpol(exf)
  expect_equal(as.numeric(red2$x0), c(0.525, 0), tolerance = 1e-12)
  samp <- rlim(lim, nsamp = 300, seed = 1, type = "BiW")
  expect_equal(max(abs(samp[, 2])), 0)
  expect_lt(min(samp[, 1]), 0.3)
  expect_gt(max(samp[, 1]), 0.75)
  expect_gte(min(samp[, 1]), 0.05 - 1e-12)
  expect_lte(max(samp[, 1]), 1 + 1e-12)
  # The reduction alone, as before, still samples the same segment
  samp <- suppressWarnings(rlim(lim, nsamp = 300, seed = 1, type = "BiW",
                                exfoliate = FALSE, round = FALSE))
  expect_lt(min(samp[, 1]), 0.3)
  expect_gte(min(samp[, 1]), 0.05 - 1e-12)
})

test_that("rlim samples a polytope with a hidden equality in the right dimension", {
  lim_exm <- .hidden_eq()
  for (type in c("MiW", "BiW")) {
    samp <- rlim(lim_exm, nsamp = 200, seed = 1, type = type)
    expect_lt(max(abs(lim_exm$A %*% t(samp) - lim_exm$B)), 1e-8)
    expect_gt(min(lim_exm$G %*% t(samp) - lim_exm$H), -1e-8)
    # x1 + x2 = 1 on every point, x1 and x3 spread over [0, 1]
    expect_lt(max(abs(samp[, 1] + samp[, 2] - 1)), 1e-8)
    expect_gt(diff(range(samp[, 1])), 0.5)
    expect_gt(diff(range(samp[, 3])), 0.5)
  }
})

# Tests on the behaviour of the red2full function ----

test_that("red2full returns expected values and is reversible",{
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  model <- df2lim(DF)
  red <- lim.redpol(model)
  x0 <- red$x0
  Z <- red$Z
  
  # rlim() returns points in the coordinates of the unknowns, even for a reduced object
  # (it maps its sample back by x0 + Z y): the reduced sample is taken from it by
  # full2red(), and red2full() must give the sample of rlim() back. round = FALSE keeps
  # x0 and Z those of the reduction.
  x_full1 <- rlim(lim=red, nsamp = 500, round = FALSE)
  x_red1 <- full2red(x_full1, x0, Z)
  x_full <- red2full(x_red1, x0, Z)
  expect_equal(x_full, x_full1, ignore_attr = TRUE)
  
  expect_type(x_red1,"double")
  expect_equal(dim(x_full)[1], dim(x_red1)[1])
  expect_gte(dim(x_full)[2], dim(x_red1)[2])
  
  #revert
  x_red2 <- full2red(x_full, x0, Z)
  expect_equal(dim(x_red2)[1], dim(x_full)[1])
  expect_lte(dim(x_red2)[2], dim(x_full)[2])
  
  expect_equal(x_red1, x_red2)

})


# Tests on the behaviour of the full2red function ----

test_that("full2red returns expected values and is reversible",{
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  model <- df2lim(DF)
  
  x_full1 <- rlim(model, nsamp = 500)
  red <- lim.redpol(model)
  x_red <- full2red(x_full1, red$x0, red$Z)
  
  expect_type(x_red,"double")
  expect_equal(dim(x_red)[1], dim(x_full1)[1])
  expect_lte(dim(x_red)[2], dim(x_full1)[2])
  
  #revert 
  x_full2 <- red2full(x_red, red$x0, red$Z)
  expect_equal(dim(x_full2)[1], dim(x_red)[1])
  expect_gte(dim(x_full2)[2], dim(x_red)[2])
  
  #expect_equal also checks colnames
  colnames(x_full2) <- colnames(x_full1)
  
  expect_equal(x_full1, x_full2)
})