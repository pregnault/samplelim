
# Tests on the behaviour of the lim.redpol function ----

test_that("lim.redpol returns error when lim object doesn't have equalities",{
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  model <- df2lim(DF)
  model$A <- NULL
  
  #Check for error for the 2 possible states of test
  expect_error(lim.redpol(model,test=TRUE),"no equalities found")
  expect_error(lim.redpol(model,test=FALSE),"no equalities found")
})

test_that("lim.redpol returns expected projection",{
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  model <- df2lim(DF)
  red <- lim.redpol(model)
  
  #Tests on the type of the outputs
  expect_type(red$G,"double")
  expect_type(red$H,"double")
  expect_type(red$x0,"double")
  expect_type(red$Z,"double")
  
  #Tests on the dimensions of G' (reduced)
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
})

# test_that("lim.redpol can find inequalities when specified",{
#   
#   A <- matrix(c(1,1), nrow = 1, ncol = 2)
#   B <- 1
#   G <- -matrix(c(1, 0,
#                  0, 1,
#                  -1, 0),
#                byrow = TRUE,
#                nrow = 3, ncol = 2)
#   H <- -matrix(c(2, 12, -2), nrow = 3)
# 
#   lim_exm <- list(A = A, B = B,G = G,H = H)
#   lim.redpol(lim_exm)
# 
# 
# })

test_that("lim.redpol reduces around a Chebyshev center", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  model <- df2lim(DF)
  red <- lim.redpol(model)
  # x0 satisfies the equalities, and strictly the inequalities
  expect_lt(max(abs(model$A %*% red$x0 - model$B)), 1e-8)
  expect_gt(min(model$G %*% red$x0 - model$H), 0)
  # the origin of the reduced polytope is a Chebyshev center
  r0 <- min(-red$H / sqrt(rowSums(red$G^2)))
  expect_equal(r0, lim.center(red, type = "chebyshev")$radius, tolerance = 1e-8)
})

test_that("lim.redpol finds a hidden equality that fixes no unknown", {
  # x1 + x2 + x3 + x4 = 2, x1 + x2 >= 1, x3 + x4 >= 1, 0 <= x <= 1 force x1 + x2 = 1,
  # which the ranges of the unknowns do not reveal
  lim_exm <- list(A = matrix(1, 1, 4), B = 2,
                  G = rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4)),
                  H = c(1, 1, rep(0, 4), rep(-1, 4)))
  expect_error(lim.redpol(lim_exm, test = FALSE), "No interior point")
  for (red in list(lim.redpol(lim_exm), lim.redpol(lim.exfoliate(lim_exm), test = FALSE))) {
    expect_equal(ncol(red$G), 2)
    expect_gt(min(lim_exm$G %*% red$x0 - lim_exm$H), -1e-10)
  }
  # also without declared equalities: x1 + x2 = 1 as two inequalities
  flat <- list(G = rbind(c(1, 1), c(-1, -1), diag(2)), H = c(1, -1, 0, 0))
  expect_equal(ncol(lim.redpol(flat)$G), 1)
})

test_that("lim.exfoliate and lim.redpol commute", {
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  hidden <- list(A = rbind(rep(1, 4), rep(2, 4)), B = c(2, 4),
                 G = rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4)),
                 H = c(1, 1, rep(0, 4), rep(-1, 4)))
  fixed <- list(A = matrix(1, 1, 3), B = 1, G = rbind(diag(3), c(-1, 0, 0)), H = rep(0, 4))
  zero <- list(A = matrix(1, 1, 3), B = 1, G = rbind(diag(3), 0), H = numeric(4))
  # large values: tight rows are so up to rounding errors only
  large <- list(A = matrix(1, 1, 4), B = 20100,
                G = rbind(7000 * c(1, 1, 0, 0), 7000 * c(0, 0, 1, 1), diag(4)),
                H = c(7000 * 12300, 7000 * 7800, numeric(4)))
  g <- c(1000, 9000, 0, 0); h <- 1000 * 8300 + 9000 * 8700
  large2 <- list(A = matrix(1, 1, 4), B = 24200, G = rbind(g, -g, diag(4)),
                 H = c(h, -h, numeric(4)))
  g <- c(1000, 3000, 0, 0); h <- 1000 * 830000 + 3000 * 310000
  large3 <- list(A = matrix(1, 1, 4), B = 1860000, G = rbind(g, -g, diag(4)),
                 H = c(h, -h, numeric(4)))
  for (lim in list(df2lim(DF), hidden, fixed, zero, large, large2, large3)) {
    er <- lim.redpol(lim.exfoliate(lim))
    re <- lim.exfoliate(lim.redpol(lim))
    expect_identical(re$status, er$status)
    expect_equal(dim(re$G), dim(er$G))
    # same affine space, same polytope: each reference point is interior to the other
    expect_equal(re$Z %*% t(re$Z), er$Z %*% t(er$Z), tolerance = 1e-8)
    expect_gt(min(re$G %*% t(full2red(t(er$x0), re$x0, re$Z)) - re$H), 0)
    expect_gt(min(er$G %*% t(full2red(t(re$x0), er$x0, er$Z)) - er$H), 0)
  }
})

test_that("lim.redpol keeps the whole polytope on a row with coefficients of very different sizes", {
  # f2 = 0, 0 <= f1 <= 1 and f1 + 1e8 f2 >= 0.05: the reduced polytope is f1 in [0.05, 1]
  lim <- list(A = matrix(c(0, 1), 1), B = 0,
              G = rbind(c(1, 0), c(-1, 0), c(1, 1e8)), H = c(0, -1, 0.05))
  red <- suppressWarnings(lim.redpol(lim))
  r <- suppressWarnings(pol.ranges(G = red$G, H = red$H))
  expect_equal(sort(unname(red$x0[1] + red$Z[1, 1] * r[1, 1:2])), c(0.05, 1), tolerance = 1e-8)
  # without exfoliation: exfoliated first, this polytope is refused by pol.center()
  samp <- suppressWarnings(rlim(lim, nsamp = 300, seed = 1, type = "BiW", exfoliate = FALSE))
  expect_lt(min(samp[, 1]), 0.3)
  expect_gte(min(samp[, 1]), 0.05 - 1e-12)
})

test_that("lim.redpol keeps the small coefficients of the model", {
  # x1 = x2 = 0 and x3 = 1e-3 x4, nearly dependent enough for large rounding errors
  lim <- list(A = rbind(c(1, 0, 0, 0), c(1, 1e-5, 0, 0), c(0, 0, 1, -1e-3)), B = numeric(3),
              G = rbind(diag(4), -diag(4)), H = c(numeric(4), -1, -1, -1, -100))
  red <- lim.redpol(lim)
  expect_lt(max(abs(lim$A %*% red$Z)), 1e-14)
  x <- rlim(lim, nsamp = 500, seed = 1, type = "BiW")
  expect_lt(max(abs(x[, 3] - 1e-3 * x[, 4])), 1e-10)
  # x2 = 1e-8 x3, with 0 <= x3 <= 1e5
  lim <- list(A = matrix(c(0, 1, -1e-8), 1), B = 0, G = rbind(diag(3), -diag(3)),
              H = c(0, 0, 0, -1, -1, -1e5))
  expect_lt(max(abs(lim$A %*% lim.redpol(lim)$Z)), 1e-15)
  # an empty polytope written with small rows: 1e-6 x1 >= 1e-9 on x1 = 0
  lim <- list(A = matrix(c(1, 0, 0), 1), B = 0, G = rbind(diag(3), -diag(3), c(1e-6, 0, 0)),
              H = c(rep(-1, 6), 1e-9))
  expect_error(lim.exfoliate(lim), "empty")
  expect_error(lim.redpol(lim), "empty")
})

# Tests on the behaviour of the red2full function ----

test_that("red2full returns expected values and is reversible",{
  DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
  model <- df2lim(DF)
  red <- lim.redpol(model)
  x0 <- red$x0
  Z <- red$Z
  
  x_red1 <- rlim(lim=red, nsamp = 500)
  x_full <- red2full(x_red1, x0, Z)
  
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

test_that("a zero matrix A constrains nothing", {
  # 0 x = 0 and the rectangle [0, 1] x [0, 2]
  rect <- list(A = matrix(0, 1, 2), B = 0, G = rbind(diag(2), -diag(2)), H = c(0, 0, -1, -2))
  expect_equal(ncol(lim.redpol(rect)$Z), 2)
  expect_equal(nrow(lim.exfoliate(rect)$G), 4)
  expect_equal(lim.center(rect, type = "chebyshev")$radius, 0.5)
  x <- rlim(rect, nsamp = 500, seed = 1, type = "BiW")
  expect_gt(min(apply(x, 2, sd)), 0.2)
  expect_gt(min(rect$G %*% t(x) - rect$H), -1e-8)
  rect$B <- 1
  expect_error(lim.exfoliate(rect), "no solution")
})

test_that("the scale of a row of G does not change the reduced polytope", {
  # x1 + 0.01 x2 >= 0.5 in the unit square, the row being multiplied by 1e-6
  lim <- list(A = matrix(c(0, 0, 1), 1), B = 0,
              G = rbind(diag(3), -diag(3), 1e-6 * c(1, 0.01, 0)),
              H = c(0, 0, -1, -1, -1, -1, 0.5e-6))
  red <- lim.redpol(lim)
  expect_equal(sum(red$G[7, ] != 0), 2)
  x <- rlim(lim, nsamp = 500, seed = 1, type = "BiW")
  expect_gt(min(x[, 1] + 0.01 * x[, 2]), 0.5 - 1e-6)
  # an inequality constant on {Ax = B}, with large values: 0 >= 0 up to rounding errors
  a <- c(3, 7, 9, 11)
  big <- list(A = matrix(a, 1), B = 123457, G = rbind(7919 * a, diag(4)),
              H = c(7919 * 123457, 0, 0, 0, 0))
  expect_identical(lim.redpol(big, test = FALSE)$H[1], 0)
})
