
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

test_that("lim.redpol stops on a hidden equality that fixes no unknown", {
  # x1 + x2 + x3 + x4 = 2, x1 + x2 >= 1, x3 + x4 >= 1, 0 <= x <= 1 force x1 + x2 = 1,
  # which the ranges of the unknowns do not reveal
  lim_exm <- list(A = matrix(1, 1, 4), B = 2,
                  G = rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4)),
                  H = c(1, 1, rep(0, 4), rep(-1, 4)))
  expect_error(lim.redpol(lim_exm), "No interior point")
  # exfoliated first, the hidden equality is moved to A, and the reduction works
  red <- lim.redpol(lim.exfoliate(lim_exm))
  expect_equal(ncol(red$G), 2)
  expect_gt(min(lim_exm$G %*% red$x0 - lim_exm$H), -1e-10)
})

test_that("lim.redpol keeps the whole polytope on a row with coefficients of very different sizes", {
  # f2 = 0, 0 <= f1 <= 1 and f1 + 1e8 f2 >= 0.05: the reduced polytope is f1 in [0.05, 1]
  lim <- list(A = matrix(c(0, 1), 1), B = 0,
              G = rbind(c(1, 0), c(-1, 0), c(1, 1e8)), H = c(0, -1, 0.05))
  red <- suppressWarnings(lim.redpol(lim))
  r <- suppressWarnings(pol.ranges(G = red$G, H = red$H))
  expect_equal(sort(unname(red$x0[1] + red$Z[1, 1] * r[1, 1:2])), c(0.05, 1), tolerance = 1e-8)
  samp <- suppressWarnings(rlim(lim, nsamp = 300, seed = 1, type = "BiW"))
  expect_lt(min(samp[, 1]), 0.3)
  expect_gte(min(samp[, 1]), 0.05 - 1e-12)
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
