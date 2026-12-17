# Utilities shared by the pre-processing functions (exfoliation, centers, reduction,
# rounding). None of them is exported: they check the inputs in one place, so that every
# function refuses the same malformed descriptions with the same message, and they wrap
# the linear programs, so that every program is stopped by the same time limit and its
# status is read in the same way.
#
# Conventions. A polytope is described as {x in R^n : Ax = B, Gx >= H}, the equality
# constraints being optional. G and A are matrices with n columns, H and B vectors.

#' Imports of the pre-processing utilities
#'
#' @importFrom MASS ginv
#' @importFrom Rglpk Rglpk_solve_LP
#' @keywords internal
#' @noRd
NULL


# Time limit of GLPK for each linear program, in milliseconds. On a degenerate polytope
# at the scale of the tolerances (a polygon of width 1e-8, say), the primal simplex of
# GLPK may cycle without end: without a limit, a single program hung for more than 130 s
# on dev_morgan. A program stopped by the limit counts as failed, and each caller decides
# what a failure means (a missing bound in pol.ranges(), for instance). A program that
# ends before the limit is not affected at all.
.pol_tm_limit <- 10000L


# Description {x : Gx >= H} of a polytope: G as a matrix, H as a vector, with matching
# dimensions and finite entries.
#
# Why each step:
# - a data frame (as read from a file) or a single row given as a vector is turned into
#   a matrix, so that the callers can use matrix products and nrow() safely;
# - H is turned into a plain numeric vector, since it may come as a one-column matrix;
# - infinite or missing entries are refused here, since GLPK and the linear algebra
#   would otherwise fail later with a message unrelated to the input;
# - a zero row of G reads 0 >= H: it always holds when H <= 0 (and is then harmless),
#   but with H > 0 no point satisfies it, so the polytope is empty and we stop at once
#   rather than let a linear program report an infeasibility far from its cause.
.pol_check <- function(G, H) {
  if (is.null(G)) stop("G is NULL, the polytope has 0 dimensions.")
  if (is.data.frame(G)) G <- as.matrix(G)
  if (is.vector(G)) G <- t(G)
  H <- as.numeric(H)
  if (nrow(G) != length(H)) stop("G and H have incompatible dimensions.")
  if (any(!is.finite(G)) || any(!is.finite(H))) stop("G and H must be finite.")
  if (any(rowSums(G != 0) == 0 & H > 0)) stop("The polytope is empty: 0 >= H with H > 0.")
  list(G = G, H = H)
}


# Equality constraints Ax = B, optional: A as a matrix with as many columns as G, B as a
# vector. An empty A (NULL, or a matrix with no row) means no equality constraint; both
# are then returned as NULL, so that the callers only have to test is.null(A).
#
# As in .pol_check(), a data frame or a single row given as a vector becomes a matrix.
# The dimensions are checked against G, since A and G act on the same unknowns.
.pol_check_eq <- function(A, B, G) {
  if (length(A) == 0L) return(list(A = NULL, B = NULL))
  if (is.data.frame(A)) A <- as.matrix(A)
  if (is.vector(A)) A <- t(A)
  B <- as.numeric(B)
  if (ncol(A) != ncol(G) || nrow(A) != length(B))
    stop("A, B and G have incompatible dimensions.")
  if (any(!is.finite(A)) || any(!is.finite(B))) stop("A and B must be finite.")
  list(A = A, B = B)
}


# Orthonormal coordinates of the affine space {Ax = B} of R^n: every solution reads
# x = x0 + Z z, z in R^k, k the dimension of the kernel of A.
#
# Why these choices:
# - x0 is the solution of least Euclidean norm, ginv(A) %*% B. The pseudo-inverse is used
#   rather than solve() because A may have dependent rows (an equality declared twice,
#   or implied by the others) and need not be square;
# - when Ax = B has no solution, ginv() still returns the least-squares point, so the
#   residual is checked: an incompatible system is an error, not a silent projection.
#   The threshold is relative to the size of B, since B carries the units of the model;
# - the columns of Z are an orthonormal basis of the kernel of A. Orthonormality makes
#   distances in z the distances in x within {Ax = B}, so that the tolerances of the
#   pre-processing keep their meaning after the change of coordinates. Z is taken from
#   the QR decomposition of t(A), as MASS::Null does: the first r columns of the
#   complete Q (r the rank of A) span the rows of A, the n - r others their orthogonal
#   complement, which is the kernel of A;
# - MASS::Null itself is not used here because of its rank-0 branch: when every row of
#   A is zero (an equality "0 = 0", left by a model whose coefficients all cancel), it
#   returns ncol(t(A)) = nrow(A) columns instead of the n columns of R^n, so that for
#   a single row {Ax = B} came out as a line of R^n and the dimension was silently
#   wrong. Dropping the first r columns gives all n columns when r = 0;
# - without equality constraints, {Ax = B} is R^n itself: x0 = 0 and Z = identity.
#   The same holds when A is entirely zero and B = 0 (ginv of a zero matrix is zero,
#   so x0 = 0); with B != 0, the residual check above refuses it.
# When A has full column rank, Z has no column: {Ax = B} is a single point.
.pol_affine <- function(A, B, n) {
  if (length(A) == 0L) return(list(x0 = numeric(n), Z = diag(n)))
  x0 <- as.numeric(ginv(A) %*% B)
  if (max(abs(A %*% x0 - B)) > sqrt(.Machine$double.eps) * max(1, abs(B)))
    stop("The equality constraints Ax = B have no solution.")
  qrA <- qr(t(A))
  Z <- qr.Q(qrA, complete = TRUE)[, setdiff(seq_len(n), seq_len(qrA$rank)), drop = FALSE]
  list(x0 = x0, Z = Z)
}


# Linear program min (or max) obj'z subject to Mz >= rhs, the first `free` variables
# free, the others nonnegative (GLPK's default lower bound is 0, so only the free ones
# need an explicit bound of -Inf; a radius appended as last variable, for instance,
# stays nonnegative).
#
# Why the status is read as such: by default, Rglpk canonicalizes the status of GLPK to
# 0 (optimal) or 1 (anything else), and its optimum is then 0 whatever happened. An
# unbounded program, an empty polytope and a failure would all look like a value of 0,
# which a caller may take for a genuine optimum (pol.ranges() used to report a range of
# 0, the range of a fixed variable, for an unbounded one). With
# canonicalize_status = FALSE, GLPK's own codes are kept and mapped to:
#   5 (GLP_OPT)    -> "optimal";
#   6 (GLP_UNBND)  -> "unbounded";
#   4 (GLP_NOFEAS) -> "infeasible";
#   anything else  -> "failed" (no basis, numerical trouble, or the time limit
#                     .pol_tm_limit reached).
# The caller must look at `status` before using `optimum`.
#
# The result also carries the primal solution and the dual values of the constraints
# (auxiliary$dual of Rglpk, one per row of M), for the callers that need a certificate
# rather than a value.
.pol_lp <- function(obj, M, rhs, max = FALSE, free = length(obj)) {
  sol <- Rglpk_solve_LP(obj = obj, mat = M, dir = rep(">=", nrow(M)), rhs = rhs,
                        bounds = list(lower = list(ind = seq_len(free), val = rep(-Inf, free))),
                        max = max,
                        control = list(canonicalize_status = FALSE, tm_limit = .pol_tm_limit))
  st <- switch(as.character(sol$status), "5" = "optimal", "6" = "unbounded",
               "4" = "infeasible", "failed")
  list(status = st, optimum = sol$optimum, solution = sol$solution,
       dual = sol$auxiliary$dual)
}
