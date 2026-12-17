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


# Rounding works on a polytope {x : Gx >= H} of full dimension: the Dikin ellipsoid of a
# polytope that lies in {Ax = B} is flat, and its matrix M (see pol.round()) is singular
# in the directions orthogonal to {Ax = B}, so M^(-1/2) does not exist. A list still
# carrying equality constraints is therefore refused, rather than its equalities
# silently ignored (which would round, and later sample, a larger polytope than the
# model). The reduction moves to the coordinates of {Ax = B} and removes A, hence the
# message. Since lim.exfoliate() may append implicit equalities to a reduced object,
# the check reads the current A, whatever the steps applied before.
.lim_check_reduced <- function(lim) {
  if (!is.list(lim) || is.null(lim$G) || is.null(lim$H))
    stop("`lim` must be a list with components G and H.", call. = FALSE)
  if (length(lim$A) > 0L)
    stop("Equality constraints found in `lim$A`: apply lim.redpol() first.", call. = FALSE)
  invisible(TRUE)
}


# Orthonormal coordinates of the affine space {Ax = B} of R^n: every solution reads
# x = x0 + Z z, z in R^k, k the dimension of the kernel of A.
#
# Why these choices:
# - both x0 and Z come from a single QR decomposition of t(A), with the limited pivoting
#   of R (LINPACK dqrdc2, the default of qr()). Its rank test is relative to the norm of
#   each row of A, so that the dimension of {Ax = B} does not depend on the scale of the
#   rows: an equality written in grams next to one written in tonnes is still an
#   equality. A may have dependent rows (an equality declared twice, or implied by the
#   others) and need not be square;
# - x0 is the solution of least Euclidean norm, computed from that decomposition by
#   .pol_qr_solve(). It is not ginv(A) %*% B: the pseudo-inverse cuts the singular
#   values below sqrt(.Machine$double.eps) times the largest one, so that with rows of
#   very different scales (1e-4 and 1e4) it silently ignores the small one, and returns
#   a point that is not on {Ax = B}. The residual of that point could even pass the
#   check below, and every later test against {Ax = B} (an inequality found constant
#   and tight there, for instance) would then be made at a wrong point;
# - when Ax = B has no solution, the point computed from the independent rows does not
#   satisfy the others, so the residual of every row is checked (.pol_eq_bad()): an
#   incompatible system is an error, not a silent projection. The threshold of each
#   row is relative to the size of its own terms, since B carries the units of the
#   model;
# - the columns of Z are an orthonormal basis of the kernel of A. Orthonormality makes
#   distances in z the distances in x within {Ax = B}, so that the tolerances of the
#   pre-processing keep their meaning after the change of coordinates. As MASS::Null
#   does, Z is made of the columns of the complete Q beyond the first r (r the rank of
#   A): the first r span the rows of A, the n - r others their orthogonal complement,
#   which is the kernel of A;
# - MASS::Null itself is not used here because of its rank-0 branch: when every row of
#   A is zero (an equality "0 = 0", left by a model whose coefficients all cancel), it
#   returns ncol(t(A)) = nrow(A) columns instead of the n columns of R^n, so that for
#   a single row {Ax = B} came out as a line of R^n and the dimension was silently
#   wrong. Dropping the first r columns gives all n columns when r = 0;
# - without equality constraints, {Ax = B} is R^n itself: x0 = 0 and Z = identity.
#   The same holds when A is entirely zero and B = 0 (rank 0, so x0 = 0); with B != 0,
#   the residual check above refuses it.
# When A has full column rank, Z has no column: {Ax = B} is a single point.
.pol_affine <- function(A, B, n) {
  if (length(A) == 0L) return(list(x0 = numeric(n), Z = diag(n)))
  qrA <- qr(t(A))
  x0 <- .pol_qr_solve(qrA, B, n)
  if (length(.pol_eq_bad(A, B, x0, seq_len(nrow(A)))))
    stop("The equality constraints Ax = B have no solution.")
  Z <- qr.Q(qrA, complete = TRUE)[, setdiff(seq_len(n), seq_len(qrA$rank)), drop = FALSE]
  list(x0 = x0, Z = Z)
}


# Least-norm solution of the independent rows of Ax = B, from qrA = qr(t(A)).
#
# Why this way: with the limited pivoting of qr(), the first r = rank entries of the
# pivot are the independent rows k of A, and t(A_k) = Q1 R1, Q1 the first r columns of
# Q, R1 the leading r x r block of R. A_k x = B_k then reads R1' (Q1' x) = B_k, so that
# x0 = Q1 R1'^{-1} B_k solves it, and lies in the span of the rows of A: it is the
# solution of least norm, of the whole system when it is compatible. R1 is triangular,
# so a back substitution is enough. Unlike ginv(), no row is dropped for being small
# relatively to the others: only the rank test of qr(), relative to each row, decides.
# Returns 0 in R^n when the rank is 0 (every row of A is zero).
.pol_qr_solve <- function(qrA, B, n) {
  r <- qrA$rank
  if (r == 0L) return(numeric(n))
  as.numeric(qr.Q(qrA)[, seq_len(r), drop = FALSE] %*%
               backsolve(qr.R(qrA)[seq_len(r), seq_len(r), drop = FALSE],
                         B[qrA$pivot[seq_len(r)]], transpose = TRUE))
}


# Rows among `rows` of Ax = B that do not hold at x0, up to rounding errors.
#
# Why this threshold: the residual a_i x0 - B_i of a row that holds is a rounding error
# on the terms B_i and a_i x0, whose size is at most |B_i| or |a_i| |x0|. The threshold
# is sqrt(.Machine$double.eps) times the largest of them (and of 1, for rows whose
# terms are all close to 0). It is taken row by row, so that a row with small
# coefficients is judged on its own scale, not on that of the largest B.
.pol_eq_bad <- function(A, B, x0, rows) {
  if (!length(rows)) return(integer(0))
  Ar <- A[rows, , drop = FALSE]
  res <- abs(as.numeric(Ar %*% x0) - B[rows])
  scale <- pmax(1, abs(B[rows]), sqrt(rowSums(Ar^2)) * sqrt(sum(x0^2)))
  rows[res > sqrt(.Machine$double.eps) * scale]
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
