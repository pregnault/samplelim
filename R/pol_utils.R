# Checks shared by the pre-processing functions.

# Time limit of GLPK for each linear program, in milliseconds. On a degenerate polytope
# at the scale of the tolerances, the simplex may cycle without end; a program stopped
# by the limit counts as failed.
.pol_tm_limit <- 10000L

# Description {x : Gx >= H} of a polytope: G as a matrix, H as a vector, with matching
# dimensions and finite entries. A zero row of G, as left by lim.redpol() for an
# inequality constant on {Ax = B}, always holds when H <= 0; with H > 0, the polytope
# is empty.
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

# Rounding applies to a reduced polytope {x : Gx >= H}: a list still carrying equality
# constraints is refused, rather than its equalities ignored.
.lim_check_reduced <- function(lim) {
  if (!is.list(lim) || is.null(lim$G) || is.null(lim$H))
    stop("`lim` must be a list with components G and H.", call. = FALSE)
  if (length(lim$A) > 0L)
    stop("Equality constraints found in `lim$A`: apply lim.redpol() first.", call. = FALSE)
  invisible(TRUE)
}

# Equality constraints Ax = B, optional: A as a matrix with as many columns as G, B as a
# vector. An empty A means no equality constraints.
.pol_check_eq <- function(A, B, G) {
  if (length(A) == 0L) return(list(A = NULL, B = NULL))
  if (is.data.frame(A)) A <- as.matrix(A)
  if (is.vector(A)) A <- t(A)
  B <- as.numeric(B)
  if (ncol(A) != ncol(G) || nrow(A) != length(B))
    stop("A, B and G have incompatible dimensions.")
  .pol_noise(A)                                  # nearly dependent equalities are refused
  list(A = A, B = B)
}

# Orthonormal basis of the kernel of A in R^n: R^n itself without equality constraints,
# or with a zero matrix, for which Null() does not return a basis of the whole space.
.pol_kernel <- function(A, n) if (any(A != 0)) Null(t(A)) else diag(n)

# Largest rounding error in the directions of {Ax = B}, for a row of norm 1: it grows with
# the number of unknowns and the condition number of the rows of A, of norm 1, from which
# Null() builds them, the first independent ones. Nearly dependent equalities are refused:
# the dimension of {Ax = B} would depend on the tolerance.
.pol_noise <- function(A) {
  eps <- .Machine$double.eps
  if (!any(A != 0)) return(10 * eps)                 # A is NULL, or constrains nothing
  a <- sqrt(rowSums(A^2))
  A <- A[a > 0, , drop = FALSE] / a[a > 0]
  d <- svd(A, 0, 0)$d
  if (min(d[d > 1e3 * eps * d[1]]) < 1e-6 * d[1])
    stop("Some equality constraints, declared or hidden in the inequalities, are nearly ",
         "dependent: remove one of them, or replace it by its difference with the others.")
  d <- svd(A[!.pol_dependent(A), , drop = FALSE], 0, 0)$d
  max(10, ncol(A)) * eps * max(d) / min(d)
}

# Norm of each row of G within {Ax = B}, the columns of Z being an orthonormal basis of
# its directions; zero for a row constant on {Ax = B}. A row is refused in between, where
# the rounding errors would move its boundary by more than the tolerance of the solver,
# unless equalities remain to be found (refuse = FALSE).
.pol_norms <- function(G, A, Z, refuse = TRUE) {
  s <- sqrt(rowSums((G %*% Z)^2))
  r <- s / sqrt(rowSums(G^2)); noise <- .pol_noise(A)
  s[is.na(r) | r <= noise] <- 0                  # NaN for a zero row of G
  i <- which(s > 0 & r <= 1e6 * noise)
  if (length(i) && refuse)
    stop("Row ", i[1], " of G is nearly constant on {Ax = B}, within the tolerances: ",
         "remove it, or subtract the equalities from it.")
  s
}

# Rows of A that are linear combinations of the previous ones.
.pol_dependent <- function(A) {
  if (is.null(A)) return(logical(0))
  q <- qr(t(A))
  !(seq_len(nrow(A)) %in% q$pivot[seq_len(q$rank)])
}

# Status of the constraints of a lim object, as declared: that of the previous steps if
# any, when it matches the constraints present (implicit equalities may have been appended
# to A); otherwise every constraint is kept, but the equalities implied by the others.
.lim_status <- function(lim, G, A) {
  old <- lim$status
  if (!is.null(old)) {
    nA <- sum(old$A == "kept") + c(0, sum(old$G == "implicit"))
    if (sum(old$G == "kept") == nrow(G) &&
        (is.null(A) || (nrow(A) >= nA[1] && nrow(A) <= nA[2]))) return(old)
    warning("The constraints of `lim` have changed since its `status` was computed: it ",
            "starts again from the present constraints.", call. = FALSE)
  }
  list(G = rep("kept", nrow(G)), A = c("kept", "redundant")[1 + .pol_dependent(A)])
}
