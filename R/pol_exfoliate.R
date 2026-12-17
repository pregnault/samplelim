# Exfoliation of a polytope {x in R^n : Ax = B, Gx >= H}: cleaning its description
# without changing the polytope. This file holds the matrix function pol.exfoliate() and
# its internal steps:
# - .pol_eq_independent(): the equalities that are linear combinations of the previous
#   ones are removed;
# - .pol_rows(): the rows of G in orthonormal coordinates of {Ax = B}, normalised;
# - .pol_redundant(): the inequalities implied by the others are removed.
# The function works on matrices only and keeps no record; the record of a lim object
# (R/lim_trace.R) is updated by the functions that call it on a lim object.

#' Exfoliate a polytope: redundant inequalities and equalities
#'
#' The function \code{pol.exfoliate()} cleans the description of a given polytope
#' \eqn{\mathcal{P}= \{ x \in \mathbb{R}^n: Ax = B, Gx \geq H \}}, the equality constraints
#' being optional, without changing the polytope, up to the tolerances given below:
#' \enumerate{
#' \item the redundant equality constraints, that is, the rows of \code{A} that are linear
#'   combinations of the previous rows, are removed;
#' \item the redundant inequality constraints, that is, those implied by the others, are
#'   removed;
#' \item the inequality constraints constant on \eqn{\{Ax = B\}} are removed: those
#'   holding as equalities are implicit equalities, implied by \eqn{Ax = B}; the others
#'   hold strictly, and are redundant.
#' }
#'
#' A row of \code{A} is redundant if it is a linear combination of the previous rows, up
#' to the relative tolerance of \code{\link[base]{qr}()}: the first rows of \code{A} are
#' kept, in their order. The removed rows must hold at the solution of the kept ones: if
#' not, the system \eqn{Ax = B} has no solution, and the function stops.
#'
#' All the tests on the inequality constraints are made in orthonormal coordinates of the
#' affine space \eqn{\{Ax = B\}}, each row of \code{G} being normalised within this
#' space, so that the tolerances are distances. A constraint constant on
#' \eqn{\{Ax = B\}} is compared with \code{H} directly: an implicit equality if it holds
#' as an equality, redundant if it holds strictly, the polytope being empty otherwise.
#'
#' Constraint \eqn{i} is redundant if the minimum of \eqn{\langle g_i, x \rangle} under
#' \eqn{Ax = B} and the other inequality constraints is at least \eqn{H_i}, up to
#' \code{tol}, \eqn{g_i} being the \eqn{i}-th row of \code{G}: one linear program per
#' constraint. The constraints are tested in turn, in their order, against those still
#' kept, so that of two identical constraints the first one is removed and the second one
#' kept. A linear program that fails keeps the constraint, with a warning.
#'
#' The tests being made within \eqn{\{Ax = B\}}, they give the same result on the
#' polytope and on its reduction to the coordinates of \eqn{\{Ax = B\}}. The tolerances
#' are absolute, in the units of the unknowns: a polytope much smaller than 1 in some
#' direction should be rescaled. Removing a constraint redundant up to \code{tol} may add
#' to \eqn{\mathcal{P}} a slice of thickness at most \code{tol}.
#'
#' @param A A matrix corresponding to \code{A} in the description of the polytope
#'   \eqn{\mathcal{P}}, or \code{NULL} (the default) if there are no equality constraints.
#' @param B A numeric vector corresponding to \code{B} in the description of the polytope
#'   \eqn{\mathcal{P}}, or \code{NULL} (the default).
#' @param G A matrix corresponding to \code{G} in the description of the polytope
#'   \eqn{\mathcal{P}}.
#' @param H A numeric vector corresponding to \code{H} in the description of the polytope
#'   \eqn{\mathcal{P}}.
#' @param tol A numeric value specifying the tolerance of the redundancy test, as a
#'   distance within \eqn{\{Ax = B\}}.
#'
#' @return A list with eight components; namely:
#' \itemize{
#' \item \code{A} and \code{B}, without the redundant equality constraints (\code{NULL}
#'   if there are no equality constraints left);
#' \item \code{G} and \code{H}, without the redundant constraints and the implicit
#'   equalities;
#' \item \code{implicit}, a logical vector with one entry per row of the input \code{G},
#'   \code{TRUE} for the implicit equalities, removed from \code{G};
#' \item \code{redundant}, a logical vector with one entry per row of the input \code{G},
#'   \code{TRUE} for the redundant constraints, removed from \code{G};
#' \item \code{value}, a numeric vector with one entry per row of the input \code{G}: for
#'   an implicit equality \eqn{\langle g_i, x \rangle = b}, the value \eqn{b}, and
#'   \code{NA} for the other rows;
#' \item \code{redundant_eq}, a logical vector with one entry per row of the input
#'   \code{A}, \code{TRUE} for the redundant equality constraints, removed from \code{A}.
#' }
#' @export
#'
#' @examples
#' # The square [-1, 1]^2, with x1 >= -5 (implied by x1 >= -1) and x1 >= -1 written twice
#' G <- rbind(c(1, 0), c(0, 1), c(-1, 0), c(0, -1), c(1, 0), c(1, 0))
#' H <- c(-1, -1, -1, -1, -5, -1)
#' exf <- pol.exfoliate(G = G, H = H)
#' exf$redundant   # the first copy of x1 >= -1, and x1 >= -5
#' exf$G
#'
#' @references J. Telgen,
#' \emph{Identifying redundant constraints and implicit equalities in systems of linear
#' constraints},
#' Management Science \strong{29(10)}, 1209-1222 (1983).
pol.exfoliate <- function(A = NULL, B = NULL, G, H, tol = 1e-9) {
  P <- .pol_check(G, H); G <- P$G; H <- P$H
  E <- .pol_check_eq(A, B, G); A <- E$A; B <- E$B

  # 1. Redundant equalities first: the rows of A must be independent so that the
  #    orthonormal coordinates of {Ax = B} below are well defined, and so that the
  #    callers (the reduction in particular) receive a matrix of full row rank.
  eq <- .pol_eq_independent(A, B)
  A <- eq$A; B <- eq$B

  # 2. Redundant inequalities, and inequalities constant on {Ax = B}, within {Ax = B}.
  #    A zero row of G reads 0 >= H_i; .pol_check() has refused it with H_i > 0, so it
  #    always holds and is redundant. It is set aside here, since it has no direction to
  #    normalise.
  live <- rowSums(G^2) > 0
  #    The origin x0 of {Ax = B} is the least-norm solution computed from the QR
  #    decomposition, not from ginv(): with equalities of very different scales, ginv()
  #    ignores the small ones and x0 would be off {Ax = B}, so that an inequality holding
  #    strictly there could be taken for an implicit equality (see .pol_affine()).
  aff <- .pol_affine(A, B, ncol(G))              # {Ax = B} = {x0 + Z z}
  red <- .pol_redundant(G, H, aff, live, folds = 0L, tol = tol)
  red$redundant[!live] <- TRUE

  list(A = A, B = B, G = G[red$live, , drop = FALSE], H = H[red$live],
       implicit = red$implicit, redundant = red$redundant, value = red$value,
       redundant_eq = eq$redundant_eq)
}


# Independent rows of the equality constraints Ax = B: the rows of A that are linear
# combinations of the previous ones are removed, the first ones being kept in their
# order.
#
# Why these choices:
# - the QR decomposition of t(A) with the limited pivoting of R (LINPACK dqrdc2, the
#   default of qr()) processes the rows of A in their order, and moves to the end a row
#   whose part orthogonal to the previous kept rows is smaller than 1e-7 times its norm.
#   The first `rank` entries of the pivot are therefore the kept rows, in increasing
#   order: the declared equalities are kept rather than those found later, and an
#   equality written twice keeps its first copy. The tolerance is relative to the norm
#   of each row, so that the result does not depend on the scale of the rows; it is the
#   tolerance with which .pol_affine() computes the rank of A, so that both agree on the
#   dimension of {Ax = B};
# - a removed row is a combination of the kept rows, but its right-hand side need not
#   be the same combination of B: then Ax = B has no solution. Each removed row is
#   therefore checked at the least-norm solution x0 of the kept rows (.pol_qr_solve()),
#   with a threshold relative to the size of its terms (B_i, and a_i x0 itself), as in
#   .pol_affine() (.pol_eq_bad()). An incompatible system is an error, not a silent
#   removal;
# - a zero row of A ("0 = B_i") is always removed: it holds if B_i = 0 (up to the
#   threshold), and the system has no solution otherwise.
# Returns A and B without the removed rows (NULL if none is left), and the logical
# vector redundant_eq, one entry per input row.
.pol_eq_independent <- function(A, B) {
  if (length(A) == 0L) return(list(A = NULL, B = NULL, redundant_eq = logical(0)))
  qrA <- qr(t(A))
  keep <- sort(qrA$pivot[seq_len(qrA$rank)])
  redundant_eq <- !(seq_len(nrow(A)) %in% keep)
  # Least-norm solution of the kept rows, from the same decomposition, so that the
  # removed rows are checked at a point that satisfies the kept ones whatever their
  # scales (see .pol_qr_solve(); ginv() would drop a kept row 1e8 times smaller than
  # another one). .pol_affine() computes its origin x0 in the same way.
  x0 <- .pol_qr_solve(qrA, B, ncol(A))
  bad <- .pol_eq_bad(A, B, x0, which(redundant_eq))
  if (length(bad))
    stop("The equality constraints Ax = B have no solution: row(s) ",
         paste(bad, collapse = ", "), " of A contradict the previous ones.")
  if (!length(keep)) return(list(A = NULL, B = NULL, redundant_eq = redundant_eq))
  list(A = A[keep, , drop = FALSE], B = B[keep], redundant_eq = redundant_eq)
}


# Rows of G in the coordinates z of {Ax = B} (x = x0 + Z z, aff from .pol_affine()),
# normalised by their norm within {Ax = B}: g z >= h.
#
# Why these choices:
# - a row g of G acts on {Ax = B} through G Z only: its component along the rows of A is
#   constant there. Dividing by sp = |g Z| makes each row a unit normal within
#   {Ax = B}, so that h and the optima of the linear programs are distances, and the
#   tolerances keep their meaning whatever the scale of the rows, or a large component
#   along A (a row 1e8 (1, 1, 1) + (1, -1, 0) on the simplex x1 + x2 + x3 = 1 is the
#   constraint x1 - x2 >= ., not a nearly constant one);
# - a row whose part within {Ax = B} is at the level of rounding errors, relatively to
#   its full norm s = |g|, is constant on {Ax = B} (const). It is then compared with H
#   directly: it holds as an equality (tight), or strictly, or the polytope is empty.
#   The margin is relative to the size of the terms (H_i, and |g| |x0|), plus `slack`
#   times |g|, `slack` being the distance by which the caller may have moved {Ax = B}
#   when appending equalities known only up to a tolerance;
# - only the rows marked `live` are examined; for the constant rows, and for a zero
#   row, sp is set to 1 to avoid a division by zero (they take no part in the linear
#   programs anyway).
.pol_rows <- function(G, H, aff, live, slack = 0) {
  Gz <- G %*% aff$Z
  hz <- H - as.numeric(G %*% aff$x0)
  sp <- sqrt(rowSums(Gz^2))
  s <- sqrt(rowSums(G^2))
  const <- live & sp <= 1e3 * .Machine$double.eps * s
  margin <- sqrt(.Machine$double.eps) * pmax(1, abs(H), s * sqrt(sum(aff$x0^2))) + slack * s
  if (any(hz[const] > margin[const]))
    stop("The polytope is empty, or too small for the tolerances: an inequality constant ",
         "on {Ax = B} does not hold (rescale it?).")
  tight <- const & hz >= -margin
  sp[const | sp == 0] <- 1
  list(G = Gz / sp, h = hz / sp, sp = sp, const = const, tight = tight)
}


# Redundant inequalities of {x : Ax = B, Gx >= H}, tested within {Ax = B}.
#
# Arguments: aff, the coordinates of {Ax = B} (.pol_affine()); live, the rows of G still
# in the description (the others are ignored); folds, the number of equalities the
# caller appended to A from inequalities known to hold as equalities only up to a
# tolerance, each of which may move {Ax = B} by up to 2 sqrt(.Machine$double.eps); tol,
# the tolerance of the redundancy test, as a distance.
#
# Why each step:
# - the rows constant on {Ax = B} (see .pol_rows()) are settled first, without a linear
#   program: one holding as an equality is an implicit equality, implied by Ax = B, and
#   its value b in g x = b is the constant value of g x on {Ax = B}, g x0; one holding
#   strictly is redundant. Both are removed: a constant row has no direction within
#   {Ax = B}, and would only make the linear programs degenerate;
# - each remaining row i is then tested against the rows still kept: the minimum of
#   g_i z over {g_j z >= h_j, j kept, j != i} is at least h_i - tol if and only if row i
#   is implied by them, up to tol. Testing against the kept rows only, rather than
#   against all the others, matters for duplicates: of two identical rows, the first is
#   found implied by the second and removed, and the second, tested afterwards, is no
#   longer implied by the first, so it is kept. Testing against all the others would
#   remove both, and change the polytope;
# - an unbounded program means that row i cuts the polyhedron of the others: it is kept.
#   An infeasible one means that the kept rows have no common point: the polytope is
#   empty, which is an error. A failed program (numerical trouble, or the time limit of
#   .pol_lp()) gives no answer: the row is kept, which is always safe since it does not
#   change the polytope, and a single warning counts them;
# - the programs are solved in the z coordinates with normalised rows, so that tol is a
#   distance within {Ax = B}, whatever the scale of the rows.
# Returns the logical vectors live, implicit and redundant, and the numeric vector value
# (NA except for the implicit equalities), all indexed on the rows of G.
.pol_redundant <- function(G, H, aff, live, folds = 0L, tol = 1e-9) {
  eps <- 2 * sqrt(.Machine$double.eps)
  implicit <- logical(nrow(G)); redundant <- logical(nrow(G))
  value <- rep(NA_real_, nrow(G))
  rz <- .pol_rows(G, H, aff, live, slack = folds * eps)
  implicit[rz$tight] <- TRUE
  value[rz$tight] <- as.numeric(G[rz$tight, , drop = FALSE] %*% aff$x0)
  redundant[rz$const & !rz$tight] <- TRUE
  live[rz$const] <- FALSE
  failed <- 0L
  for (i in which(live)) {
    idx <- setdiff(which(live), i)
    if (!length(idx)) next                       # a single row is never implied
    sol <- .pol_lp(rz$G[i, ], rz$G[idx, , drop = FALSE], rz$h[idx])
    if (sol$status == "optimal") {
      if (sol$optimum >= rz$h[i] - tol) { live[i] <- FALSE; redundant[i] <- TRUE }
    } else if (sol$status == "infeasible") {
      stop("The polytope is empty: its inequality constraints have no common point ",
           "on {Ax = B}.")
    } else if (sol$status != "unbounded") failed <- failed + 1L
  }
  if (failed > 0L)
    warning(failed, " linear program(s) failed: the corresponding constraints are kept.")
  list(live = live, implicit = implicit, redundant = redundant, value = value)
}
