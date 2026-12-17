# Exfoliation of a polytope {x in R^n : Ax = B, Gx >= H}: cleaning its description
# without changing the polytope. This file holds the matrix function pol.exfoliate() and
# its internal steps, in the order in which pol.exfoliate() applies them:
# - .pol_eq_independent(): the equalities that are linear combinations of the previous
#   ones are removed;
# - .pol_implicit(): the inequalities that hold as equalities on the whole polytope (the
#   implicit equalities) are moved to the equalities, one at a time;
# - .pol_redundant(): the inequalities implied by the others are removed.
# .pol_rows() gives the rows of G in orthonormal coordinates of {Ax = B}, normalised, for
# the last two. The function works on matrices only and keeps no record; the record of a
# lim object (R/lim_trace.R) is updated by the functions that call it on a lim object.

#' Exfoliate a polytope: implicit equalities and redundant constraints
#'
#' The function \code{pol.exfoliate()} cleans the description of a given polytope
#' \eqn{\mathcal{P}= \{ x \in \mathbb{R}^n: Ax = B, Gx \geq H \}}, the equality constraints
#' being optional, without changing the polytope, up to the tolerances given below:
#' \enumerate{
#' \item the redundant equality constraints, that is, the rows of \code{A} that are linear
#'   combinations of the previous rows, are removed;
#' \item the implicit equalities, that is, the inequality constraints holding as
#'   equalities on the whole of \eqn{\mathcal{P}}, are moved from \code{G} to \code{A};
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
#' Constraint \eqn{i} is an implicit equality if its gap, the largest distance from a
#' point of \eqn{\mathcal{P}} to its hyperplane \eqn{\langle g_i, x \rangle = H_i}
#' within \eqn{\{Ax = B\}}, is zero, \eqn{g_i} being the \eqn{i}-th row of \code{G}.
#' There is none when \eqn{\mathcal{P}} contains a ball of \eqn{\{Ax = B\}} of radius
#' larger than \eqn{\varepsilon} = \code{2 * sqrt(.Machine$double.eps)}, twice the
#' threshold of \code{\link{pol.center}()}, which one linear program checks. Otherwise,
#' one linear program per constraint gives its gap, and the constraint of smallest gap,
#' if at most \eqn{2\varepsilon}, is moved to \code{A}, with the middle of the range of
#' \eqn{\langle g_i, x \rangle} over \eqn{\mathcal{P}} as value (\eqn{H_i} itself for a
#' gap at the level of rounding errors). The gaps of the other constraints change with
#' \eqn{\{Ax = B\}}: they are computed again, one implicit equality being moved at a
#' time, until \eqn{\mathcal{P}} contains such a ball. A polytope of Chebyshev radius at
#' most \eqn{\varepsilon} without a constraint of gap at most \eqn{2\varepsilon} is
#' refused: it should be rescaled.
#'
#' Constraint \eqn{i} is redundant if the minimum of \eqn{\langle g_i, x \rangle} under
#' \eqn{Ax = B} and the other inequality constraints is at least \eqn{H_i}, up to
#' \code{tol}: one linear program per constraint. The constraints are tested in turn, in
#' their order, against those still kept, so that of two identical constraints the first
#' one is removed and the second one kept. A linear program that fails keeps the
#' constraint, with a warning.
#'
#' The tests being made within \eqn{\{Ax = B\}}, they give the same result on the
#' polytope and on its reduction to the coordinates of \eqn{\{Ax = B\}}. The tolerances
#' are absolute, in the units of the unknowns: a polytope much smaller than 1 in some
#' direction should be rescaled. Moving a constraint of nonzero gap to \code{A} keeps a
#' slice of \eqn{\mathcal{P}} only, and removing a constraint redundant up to \code{tol}
#' may add to \eqn{\mathcal{P}} a slice of thickness at most \code{tol}.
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
#' \item \code{A} and \code{B}, without the redundant equality constraints, and with the
#'   implicit equalities that are not implied by them appended at the end, in the order
#'   in which they are found (\code{NULL} if there are no equality constraints at all);
#' \item \code{G} and \code{H}, without the implicit equalities and the redundant
#'   constraints;
#' \item \code{implicit}, a logical vector with one entry per row of the input \code{G},
#'   \code{TRUE} for the implicit equalities, removed from \code{G} (and appended to
#'   \code{A} unless implied by it);
#' \item \code{redundant}, a logical vector with one entry per row of the input \code{G},
#'   \code{TRUE} for the redundant constraints, removed from \code{G};
#' \item \code{value}, a numeric vector with one entry per row of the input \code{G}: for
#'   an implicit equality \eqn{\langle g_i, x \rangle = b}, the value \eqn{b}, and
#'   \code{NA} for the other rows;
#' \item \code{redundant_eq}, a logical vector with one entry per row of the input
#'   \code{A}, \code{TRUE} for the redundant equality constraints, removed from \code{A}.
#' }
#' The list has the attribute \code{implicit_rows}, an integer vector: the indices, in
#' the input \code{G}, of the rows appended to \code{A}, in the order of the appended
#' rows of \code{A}.
#' @seealso \code{\link{lim.exfoliate}()}, which applies this function to a \code{lim}
#'   object at any stage of the pre-processing, and records the result.
#' @importFrom MASS Null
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
#' # The segment [0, 1] x {0}, its equality x2 = 0 written as x2 >= 0 and -x2 >= 0
#' G <- rbind(c(1, 0), c(-1, 0), c(0, 1), c(0, -1))
#' exf <- pol.exfoliate(G = G, H = c(0, -1, 0, 0))
#' exf$implicit    # both halves of x2 = 0
#' exf$A           # x2 = 0 once, A keeping full row rank
#' attr(exf, "implicit_rows")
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
  #    callers (the reduction in particular) receive a matrix of full row rank. The
  #    implicit equalities appended in step 2 keep it so, each of them lowering the
  #    dimension of {Ax = B} by one.
  eq <- .pol_eq_independent(A, B)

  # A zero row of G reads 0 >= H_i; .pol_check() has refused it with H_i > 0, so it
  # always holds and is redundant. It is set aside from the start, since it has no
  # direction to normalise.
  live <- rowSums(G^2) > 0

  # 2. Implicit equalities, before the redundancy test. On a flat polytope, the rows are
  #    normalised within the wrong space: a row almost along the hidden equality looks
  #    nearly constant, and the distances measured by the redundancy test do not reflect
  #    the polytope (with x2 = 0 hidden as two inequalities, x1 + 1e8 x2 >= 0.05 is,
  #    within R^2, a nearly tight constraint of direction almost (0, 1); within x2 = 0,
  #    it is the bound x1 >= 0.05, which makes x1 >= 0 redundant). Every linear program
  #    is degenerate as well, the whole polytope lying on the boundary. Once the
  #    implicit equalities are in A, the polytope contains a ball of {Ax = B}, and the
  #    test of step 3 is made in the right space.
  imp <- .pol_implicit(eq$A, eq$B, G, H, live = live)

  # 3. Redundant inequalities, and inequalities constant on {Ax = B}, within the
  #    {Ax = B} completed by step 2. `folds` tells .pol_redundant() by how much the
  #    appended equalities may have moved {Ax = B}, which widens its margin for the rows
  #    found constant there.
  red <- .pol_redundant(G, H, imp$aff, imp$live, folds = imp$folds, tol = tol)

  # Each row is settled by one step only (a row removed by a step is no longer live in
  # the next), so the vectors of the two steps are merged without conflict.
  implicit <- imp$implicit | red$implicit
  redundant <- imp$redundant | red$redundant
  redundant[!live] <- TRUE
  value <- ifelse(imp$implicit, imp$value, red$value)

  out <- list(A = imp$A, B = imp$B, G = G[red$live, , drop = FALSE], H = H[red$live],
              implicit = implicit, redundant = redundant, value = value,
              redundant_eq = eq$redundant_eq)
  # The rows of G appended to A, so that a caller keeping a record (lim.exfoliate())
  # can relate each new row of A to the constraint it comes from.
  attr(out, "implicit_rows") <- imp$rows
  out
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


# Implicit equalities of {x : Ax = B, Gx >= H}: the inequalities that hold as
# equalities on the whole polytope, moved to the equalities one at a time.
#
# Arguments: A and B with independent rows (.pol_eq_independent()), or NULL; G and H;
# live, the rows of G to examine (the others, zero rows for instance, are ignored).
#
# Why each step:
# - the polytope has an implicit equality if and only if it is flat within {Ax = B},
#   that is, if it contains no ball of {Ax = B}. One linear program, the Chebyshev
#   radius (maximise r subject to g_i z - r >= h_i, the rows being unit normals within
#   {Ax = B}), checks it: a radius above eps means that no inequality holds as an
#   equality, and the search stops. eps = 2 sqrt(.Machine$double.eps) is twice the
#   threshold of pol.center(), so that the exfoliated polytope has, in exact arithmetic,
#   an interior point for pol.center();
# - otherwise, the gap of each live row, the largest distance from a point of the
#   polytope to its hyperplane (max g_i z - h_i, one linear program per row), says how
#   far it is from holding as an equality: an implicit equality has a gap of zero.
#   Below the tolerance of the solver the gap may come out slightly negative, hence its
#   absolute value. A program that fails or is unbounded gives an infinite gap, so the
#   row is never chosen;
# - only the row of smallest gap is moved, and the gaps are then computed again. Moving
#   all the rows of small gap at once would be wrong: within the flat polytope a row
#   can look nearly tight only because it is almost along the hidden equality (in
#   x2 = 0 hidden as x2 >= 0 and -x2 >= 0, the row x1 + 1e8 x2 >= 0.05 has a gap of
#   about 1e-8 within R^2); once x2 = 0 is in A, the same row is the bound x1 >= 0.05,
#   with a gap of 0.95, and it must stay an inequality. Of the two halves of a hidden
#   equality, the second becomes constant on the new {Ax = B}, and .pol_rows() settles
#   it as implied by A, without appending it again: A keeps full row rank;
# - a polytope of radius at most eps whose smallest gap is above 2 eps is neither
#   full-dimensional nor flat for the tolerances: it is too small, and it is refused
#   with a message rather than given a wrong dimension. This also bounds the time: each
#   pass either stops or moves one row, so there are at most min(n, nrow(G)) passes;
# - the value b of the appended equality g_i x = b is H_i when the gap is at the level
#   of rounding errors (relatively to h_i), so that an exact equality written as two
#   inequalities is appended exactly. Otherwise it is the middle of the range of g_i x
#   over the polytope (one more linear program for its minimum): the slice kept is then
#   at the same distance, at most half the gap, from both ends of the range, rather than
#   on one face of a polytope that may only be thin;
# - {Ax = B} is updated without recomputing it from A: the new row restricted to the
#   current {Ax = B} has unit normal u (in z), and the new affine space is the
#   hyperplane u z = c0 of the old one. x0 moves to the point of that hyperplane closest
#   to it, and Z becomes Z times an orthonormal basis of the orthogonal of u (MASS::Null
#   of a nonzero vector, which has rank 1, so its rank-0 branch, see .pol_affine(), is
#   never reached). Orthonormality is kept, so the tolerances are still distances;
# - `folds` counts the appended equalities. Each one holds on the polytope only up to
#   its gap, at most 2 eps, so it may move {Ax = B} by up to 2 eps; .pol_rows() adds
#   folds * 2 eps to its margin for the rows found constant afterwards (the count is
#   kept simple, an exact equality being counted as well, which only widens the margin);
# - when the radius is above eps, x0 is moved to the Chebyshev center: the linear
#   programs of the redundancy test that follows then start from an interior point.
# Returns A and B completed (NULL if there are no equalities at all); the logical
# vectors implicit and redundant (rows settled here: appended to A, or found constant on
# {Ax = B} while doing so), the numeric vector value (b for the implicit equalities, NA
# otherwise) and the logical vector live (the rows left to the redundancy test), all
# indexed on the rows of G; rows, the indices of the rows of G appended to A, in order;
# aff, the coordinates of the final {Ax = B}; and folds.
.pol_implicit <- function(A, B, G, H, live = rowSums(G^2) > 0) {
  eps <- 2 * sqrt(.Machine$double.eps)
  implicit <- logical(nrow(G)); redundant <- logical(nrow(G))
  value <- rep(NA_real_, nrow(G))
  rows <- integer(0)
  aff <- .pol_affine(A, B, ncol(G))              # {Ax = B} = {x0 + Z z}
  folds <- 0L                                    # implicit equalities appended so far

  repeat {
    # Rows constant on the current {Ax = B}: settled without a linear program, as in
    # .pol_redundant(). A tight one is implied by A, with the constant value g x0.
    rz <- .pol_rows(G, H, aff, live, slack = folds * eps)
    implicit[rz$tight] <- TRUE
    value[rz$tight] <- as.numeric(G[rz$tight, , drop = FALSE] %*% aff$x0)
    redundant[rz$const & !rz$tight] <- TRUE
    live[rz$const] <- FALSE
    # Nothing left to move: no live row, or {Ax = B} is a single point.
    if (!any(live) || ncol(aff$Z) == 0L) break

    # Chebyshev radius within {Ax = B}: the variables are z (free) and r (>= 0).
    rad <- .pol_lp(c(numeric(ncol(aff$Z)), 1), cbind(rz$G[live, , drop = FALSE], -1),
                   rz$h[live], max = TRUE, free = ncol(aff$Z))
    if (rad$status == "infeasible")
      stop("The polytope is empty: its inequality constraints have no common point on ",
           "{Ax = B} (or it is too small for the tolerances of the solver: rescale it).")
    # An unbounded radius: the polyhedron contains balls of every radius, so it is not
    # flat, and no inequality holds as an equality.
    if (rad$status == "unbounded") break
    if (rad$status != "optimal")
      stop("A linear program failed; the polytope may be too small: rescale it.")
    if (rad$optimum > eps) {
      # Not flat: the origin is moved to the Chebyshev center, so that the linear
      # programs of the redundancy test start inside.
      aff$x0 <- aff$x0 + as.numeric(aff$Z %*% rad$solution[seq_len(ncol(aff$Z))])
      break
    }

    # Flat: the gap of each live row (see above); top keeps the maximum of g_i z, used
    # for the middle of the range.
    top <- gap <- rep(Inf, nrow(G))
    for (i in which(live)) {
      hi <- .pol_lp(rz$G[i, ], rz$G[live, , drop = FALSE], rz$h[live], max = TRUE)
      if (hi$status == "optimal") { top[i] <- hi$optimum; gap[i] <- abs(hi$optimum - rz$h[i]) }
    }
    i <- which.min(gap)
    if (gap[i] > 2 * eps)
      stop("No interior point found: the Chebyshev radius of the polytope within {Ax = B} is ",
           signif(rad$optimum, 3), ", at most ", signif(eps, 2), ", and no inequality ",
           "constraint is within ", signif(2 * eps, 2), " of an implicit equality: rescale it.")

    # Value b of the equality g_i x = b (see above). In x, b = g_i x0 + sp_i t, t the
    # value of the normalised row in z.
    if (gap[i] <= 1e3 * .Machine$double.eps * max(1, abs(rz$h[i]))) {
      b <- H[i]
    } else {
      lo <- .pol_lp(rz$G[i, ], rz$G[live, , drop = FALSE], rz$h[live])
      if (lo$status != "optimal")
        stop("A linear program failed; the polytope may be too small: rescale it.")
      b <- as.numeric(G[i, ] %*% aff$x0) + rz$sp[i] * (top[i] + lo$optimum) / 2
    }

    # Row i moved to A, in its original form (G[i, ], b), so that A stays readable in the
    # units of the model.
    implicit[i] <- TRUE; value[i] <- b; live[i] <- FALSE
    rows <- c(rows, i)
    A <- rbind(A, G[i, ]); B <- c(B, b); folds <- folds + 1L
    # New {Ax = B}: the hyperplane u z = c0 of the old one (see above).
    u <- as.numeric(G[i, ] %*% aff$Z) / rz$sp[i]  # unit normal within {Ax = B}
    c0 <- (b - as.numeric(G[i, ] %*% aff$x0)) / rz$sp[i]
    aff$x0 <- aff$x0 + as.numeric(aff$Z %*% (c0 * u))
    aff$Z <- aff$Z %*% Null(u)
  }

  list(A = A, B = B, implicit = implicit, redundant = redundant, value = value,
       live = live, rows = rows, aff = aff, folds = folds)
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
