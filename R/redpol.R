# Reduction of a lim object: the polytope {x : Ax = B, Gx >= H} is rewritten in
# coordinates of the affine space {Ax = B}, x = x0 + Z y, as {y : (G Z) y >= H - G x0},
# a polytope of full dimension, which is what the samplers of volesti require.
#
# The reduction is one of the three pre-processing steps, with the exfoliation
# (lim.exfoliate()) and the rounding (lim.round()). The default order, chosen on
# 16/10/2026, is exfoliate, reduce, round, but the steps may be applied in other orders,
# so lim.redpol() accepts an object at any stage: raw, as returned by df2lim(); exfoliated
# (A completed with the implicit equalities); or already reduced or rounded (G and H in
# coordinates y with x = x0 + Z y), possibly given new equalities in these coordinates by
# a later exfoliation. It updates the object it receives, and records the step in the
# pre-processing record (R/lim_trace.R).
#
# Steps, in order (the comments in the body explain why each one is needed):
# 1. the equalities that are linear combinations of the previous ones are removed
#    (.pol_eq_independent(), R/pol_exfoliate.R);
# 2. if test = TRUE, the inequalities that hold as equalities on the whole polytope (the
#    implicit equalities) are moved to the equalities (.pol_implicit());
# 3. the inequalities constant on {Ax = B} are removed: implicit equalities implied by A
#    if they hold as equalities, redundant otherwise;
# 4. the reference point x0 is a Chebyshev center of the polytope (pol.center());
# 5. Z is an orthonormal basis of the kernel of A, the identity without A;
# 6. G and H are written in the coordinates y, with the historical cleaning of the
#    entries below sqrt(.Machine$double.eps);
# 7. x0 and Z are composed with those of a previous reduction or rounding, so that
#    x = x0 + Z y always maps the current polytope to the unknowns of the model.

#' Projection of full polytope into the reduced polytope
#'
#' The function \code{lim.redpol()} takes as input a polytope and returns its projection
#' into the non-empty reduced polytope. Precisely, taking the polytope
#' \eqn{\mathcal{P}= \{ x \in \mathbb{R}^n: Ax = B, Gx \geq H \}} as input, the function
#' returns the \code{lim} object updated with
#' \itemize{
#' \item the matrix \code{Z}, an orthonormal basis of the right null space of \code{A},
#'   and \eqn{x_0}, a Chebyshev center of \eqn{\mathcal{P}} (see
#'   \code{\link{pol.center}()}), used for the reduction: every point of
#'   \eqn{\{Ax = B\}} reads \eqn{x = x_0 + Z y};
#' \item the matrix \eqn{G'=GZ} and the vector \eqn{H'=H-Gx_0} describing the reduced
#'   polytope \eqn{\mathcal{P'}= \{ y \in \mathbb{R}^{n-k}: G'y \geq H'\}}, with
#'   \eqn{k} the rank of \code{A}. The origin is a Chebyshev center of
#'   \eqn{\mathcal{P'}}, hence strictly interior.
#'  }
#'
#' Before the change of coordinates, the description is prepared so that the reduced
#' polytope is of full dimension and has no constant constraint:
#' \enumerate{
#' \item the equality constraints that are linear combinations of the previous ones are
#'   removed, so that \code{A} has full row rank;
#' \item if \code{test} is \code{TRUE} (the default), the implicit equalities, that is,
#'   the inequality constraints holding as equalities on the whole of
#'   \eqn{\mathcal{P}}, are moved from \code{G} to \code{A}, one at a time, as by
#'   \code{\link{pol.exfoliate}()}. This finds every hidden equality, a fixed
#'   combination of unknowns (\eqn{x_1 + x_2 = 1} forced by the inequalities) as well as
#'   a fixed unknown;
#' \item the inequality constraints constant on \eqn{\{Ax = B\}} (in particular the zero
#'   rows of \code{G}) are removed: they would be zero rows of \eqn{G'}. Those holding
#'   as equalities are implicit equalities, implied by \eqn{Ax = B}; the others are
#'   redundant.
#' }
#' The redundant inequality constraints that are not constant on \eqn{\{Ax = B\}} are
#' kept: removing them is the task of \code{\link{lim.exfoliate}()}, the first step of
#' the default pre-processing (exfoliate, reduce, round).
#'
#' The object may be at any stage of the pre-processing: raw, as returned by
#' \code{\link{df2lim}()}; exfoliated; or already reduced or rounded, described by
#' \code{G} and \code{H} in coordinates \eqn{y} with \eqn{x = x_0 + Z y}, possibly with
#' equality constraints in these coordinates (added by \code{\link{lim.exfoliate}()} to
#' a reduced polytope found flat). The new change of coordinates is then composed with
#' the previous one, so that \code{x0} and \code{Z} always map the reduced polytope to the
#' unknowns of the model. Without equality constraints (and none found by \code{test}),
#' \code{Z} is the identity, and the reduction only moves the origin to a Chebyshev
#' center.
#'
#' The record of the pre-processing, returned by \code{\link{lim.trace}()}, is created if
#' needed and updated with the step \code{"reduce"}: the implicit equalities found by
#' \code{test}, the redundant equalities, the constant inequalities removed, and the
#' equalities absorbed into \code{x0} and \code{Z} (status \code{"kept"}, without a
#' current row).
#'
#' The entries of \code{Z}, \eqn{G'} and \eqn{H'} smaller than
#' \code{sqrt(.Machine$double.eps)} in absolute value are set to zero, as in the first
#' versions of the package.
#'
#'  The function \code{full2red()} (resp. \code{red2full()}) turns a sample of points inside the full polytope \eqn{\mathcal{P}} (resp. inside the reduced polytope \eqn{\mathcal{P'}})
#'  into the sample of corresponding points inside the reduced polytope \eqn{\mathcal{P'}} (resp. the full polytope \eqn{\mathcal{P}}).
#'
#'
#' @param lim A list with components \code{G} and \code{H}, and possibly \code{A},
#'   \code{B}, \code{x0}, \code{Z} and the record \code{preprocess}: a \code{lim} object,
#'   as returned by \code{\link{df2lim}()}, or an object returned by one of the
#'   pre-processing functions.
#' @param test A boolean; if \code{TRUE} (the default), the implicit equalities hidden in
#'   the inequality constraints are moved to the equality constraints before the
#'   reduction. With \code{FALSE}, a polytope with such an equality has no interior point
#'   within \eqn{\{Ax = B\}}, and the function stops (apply \code{\link{lim.exfoliate}()}
#'   first). In the first versions of the package, \code{test = TRUE} only looked for
#'   the unknowns of range zero (\code{\link{pol.ranges}()}), which missed a fixed
#'   combination of unknowns.
#'
#' @return \code{lim}, updated: the components
#' \itemize{
#'   \item \code{G} and \code{H}, the reduced polytope \eqn{G'y \geq H'}, without the
#'     constraints constant on \eqn{\{Ax = B\}};
#'   \item \code{x0} and \code{Z}, the change of coordinates \eqn{x = x_0 + Z y} to the
#'     unknowns of the model (composed with the previous one, if any);
#'   \item \code{preprocess}, the record of the pre-processing (see
#'     \code{\link{lim.trace}()});
#' }
#' are set, and \code{A} and \code{B} are removed. The other components (names and
#' numbers of the declared constraints, for instance) are left unchanged.
#'
#' @rdname lim.redpol
#' @importFrom MASS Null
#' @seealso \code{\link{lim.exfoliate}()} and \code{\link{lim.trace}()}.
#' @export
#'
#' @examples
#' DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
#' BOWF <- df2lim(DF)
#' BOWFred <- lim.redpol(BOWF)
#' dim(BOWFred$G)
#' lim.trace(BOWFred)
#'
#' # x1 + x2 + x3 + x4 = 2, x1 + x2 >= 1, x3 + x4 >= 1 and 0 <= x <= 1 force
#' # x1 + x2 = 1, which test = TRUE finds: the reduced polytope is of dimension 2
#' lim <- list(A = matrix(1, 1, 4), B = 2,
#'             G = rbind(c(1, 1, 0, 0), c(0, 0, 1, 1), diag(4), -diag(4)),
#'             H = c(1, 1, rep(0, 4), rep(-1, 4)))
#' red <- lim.redpol(lim)
#' ncol(red$G)
#' lim.trace(red)$G
lim.redpol <- function(lim, test = TRUE) {
  if (!is.list(lim) || is.null(lim$G) || is.null(lim$H))
    stop("`lim` must be a list with components G and H.", call. = FALSE)

  # The record before this step: the stored one, or the initial one for an object that
  # no step has touched yet. As in lim.exfoliate(), a record that no longer matches the
  # current G and A (an object modified by hand) is refused, rather than updated with
  # statuses attached to the wrong constraints.
  trace <- if (is.null(lim$preprocess)) .lim_trace_init(lim) else lim$preprocess
  mA <- if (length(lim$A) == 0L) 0L else NROW(lim$A)
  if (sum(!is.na(trace$G$row)) != NROW(lim$G) || sum(!is.na(trace$A$row)) != mA)
    stop("The pre-processing record does not match the current G and A of `lim` ",
         "(modified by hand?): remove lim$preprocess to start a new record.", call. = FALSE)

  # Same checks as every pre-processing function: matrices, matching dimensions, finite
  # entries, no row 0 >= H with H > 0; an empty A becomes NULL. Everything below is done
  # in the current coordinates of the object (the unknowns for a raw object, y for an
  # object already reduced or rounded); step 7 composes the result with x0 and Z.
  P <- .pol_check(lim$G, lim$H); G <- P$G; H <- P$H
  E <- .pol_check_eq(lim$A, lim$B, G); A <- E$A; B <- E$B
  n <- ncol(G)
  eps <- 2 * sqrt(.Machine$double.eps)            # flatness threshold of .pol_implicit()
  # A previous change of coordinates must act on the current coordinates.
  if (!is.null(lim$Z) && NCOL(lim$Z) != n)
    stop("lim$Z must have one column per column of G.", call. = FALSE)

  # 1. Independent equalities. Z below is computed from A, and its number of columns is
  #    the dimension of the reduced polytope only if A has full row rank: an equality
  #    declared twice, or implied by the others, is removed here (the first rows are
  #    kept, in their order, and an incompatible system stops). .pol_implicit() also
  #    expects independent rows, since it appends to A one new direction at a time.
  eq <- .pol_eq_independent(A, B)

  # A zero row of G reads 0 >= H, H <= 0 (.pol_check() refused H > 0): it always holds,
  # has no direction, and is redundant, as in pol.exfoliate(). It takes part in no test.
  live <- rowSums(G^2) > 0

  # 2. Implicit equalities (test = TRUE). An inequality holding as an equality on the
  #    whole polytope makes it flat within {Ax = B}: the reduced polytope would then have
  #    no interior point, the Chebyshev center of step 4 would not exist, and a sampler
  #    would work in a space of the wrong dimension. .pol_implicit() moves them to A,
  #    one at a time, the closest first (see R/pol_exfoliate.R for why one at a time).
  #    It replaces the former test, which looked for unknowns of range zero with
  #    pol.ranges() (2n linear programs) and did not see a fixed combination of unknowns
  #    such as x1 + x2 = 1. With test = FALSE nothing is moved, and a flat polytope is
  #    refused at step 4.
  if (test) {
    imp <- .pol_implicit(eq$A, eq$B, G, H, live = live)
  } else {
    k <- nrow(G)
    imp <- list(A = eq$A, B = eq$B, implicit = logical(k), redundant = logical(k),
                value = rep(NA_real_, k), live = live, rows = integer(0), folds = 0L)
  }
  A <- imp$A; B <- imp$B

  # 3. Inequalities constant on {Ax = B}: g Z = 0, up to rounding errors relative to |g|
  #    (.pol_rows(), the same test as the exfoliation, so that both steps agree on which
  #    rows are constant). They would become zero rows of G Z, which carry no direction:
  #    a tight one (g x = H on the whole of {Ax = B}) is an implicit equality implied by
  #    A, a strict one is redundant, and both are removed, so that the reduced polytope
  #    has no zero row. With test = TRUE, .pol_implicit() has already settled the rows
  #    constant on its final {Ax = B}, which is this one: they are no longer live. The
  #    margin is widened by the equalities that .pol_implicit() appended, each known
  #    only up to the flatness threshold.
  aff <- .pol_affine(A, B, n)
  rz <- .pol_rows(G, H, aff, imp$live, slack = imp$folds * eps)
  implicit <- imp$implicit | rz$tight
  value <- imp$value
  value[rz$tight] <- as.numeric(G[rz$tight, , drop = FALSE] %*% aff$x0)
  redundant <- (imp$redundant | (rz$const & !rz$tight) | !live) & !implicit
  keep <- !(implicit | redundant)
  # {Ax = B} reduced to a single point: there is nothing to sample, and no Chebyshev
  # center within a space of dimension 0.
  if (ncol(aff$Z) == 0L)
    stop("The equality constraints fix every unknown: the polytope is a single point.",
         call. = FALSE)
  G <- G[keep, , drop = FALSE]; H <- H[keep]

  # 4. Reference point: a Chebyshev center, the center of the largest ball of {Ax = B}
  #    inside the polytope, by one linear program (pol.center()). It is strictly
  #    interior, so that the origin of the reduced polytope is a Chebyshev center of it:
  #    rlim() can start the walks there, and the reduced polytope keeps its distance to
  #    every face. It replaces the particular solution of limSolve::lsei(), which may lie
  #    on the boundary. pol.center() stops when no ball fits (a flat polytope, with
  #    test = FALSE).
  x0 <- pol.center(A = A, B = B, G = G, H = H, type = "chebyshev")$center

  # 5. Orthonormal basis of the kernel of A: x = x0 + Z y covers {Ax = B} when y covers
  #    R^(n - rank A), and distances in y are distances in x. A has full row rank and no
  #    zero row after step 1, so MASS::Null() does not reach its rank-0 branch (see
  #    .pol_affine()). Without A, {Ax = B} is the whole space, and Z is the identity: the
  #    reduction only moves the origin to the Chebyshev center.
  Z <- if (is.null(A)) diag(n) else Null(t(A))

  # 6. The reduced polytope, (G Z) y >= H - G x0.
  #    The entries below tol in absolute value are set to zero, in Z before the product,
  #    then in G Z and H - G x0, as in the first versions of lim.redpol(). This cleaning
  #    is kept as it is: whether it should stay (it makes Z slightly non-orthonormal,
  #    and may turn small entries of a badly scaled row into zeros) is an open question
  #    of the review of the pre-processing (Q11), not settled yet.
  tol <- sqrt(.Machine$double.eps)
  Z[abs(Z) < tol] <- 0
  g <- G %*% Z
  h <- H - G %*% x0
  g[abs(g) < tol] <- 0
  h[abs(h) < tol] <- 0
  h <- as.numeric(h)

  # 7. Composition with a previous change of coordinates: the current coordinates were
  #    already x = x0_old + Z_old y_old, and y_old = x0 + Z y, hence
  #    x = (x0_old + Z_old x0) + (Z_old Z) y. This happens for an object reduced or
  #    rounded before, to which the exfoliation added equalities in the current
  #    coordinates, or which is only re-centred. Without previous change, x0_old = 0 and
  #    Z_old is the identity.
  if (!is.null(lim$Z) || !is.null(lim$x0)) {
    x0_old <- if (is.null(lim$x0)) numeric(n) else as.numeric(lim$x0)
    Z_old <- if (is.null(lim$Z)) diag(n) else lim$Z
    x0 <- x0_old + as.numeric(Z_old %*% x0)
    Z <- Z_old %*% Z
  }

  # Record of the step, in the indices of the description received (.lim_trace_update()
  # translates them into original rows): the rows of G removed, with their status and,
  # for an implicit equality, the value b of g y = b in the current coordinates; the rows
  # of G appended to A by step 2, in the order of the new rows of A; the redundant
  # equalities of step 1, whose indices among the received rows are the same before and
  # after the appended rows, which come last; and the absorption of every remaining
  # equality into x0 and Z (reduced = TRUE): they stay "kept", without a current row.
  removed <- which(!keep)
  lim$preprocess <- .lim_trace_update(
    trace, "reduce",
    G_removed = removed,
    G_status = ifelse(implicit[removed], "implicit", "redundant"),
    G_value = value[removed],
    A_added = imp$rows,
    A_redundant = which(eq$redundant_eq),
    reduced = TRUE)

  # The updated object, rather than a new list: the components G, H, x0 and Z keep the
  # names they had in the list returned by the first versions, so that red2full(),
  # full2red() and the existing code still work, and the other components of the model
  # (names of the unknowns, of the constraints) are kept. A and B are removed, as for an
  # object without equalities: the reduced polytope has none.
  lim$A <- NULL
  lim$B <- NULL
  lim$G <- g
  lim$H <- h
  lim$x0 <- x0
  lim$Z <- Z
  lim
}


#' @rdname lim.redpol
#' @param sample  A matrix where each row corresponds to a point inside either the full or the reduced polytope.
#' @param x0 A numeric vector of size \eqn{n}, the reference point used during the reduction
#' (returned by \code{lim.redpol()}): a Chebyshev center of the polytope, strictly inside it.
#' @param Z The matrix used during the reduction of the polytope (returned by \code{lim.redpol()}).
#' @export

red2full<- function(sample,x0,Z){
  res<-x0+Z%*%t(sample)
  x<-t(res)
  
  return(x)
}

#' @rdname lim.redpol
#' @export

full2red<- function(sample,x0,Z){
  res<-solve(t(Z)%*%Z)%*%t(Z)%*%(t(sample)-x0)
  return(t(res))

}
