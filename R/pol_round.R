# Rounding of a polytope, the third pre-processing step, with the exfoliation
# (lim.exfoliate()) and the reduction (lim.redpol()).
#
# Why round. The random walks of rlim() (billiard walk, hit-and-run) mix slowly in a
# skinny polytope: their steps are limited by the narrowest directions, so that a
# polytope 40 times longer than wide needs far more steps than a ball to be crossed. An
# affine change of coordinates x = x0 + Z y that makes the polytope close to isotropic
# removes this dependence, and, being affine, maps a uniform sample of the rounded
# polytope onto a uniform sample of the original one (red2full()).
#
# Which change of coordinates. The Dikin ellipsoid at the analytic center x0, defined by
# the Hessian M of the log-barrier, lies inside the polytope and, up to a factor of the
# order of the number of constraints, contains it. Mapping it onto the unit ball needs
# one analytic center (Newton iterations, pol.center()) and one eigendecomposition, with
# no linear program and no sampling: it is cheap and deterministic, so that the same
# model is always rounded the same way.
#
# Where it applies. The rounding needs a polytope of full dimension (no equality
# constraint: see .lim_check_reduced() in R/pol_utils.R). The default order, chosen on
# 16/10/2026, is exfoliate, reduce, round: redundant constraints distort the ellipsoid
# (each one adds a term to M), so that they are best removed before. The rounding never
# removes a constraint: it only changes coordinates, and the rows of G keep their order,
# as the record of the pre-processing (R/lim_trace.R) assumes.

#' Round a polytope
#'
#' The functions \code{pol.round()} and \code{lim.round()} round a given polytope
#' \eqn{\mathcal{P}= \{ x \in \mathbb{R}^n: Gx \geq H \}}: they apply to it the affine change
#' of coordinates \eqn{x = x_0 + Z y} that maps the Dikin ellipsoid at its analytic center
#' \eqn{x_0} onto the unit ball, so that the rounded polytope is close to isotropic.
#'
#' The Dikin ellipsoid at \eqn{x_0} is \eqn{\{x : (x - x_0)^\top M (x - x_0) \leq 1\}},
#' with \eqn{M = \sum_i g_i g_i^\top / (\langle g_i, x_0 \rangle - H_i)^2}, \eqn{g_i} being
#' the \eqn{i}-th row of \code{G}, and \eqn{Z = M^{-1/2}}. Zero rows of \code{G} play no
#' part in \eqn{M}. The change of coordinates being affine, \code{\link{red2full}()} maps a
#' uniform sample of the rounded polytope onto a uniform sample of \eqn{\mathcal{P}}.
#'
#' The polytope must have full dimension: \code{lim.round()} refuses an object with
#' equality constraints, which has to be reduced first by \code{\link{lim.redpol}()}.
#' Redundant constraints distort the ellipsoid, so that the default pre-processing of
#' \code{\link{rlim}()} rounds last, after the exfoliation by
#' \code{\link{lim.exfoliate}()} and the reduction. The rounding may also be applied to a
#' raw \code{lim} object without equality constraints, or before the exfoliation.
#'
#' @param G A matrix corresponding to \code{G} in the description of the polytope \eqn{\mathcal{P}}.
#' @param H A numeric vector corresponding to \code{H} in the description of the polytope \eqn{\mathcal{P}}.
#'
#' @return For \code{pol.round()}, a list with four components; namely:
#' \itemize{
#' \item \code{G} and \code{H}, describing the rounded polytope
#' \eqn{\{ y : GZy \geq H - Gx_0 \}};
#' \item \code{x0} and \code{Z}, the change of coordinates \eqn{x = x_0 + Z y}.
#' }
#' For \code{lim.round()}, \code{lim} with these four components replaced. When \code{lim}
#' already carries a change of coordinates (it was reduced by \code{\link{lim.redpol}()},
#' or rounded before), \code{x0} and \code{Z} are composed with it, so that
#' \code{\link{red2full}()} maps the rounded polytope onto the unknowns of the model,
#' with its equality constraints. Its record \code{preprocess} (see
#' \code{\link{lim.trace}()}) is created if needed and gains the step \code{"round"};
#' no constraint is removed, and the rows of \code{G} keep their order.
#' @export
#'
#' @examples
#' # A 40:1 rectangle, rotated: after rounding, its Dikin ellipsoid is the unit ball
#' R <- matrix(c(cos(0.6), -sin(0.6), sin(0.6), cos(0.6)), 2)
#' G <- rbind(c(-1, 0), c(0, -1), c(1, 0), c(0, 1)) %*% t(R)
#' H <- c(-40, -1, -40, -1)
#' rnd <- pol.round(G, H)
#' crossprod(rnd$G, rnd$G / rnd$H^2)     # the identity
#'
#' # The default pre-processing of a lim object, step by step
#' DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
#' rnd <- lim.round(lim.redpol(lim.exfoliate(df2lim(DF))))
#' lim.trace(rnd)
#'
#' @rdname pol.round
#' @references I. I. Dikin,
#' \emph{Iterative solution of problems of linear and quadratic programming},
#' Soviet Mathematics Doklady \strong{8}, 674-675 (1967).
pol.round <- function(G, H) {
  # Same checks as every pre-processing function (matrices, matching dimensions, finite
  # entries, no row 0 >= H with H > 0).
  P <- .pol_check(G, H); G <- P$G; H <- P$H

  # 1. The analytic center, the maximiser of sum_i log(g_i x - H_i). It is strictly
  #    interior, so that every gap d_i = g_i x0 - H_i of a nonzero row is positive and M
  #    below is well defined. pol.center() stops on a flat polytope (no interior point),
  #    which has no Dikin ellipsoid of full dimension.
  x0 <- pol.center(G = G, H = H, type = "analytic")
  d <- as.numeric(G %*% x0) - H

  # 2. M = sum_i g_i g_i^T / d_i^2, the Hessian of the log-barrier at x0. A zero row of G
  #    (0 >= H_i, H_i <= 0, always true) has no direction and adds nothing to M; it is
  #    left out explicitly because its gap -H_i may be 0, and 0 / 0 would spoil M. M is
  #    positive definite as soon as the polytope is bounded, which pol.center() needs.
  #    The product G^T (G / d^2) builds M without forming the k matrices g_i g_i^T.
  nz <- rowSums(G != 0) > 0
  e <- eigen(crossprod(G[nz, , drop = FALSE], G[nz, , drop = FALSE] / d[nz]^2),
             symmetric = TRUE)

  # 3. Z = M^(-1/2), symmetric, from the eigendecomposition M = V diag(lambda) V^T:
  #    Z = V diag(lambda^(-1/2)) V^T. With x = x0 + Z y, (x - x0)^T M (x - x0) = |y|^2, so
  #    that the Dikin ellipsoid becomes the unit ball. The symmetric root is chosen,
  #    rather than a Cholesky factor, so that the axes of y stay close to those of x when
  #    the polytope is already round (Z is then close to a multiple of the identity).
  Z <- e$vectors %*% (t(e$vectors) / sqrt(e$values))

  # 4. The rounded polytope: G (x0 + Z y) >= H reads (G Z) y >= H - G x0 = -d. The rows
  #    keep their order, and the origin y = 0 is the analytic center.
  list(G = G %*% Z, H = -d, x0 = x0, Z = Z)
}


#' @param lim A list with components \code{G} and \code{H}, and possibly \code{x0},
#'   \code{Z} and the record \code{preprocess}, describing a polytope of full dimension:
#'   an object returned by \code{\link{lim.redpol}()}, or a \code{lim} object without
#'   equality constraints. A list with equality constraints (component \code{A}) is
#'   refused.
#' @export
#' @rdname pol.round
lim.round <- function(lim) {
  # A polytope with equalities has no Dikin ellipsoid of full dimension: refuse it, and
  # point to the reduction.
  .lim_check_reduced(lim)

  # The record before this step: the stored one, or the initial one for an object that
  # no step has touched yet. As in lim.exfoliate() and lim.redpol(), a record that no
  # longer matches the current G (an object modified by hand) is refused, rather than
  # carried along with indices that describe other rows.
  trace <- if (is.null(lim$preprocess)) .lim_trace_init(lim) else lim$preprocess
  if (sum(!is.na(trace$G$row)) != NROW(lim$G) || sum(!is.na(trace$A$row)) != 0L)
    stop("The pre-processing record does not match the current G and A of `lim` ",
         "(modified by hand?): remove lim$preprocess to start a new record.", call. = FALSE)

  # The rounding itself, in the current coordinates of the object.
  rnd <- pol.round(G = lim$G, H = lim$H)
  n <- ncol(rnd$Z)
  if (!is.null(lim$Z) && NCOL(lim$Z) != n)
    stop("lim$Z must have one column per column of G.", call. = FALSE)

  # Composition with a previous change of coordinates. The current coordinates were
  # already x = x0_old + Z_old y_old (a reduction, or an earlier rounding), and the
  # rounding writes y_old = x0' + Z' y, hence x = (x0_old + Z_old x0') + (Z_old Z') y:
  # red2full() then maps the rounded polytope directly onto the unknowns of the model.
  # An object with neither x0 nor Z (no equality, never reduced) is in the coordinates of
  # the unknowns, x0_old = 0 and Z_old the identity, so that x0' and Z' are kept as they
  # are. A missing x0 or Z alone is read the same way: a missing Z is the identity, and a
  # missing x0 is the zero vector of the unknowns, whose number is NROW(Z_old) and not n
  # (Z_old is not square after a reduction, n unknowns written with fewer coordinates).
  # An x0 of any other length is refused: R would otherwise recycle it in the sum below,
  # with a mere warning and a wrong translation.
  if (!is.null(lim$x0) || !is.null(lim$Z)) {
    Z_old <- if (is.null(lim$Z)) diag(n) else as.matrix(lim$Z)
    x0_old <- if (is.null(lim$x0)) numeric(NROW(Z_old)) else as.numeric(lim$x0)
    if (length(x0_old) != NROW(Z_old))
      stop("lim$x0 must have one entry per row of lim$Z (one per unknown).", call. = FALSE)
    rnd$x0 <- x0_old + as.numeric(Z_old %*% rnd$x0)
    rnd$Z <- Z_old %*% rnd$Z
  }

  # Record of the step: no row of G is removed and no equality is touched, so only the
  # list of steps changes. The rows of G keep their order and their current indices.
  lim$preprocess <- .lim_trace_update(trace, "round")

  # The updated object: G, H, x0 and Z replaced, every other component (names of the
  # unknowns and of the constraints) kept, as lim.redpol() does.
  lim[c("G", "H", "x0", "Z")] <- rnd[c("G", "H", "x0", "Z")]
  lim
}
