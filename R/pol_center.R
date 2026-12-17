#' Centers of a polytope
#'
#' The functions \code{pol.center()} and \code{lim.center()} compute the Chebyshev center
#' or the analytic center of a given polytope
#' \eqn{\mathcal{P}= \{ x \in \mathbb{R}^n: Ax = B, Gx \geq H \}}, the equality constraints
#' being optional.
#'
#' The Chebyshev center is the center of the largest ball inscribed in \eqn{\mathcal{P}},
#' the ball being taken in the affine space \eqn{\{Ax = B\}}. It is computed by one linear
#' program, and need not be unique. The solver satisfies \eqn{Ax = B} up to its own
#' tolerance only, an error that a row of \code{G} with coefficients of very different
#' sizes amplifies: beyond rounding errors, the point is projected onto \eqn{\{Ax = B\}},
#' and its radius computed again. It is then an interior point of \eqn{\mathcal{P}}, close
#' to a Chebyshev center.
#'
#' The analytic center maximises the product of the margins
#' \eqn{\langle g_i, x \rangle - H_i}, \eqn{g_i} being the \eqn{i}-th row of \code{G}. It
#' is unique, but depends on the description of the polytope: a redundant constraint moves
#' it, hence the redundant constraints should be removed first (exfoliation). It is
#' computed by damped Newton iterations, in the coordinates of the affine space
#' \eqn{\{Ax = B\}}.
#'
#' Inequalities that are constant on \eqn{\{Ax = B\}} (a zero row of \code{G}, or a row
#' that is a combination of the rows of \code{A}) play no role: they hold everywhere or
#' nowhere on \eqn{\{Ax = B\}}, so they neither bound the ball nor enter the barrier.
#'
#' When no interior point exists (the polytope is empty, unbounded, or flat because some
#' inequality holds as an equality on the whole polytope), an error is raised: the
#' implicit equalities must then be found first, by \code{lim.exfoliate()} or by
#' \code{lim.redpol()}.
#'
#' @param A A matrix corresponding to \code{A} in the description of the polytope
#'   \eqn{\mathcal{P}}, or \code{NULL} (the default) if there are no equality constraints.
#' @param B A numeric vector corresponding to \code{B} in the description of the polytope
#'   \eqn{\mathcal{P}}, or \code{NULL} (the default).
#' @param G A matrix corresponding to \code{G} in the description of the polytope \eqn{\mathcal{P}}.
#' @param H A numeric vector corresponding to \code{H} in the description of the polytope \eqn{\mathcal{P}}.
#' @param type A character string specifying the center, whether \code{"analytic"} (the
#'   default) or \code{"chebyshev"}.
#' @param x0 A numeric vector giving the coordinates of a strictly interior point, used as
#'   starting point of the Newton iterations. If \code{NULL} (the default), the Chebyshev
#'   center.
#' @param max_iter An integer giving the maximum number of Newton iterations.
#' @param tol A numeric value specifying the tolerance on half the squared Newton
#'   decrement, which stops the iterations.
#'
#' @return For \code{type = "analytic"}, a numeric vector of length \eqn{n}. For
#' \code{type = "chebyshev"}, a list with two components; namely:
#' \itemize{
#' \item \code{center}, a numeric vector of length \eqn{n};
#' \item \code{radius}, the radius of the inscribed ball.
#' }
#' @importFrom Rglpk Rglpk_solve_LP
#' @importFrom MASS ginv
#' @export
#'
#' @rdname pol.center
#' @references S. Boyd and L. Vandenberghe,
#' \emph{Convex Optimization},
#' Cambridge University Press (2004), Section 8.5.
#'
#' @examples
#' # The square [-1, 1]^2, as Gx >= H
#' G <- rbind(c(-1, 0), c(0, -1), c(1, 0), c(0, 1)); H <- rep(-1, 4)
#' pol.center(G = G, H = H, type = "chebyshev")
#' pol.center(G = G, H = H)
pol.center <- function(A = NULL, B = NULL, G, H, type = c("analytic", "chebyshev"),
                       x0 = NULL, max_iter = 200L, tol = 1e-10) {
  type <- match.arg(type)
  # Same checks as every pre-processing function: matrices, matching dimensions, finite
  # entries, no row 0 >= H with H > 0; an empty A becomes NULL.
  P <- .pol_check(G, H); G <- P$G; H <- P$H
  E <- .pol_check_eq(A, B, G); A <- E$A; B <- E$B

  # Both centers live in the affine space {Ax = B}, written x = c + Z z, the columns of Z
  # being an orthonormal basis of the directions of {Ax = B} (identity without A).
  # Orthonormality matters: the norm s_i of g_i within these directions is then the
  # factor by which the margin g_i x - H_i shrinks when x moves by one unit inside
  # {Ax = B}, which is what the inscribed ball needs. .pol_affine() also stops at once
  # when Ax = B has no solution.
  Z <- .pol_affine(A, B, ncol(G))$Z
  s <- sqrt(rowSums((G %*% Z)^2))
  # s_i = 0 for an inequality constant on {Ax = B}: a zero row of G, or a combination of
  # the rows of A. The threshold is relative to the norm of g_i, so that a row which is
  # constant up to rounding errors is recognised whatever its scale.
  s[s <= sqrt(.Machine$double.eps) * sqrt(rowSums(G^2))] <- 0
  if (identical(type, "chebyshev")) return(.pol_chebyshev(A, B, G, H, s))

  # The Newton iterations need a strictly interior starting point: the Chebyshev center
  # by default, which the linear program provides, or the point given by the user,
  # checked first.
  c0 <- if (is.null(x0)) .pol_chebyshev(A, B, G, H, s)$center else as.numeric(x0)
  if (!is.null(A) && max(abs(A %*% c0 - B)) > sqrt(.Machine$double.eps) * max(1, abs(B)))
    stop("x0 must satisfy the equality constraints (Ax = B).")
  # The barrier in the coordinates z, the starting point being the origin: G (c0 + Z z)
  # >= H reads (G Z) z >= H - G c0. The inequalities constant on {Ax = B} are left out,
  # since their margin does not depend on z (and a zero row of G Z would make the
  # Hessian singular when the margin is constant).
  Gz <- (G %*% Z)[s > 0, , drop = FALSE]
  Hz <- (H - as.numeric(G %*% c0))[s > 0]
  if (any(Hz >= 0)) stop("x0 must be strictly interior (Gx > H).")
  as.numeric(c0 + Z %*% .pol_analytic(Gz, Hz, max_iter, tol))
}


#' @param lim A list with components \code{G} and \code{H}, and possibly \code{A} and
#'   \code{B}: a \code{lim} object, as returned by \code{\link{df2lim}()}, or a reduced
#'   polytope, as returned by \code{\link{lim.redpol}()}.
#' @export
#' @rdname pol.center
lim.center <- function(lim, type = c("analytic", "chebyshev"), x0 = NULL,
                       max_iter = 200L, tol = 1e-10) {
  # A reduced polytope has no component A: pol.center() then works without equalities,
  # in the reduced coordinates.
  if (!is.list(lim) || is.null(lim$G) || is.null(lim$H))
    stop("`lim` must be a list with components G and H.", call. = FALSE)
  pol.center(A = lim$A, B = lim$B, G = lim$G, H = lim$H, type = type, x0 = x0,
             max_iter = max_iter, tol = tol)
}


# Chebyshev center, by one linear program in (x, r): maximise r subject to Ax = B and
# g_i x - s_i r >= H_i. The second constraint says that the ball of center x and radius r
# within {Ax = B} lies in the half-space g_i x >= H_i, since the smallest value of g_i y
# on that ball is g_i x - s_i r. For s_i = 0 it reduces to g_i x >= H_i, which a feasible
# x must satisfy anyway.
#
# The program is solved directly by Rglpk rather than by .pol_lp(), since it has
# equality rows, which .pol_lp() does not take; it uses the same time limit, and reads
# the status of GLPK as such (5 = optimal), as .pol_lp() does.
.pol_chebyshev <- function(A, B, G, H, s) {
  n <- ncol(G)
  mat <- cbind(G, -s); dir <- rep(">=", nrow(G)); rhs <- H
  if (!is.null(A)) {
    mat <- rbind(cbind(A, 0), mat); dir <- c(rep("==", nrow(A)), dir); rhs <- c(B, rhs)
  }
  # x is free, r nonnegative (GLPK's default lower bound of 0).
  sol <- Rglpk_solve_LP(obj = c(numeric(n), 1), mat = mat, dir = dir, rhs = rhs,
                        bounds = list(lower = list(ind = seq_len(n), val = rep(-Inf, n))),
                        max = TRUE,
                        control = list(canonicalize_status = FALSE,
                                       tm_limit = .pol_tm_limit))
  ok <- sol$status == 5L
  x <- sol$solution[seq_len(n)]; r <- sol$solution[n + 1L]
  # Ax = B holds up to the tolerance of the solver only, an error that an ill-scaled row
  # of G amplifies in G x - H: with f2 = 0 and f1 + 1e8 f2 >= 0.05, an error of 4.5e-9
  # on f2 = 0 becomes 0.45 on the margin. Beyond rounding errors (the threshold scales
  # with the sizes of A, B and x), x is projected onto {Ax = B} by the least-squares
  # correction ginv(A) (A x - B), and the radius computed again at the projected point,
  # as the smallest normalised margin. The point is then interior and close to a
  # Chebyshev center, which is all that the callers need.
  if (ok && !is.null(A)) {
    res <- as.numeric(A %*% x - B)
    if (max(abs(res)) > 1e3 * .Machine$double.eps * max(1, abs(B), max(abs(A)) * sum(abs(x)))) {
      x <- x - as.numeric(ginv(A) %*% res)
      if (any(s > 0)) r <- min(((as.numeric(G %*% x) - H) / s)[s > 0])
    }
  }
  # A radius of 0 (up to rounding errors) means no ball fits: the polytope is flat, and
  # the callers (Newton iterations, reduction, rounding) cannot work from such a point.
  # The message lists the causes, and points to the functions that remove the first one.
  if (!ok || r <= sqrt(.Machine$double.eps))
    stop("No interior point found: the polytope is empty, unbounded, or flat ",
         "(some inequality holds as an equality on the whole polytope: apply ",
         "lim.exfoliate() or lim.redpol() first), or the linear program failed (a row of ",
         "G with coefficients of very different sizes, or a polytope too small for the ",
         "tolerances: rescale it).")
  list(center = x, radius = r)
}


# Analytic center of {z : Gz >= H}, the origin being strictly interior: damped Newton
# iterations on the log-barrier F(z) = -sum(log(Gz - H)), from the origin.
#
# Why each step:
# - the Newton step solves Hess F . step = -grad F, with grad F = -G' (1/d) and
#   Hess F = G' diag(1/d^2) G, d the margins. F is strictly convex on the interior when G
#   has full column rank, so the minimiser (the analytic center) is unique;
# - half the squared Newton decrement, -grad'step / 2, bounds F(z) - min F near the
#   optimum: it is the stopping test (Boyd and Vandenberghe, Section 9.5);
# - the step length t starts at the largest value below 1 that keeps every margin
#   positive (with a factor 0.95, to stay off the boundary, where F is infinite);
# - it is then halved until F decreases enough (Armijo condition, slope 0.01), which
#   guarantees convergence from any interior point; a step length below 1e-14 means
#   numerical trouble, reported rather than looped on.
.pol_analytic <- function(G, H, max_iter, tol) {
  z <- numeric(ncol(G))
  for (it in seq_len(max_iter)) {
    d <- as.numeric(G %*% z) - H
    grad <- -as.numeric(crossprod(G, 1 / d))
    step <- -solve(crossprod(G, G / d^2), grad)
    dec2 <- -sum(grad * step)
    if (dec2 / 2 <= tol) return(z)
    Gs <- as.numeric(G %*% step)
    t <- if (any(Gs < 0)) min(1, 0.95 * min(-d[Gs < 0] / Gs[Gs < 0])) else 1
    repeat {
      dn <- as.numeric(G %*% (z + t * step)) - H
      if (all(dn > 0) && -sum(log(dn)) <= -sum(log(d)) - 0.01 * t * dec2) break
      t <- t / 2
      if (t < 1e-14) stop("Analytic center: the line search stalled.")
    }
    z <- z + t * step
  }
  warning("Analytic center: maximum number of iterations reached.")
  z
}
