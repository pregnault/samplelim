#' Centers of a polytope
#'
#' The functions \code{pol.center()} and \code{lim.center()} compute the Chebyshev center
#' or the analytic center of a given polytope
#' \eqn{\mathcal{P}= \{ x \in \mathbb{R}^n: Ax = B, Gx \geq H \}}, the equality constraints
#' being optional.
#'
#' The Chebyshev center is the center of the largest ball inscribed in \eqn{\mathcal{P}},
#' the ball being taken in the affine space \eqn{\{Ax = B\}}. It is computed by one linear
#' program in the coordinates of \eqn{\{Ax = B\}}, and need not be unique.
#'
#' The analytic center maximises the product of the margins
#' \eqn{\langle g_i, x \rangle - H_i}, \eqn{g_i} being the \eqn{i}-th row of \code{G}. It
#' is unique, but depends on the description of the polytope: a redundant constraint moves
#' it, hence \code{\link{pol.exfoliate}()} should be applied first. It is computed by damped
#' Newton iterations, in the coordinates of the affine space \eqn{\{Ax = B\}}.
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
#' @importFrom MASS Null
#' @export
#'
#' @rdname pol.center
#' @references S. Boyd and L. Vandenberghe,
#' \emph{Convex Optimization},
#' Cambridge University Press (2004), Section 8.5.
pol.center <- function(A = NULL, B = NULL, G, H, type = c("analytic", "chebyshev"),
                       x0 = NULL, max_iter = 200L, tol = 1e-10) {
  type <- match.arg(type)
  P <- .pol_check(G, H); G <- P$G; H <- P$H
  E <- .pol_check_eq(A, B, G); A <- E$A; B <- E$B
  if (identical(type, "chebyshev")) return(.pol_chebyshev(A, B, G, H))

  # x = c + Z z, the columns of Z being an orthonormal basis of the directions of
  # {Ax = B}; s_i is the norm of g_i within these directions, zero for an inequality
  # constant on {Ax = B}.
  Z <- .pol_kernel(A, ncol(G))
  s <- .pol_norms(G, A, Z)

  c0 <- if (is.null(x0)) .pol_chebyshev(A, B, G, H)$center else as.numeric(x0)
  if (!is.null(x0) && !is.null(A) &&
      max(abs(A %*% c0 - B)) > sqrt(.Machine$double.eps) * max(1, abs(B)))
    stop("x0 must satisfy the equality constraints (Ax = B).")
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
  if (!is.list(lim) || is.null(lim$G) || is.null(lim$H))
    stop("`lim` must be a list with components G and H.", call. = FALSE)
  pol.center(A = lim$A, B = lim$B, G = lim$G, H = lim$H, type = type, x0 = x0,
             max_iter = max_iter, tol = tol)
}


# Chebyshev center, by one linear program in the coordinates z of pol.exfoliate(), in which
# each row of G has norm 1 within {Ax = B}: maximise r subject to g_i z - r >= h_i.
.pol_chebyshev <- function(A, B, G, H) {
  aff <- .pol_affine(A, B, ncol(G)); d <- ncol(aff$Z)
  live <- rowSums(G != 0) > 0
  rz <- .pol_rows(G, H, A, aff, live)
  live <- live & !rz$const
  sol <- if (d > 0L && any(live))
    .pol_lp(c(numeric(d), 1), cbind(rz$G[live, , drop = FALSE], -1), rz$h[live], max = TRUE, free = d)
  if (is.null(sol) || sol$status != "optimal" || sol$optimum <= sqrt(.Machine$double.eps))
    stop("No interior point found: the polytope is empty, unbounded, or flat ",
         "(some inequality holds as an equality on the whole polytope: see lim.exfoliate()), ",
         "or the linear program failed (a polytope too small for the tolerances: rescale it).")
  list(center = aff$x0 + as.numeric(aff$Z %*% sol$solution[seq_len(d)]), radius = sol$optimum)
}


# Analytic center of {z : Gz >= H}, the origin being strictly interior: damped Newton
# iterations on F(z) = -sum(log(Gz - H)) from the origin, each step staying within the
# polytope and decreasing F (Armijo), until half the squared Newton decrement is
# below tol.
.pol_analytic <- function(G, H, max_iter, tol) {
  if (nrow(G) <= ncol(G)) stop("No analytic center: the polytope is unbounded.", call. = FALSE)
  z <- numeric(ncol(G))
  for (it in seq_len(max_iter)) {
    d <- as.numeric(G %*% z) - H
    grad <- -as.numeric(crossprod(G, 1 / d))
    # Newton step, as a least squares solution: the Hessian would square the conditioning.
    step <- tryCatch(qr.solve(G / d, rep(1, nrow(G)), tol = 1e-14), error = function(e)
      stop("No analytic center: the polytope is unbounded, or too elongated.", call. = FALSE))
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
  # A decrement below 1 would prove that the center exists; it stays at 1 when there is none.
  if (dec2 > 1 - 1e-6)
    stop("No analytic center: the polytope is unbounded, or too elongated.", call. = FALSE)
  warning("Analytic center: maximum number of iterations reached.")
  z
}
