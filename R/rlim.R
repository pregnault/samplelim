#' Uniformly sampling high-dimensional polytopes
#'
#' The function \code{rlim()} provides access to implementations of two MCMC methods
#' for uniformly sampling high-dimensional polytopes: the so-called mirror and
#' billard walks (MiW and BiW). Before sampling, it pre-processes the polytope
#' (exfoliation, reduction, rounding), each step being optional; see the section
#' \emph{Pre-processing} below.
#'
#' @param lim A list with components \code{A}, \code{B}, \code{G} and \code{H} representing
#' the polytope to be sampled, as returned by \code{\link{df2lim}()}, or such a list
#' already pre-processed by \code{\link{lim.exfoliate}()}, \code{\link{lim.redpol}()} or
#' \code{\link{lim.round}()};
#' see the sections \emph{Details} and \emph{Pre-processing} below.
#' @param Hpol A Hpolytope object representing the reduced polytope to be sampled. If \code{NULL}
#' (the default), it is computed from \env{lim}.
#' \env{Hpol} is used only if \env{lim} is set to \code{NULL}; it is sampled as it is,
#' without pre-processing.
#' @param type A character string specifying the MCMC algorithm to be used for sampling,
#' whether \code{"MiW"} for the Mirror Walk or \code{"BiW"} for the Billard Walk.
#' @param jmp A numeric value (if \env{type} is \code{"BiW"}) or a numeric vector (if \env{type} is
#' \code{"MiW"}) giving the jump rate parameter of the MCMC algorithm to be used.
#' With \env{lim}, it applies in the coordinates of the polytope actually sampled, the
#' pre-processed one: by default the rounded polytope, in which the Dikin ellipsoid at
#' the analytic center is the unit ball, so that \env{jmp} is measured in units of that
#' ellipsoid, not of the unknowns. Use \code{round = FALSE} to give it in the
#' coordinates of the reduced polytope, as before the rounding was added; see the
#' section \emph{Pre-processing} below.
#' If \code{NULL} (the default), it is automatically computed from \env{lim};
#' see the section \emph{Details} below.
#' @param thin An integer giving the thinning parameter for the MCMC algorithm.
#' Default is 1 (no thinning).
#' @param scale A numeric value. See the section \emph{Details} below for details.
#' @param burn An integer giving the burning period for the MCMC algorithm.
#' Default is 0 (no burn-in).
#' @param nsamp An integer; the length of the output sample of points into the polytope.
#' Default is 3000.
#' @param nsim An integer value giving the number of sampled points in the polytope.
#' If not \code{NULL} (the default value), then \env{nsamp} is set to \code{(nsim-burn)/thin}.
#' See \emph{Details} Section below.
#' @param starting_point A numeric vector giving the coordinates of a point inside the polytope,
#' used as starting point in the MCMC algorithm. With \env{lim}, it is given in the
#' coordinates of the unknowns (one entry per unknown, satisfying the equality
#' constraints), whatever the pre-processing, and must be strictly inside the inequality
#' constraints kept by the pre-processing; with \env{Hpol}, in the coordinates of
#' \env{Hpol}. If \code{NULL} (the default), see the section \emph{Pre-processing}.
#' @param tol A numeric value specifying the tolerance for numeric computations.
#' @param seed An integer used to set the seed of the PRNG.
#' @param exfoliate A boolean; if \code{TRUE} (the default), the polytope is exfoliated
#' by \code{\link{lim.exfoliate}()} (implicit equalities moved to the equality
#' constraints, redundant constraints removed), unless this step was already applied.
#' @param reduce A boolean; if \code{TRUE} (the default), the polytope is reduced by
#' \code{\link{lim.redpol}()}, unless this step was already applied. The reduction is
#' applied whatever \env{reduce} when equality constraints remain, and \code{FALSE} is
#' then an error: the walks need a polytope of full dimension.
#' @param round A boolean; if \code{TRUE} (the default), the polytope is rounded by
#' \code{\link{lim.round}()}, unless this step was already applied.
#'
#' @return A \code{nsamp}*\code{p} matrix whose rows are the coordinates of the \code{nsamp} points
#' sampled in the polytope.
#' The dimension \code{p} is:
#' \itemize{
#'   \item the dimension of the inner space the polytope relies into (i.e., the number of flows),
#'   if Hpol is NULL. The columns are named after the unknowns (component
#'   \code{Unknowns} of \env{lim}, or else the column names of \code{A} or \code{G});
#'   \item the dimension of Hpol is Hpol is an object of class Hpolytope.
#'  }
#' The pre-processed object is not returned: to know which constraints were removed, and
#' why, apply the pre-processing functions before \code{rlim()} and read the record with
#' \code{\link{lim.trace}()} (see the examples).
#' @importFrom Rcpp sourceCpp
#' @importFrom Rcpp loadModule
#' @importFrom Rcpp evalCpp
#' @importFrom methods new
#' @importFrom stats cov
#' @useDynLib samplelim
#' @export
#'
#' @details
#' A polytope \eqn{\mathcal{P}} is a convex subset or \eqn{\mathbb{R}^n}, \eqn{n \in \mathbb{N^*}},
#' defined as the intersection of hyper-planes and half-spaces.
#' More precisely, \eqn{\mathcal{P} = \{ x \in \mathbb{R}^n: Ax = B, Gx \geq H \}},
#' where \eqn{A} is an \eqn{m\times n} matrix, with \eqn{m \leq n}, \eqn{B \in \mathbb{R}^m},
#' \eqn{G} is a \eqn{k \times n} matrix and \eqn{H \in \mathbb{R}^k}.
#' For polytopes involved in Linear Inverse Models (LIM), \eqn{n} is
#' the number of flows in the metabolic network.
#' The \eqn{k} inequality constraints insures that \eqn{\mathcal{P}} is bounded.
#' The polytope to be sampled is given to \code{rlim()} whether by:
#' \itemize{
#'   \item creating a list with four elements A, B, G, H, giving the set of equality
#'   and inequality constraints for the polytope, and using it for \code{lim} argument.
#'   This list can be created manually or by importing a LIM declaration file thanks to
#'   the function \code{\link{df2lim}()}. Or by
#'   \item creating an object of class Hypolytope (originating from package \pkg{volesti})
#'   thanks to the function \code{Hpolytope()}; see \link{Hpolytope-class}.
#' This Hypolytope object is passed to argument \code{Hpol}, and requires argument \code{lim}
#' to be set to \code{NULL} for being processed.
#' }
#'
#' The main practical difference between lim and Hpolytope objects is that Hypolytope allows
#' for inequality constraints only, hence the polytope is of full dimension \eqn{n}.
#'
#'
#'
#' Two MCMC methods for sampling a polytope are implemented.
#' The MiW has been introduced by \cite{Van Oevelen et al. (2010)},
#' while the BiW has been introduced by \cite{Polyak and Gryazina (2014)}.
#' Both are reflective Hamiltonian algorithms: each new point of the sample
#' is generated from the previous one by choosing randomly a direction and moving forward
#' this direction for a random length.
#' If the end point of this segment belongs to the polytope, then it is added to the sample;
#' if not, then, the trajectory is reflected on borders of polytope until
#' the end point belongs to the polytope.
#' BiW and MiW differ in the probability distributions used for generating
#' the length of the trajectory; see \cite{Girardin at al. (2023)} for details.
#' Still, these distributions depend on a parameter called (in both cases)
#' the jump rate of the trajectory.
#'
#' The jump rate has a strong influence on the performance of the algorithm:
#' too small, a very large number of points \env{nsim} would be needed to
#' efficiently sample the polytope.
#' Too large, the trajectories reflect an important number of times before resulting
#' in a point inside the polytope, making the process very slow.
#' If \env{jmp} is \code{NULL} (default), it is computed automatically,
#' depending the \env{type} (MiW or BiW). Precisely,
#' \itemize{
#'  \item if \env{type} is \code{"MiW"}, then \env{jmp} is a random vector of length
#'  equal to the dimension of the pre-processed polytope.
#'  It is equal to the ranges of the pre-processed polytope divided by \env{scale}
#'  (default for \env{scale} is 10);
#'  \item if \env{type} is \code{"BiW"}, the \env{jmp} is a single value
#'  equal to \eqn{4 \sqrt{d} r}, where \eqn{d} is the dimension of the pre-processed
#'  polytope and \eqn{r} the radius of the largest ball included in it (the choice of
#'  \pkg{volesti}).
#' }
#'
#' @section Pre-processing:
#' The walks need a polytope of full dimension, and mix faster in a polytope without
#' useless constraints and close to isotropic. Before sampling, \code{rlim()} therefore
#' applies to \env{lim}, in the default order exfoliate, reduce, round:
#' \enumerate{
#'   \item the exfoliation, \code{\link{lim.exfoliate}()}, if \env{exfoliate} is
#'   \code{TRUE}: the implicit equalities (inequalities holding as equalities on the
#'   whole polytope) are moved to the equality constraints, and the redundant equality
#'   and inequality constraints are removed;
#'   \item the reduction, \code{\link{lim.redpol}()}, if \env{reduce} is \code{TRUE} or if
#'   equality constraints remain: the polytope is written in coordinates
#'   \eqn{y} of the affine space \eqn{\{Ax = B\}}, \eqn{x = x_0 + Z y}, with a Chebyshev
#'   center at the origin. A polytope with equality constraints cannot be sampled
#'   without it, so that \code{reduce = FALSE} is an error in that case;
#'   \item the rounding, \code{\link{lim.round}()}, if \env{round} is \code{TRUE}: an
#'   affine change of coordinates maps the Dikin ellipsoid at the analytic center onto
#'   the unit ball, with the analytic center at the origin.
#' }
#' A step already recorded in the pre-processing record of \env{lim} (see
#' \code{\link{lim.trace}()}) is not applied again. Hence, to apply the steps in another
#' order (for instance to reduce before exfoliating), or with other arguments (such as
#' the tolerance of \code{\link{lim.exfoliate}()}), apply them by hand, then call
#' \code{rlim()} on the result: the remaining steps, if any, are applied in the default
#' order, and \code{exfoliate = FALSE, reduce = FALSE, round = FALSE} applies none
#' (except the reduction when equality constraints remain, as above). The record of
#' the object pre-processed by hand tells which constraints were kept, removed as
#' redundant, or found to be implicit equalities.
#'
#' The steps do not change the polytope, only its description and its coordinates: the
#' sample is drawn in the pre-processed polytope, then mapped back to the unknowns by
#' \eqn{x = x_0 + Z y}. They do change the draws obtained with a given \env{seed}.
#'
#' The walk runs in the coordinates \eqn{y} of the pre-processed polytope, and so does
#' \env{jmp}, given or computed. After the rounding (the default), the Dikin ellipsoid
#' at the analytic center is the unit ball of \eqn{y}: a step of length \eqn{L} in
#' \eqn{y} is a step \eqn{v} of the polytope before rounding with
#' \eqn{\sqrt{v^\top M v} = L}{sqrt(v' M v) = L}, \eqn{M} the Hessian of the log-barrier
#' at the analytic center (see \code{\link{pol.round}()}), and a MiW jump with equal
#' entries gives Gaussian steps shaped like the Dikin ellipsoid, not like a ball. With
#' \code{round = FALSE}, \eqn{y} are the coordinates of the reduced polytope, whose
#' basis \eqn{Z} is orthonormal, so that lengths are those of the unknowns (or the
#' unknowns themselves, without reduction): this was the meaning of \env{jmp} before
#' the rounding was added, and \code{round = FALSE} keeps a \env{jmp} chosen for it.
#'
#' Unless \env{starting_point} is given, the walk starts at the origin of the
#' pre-processed polytope when it is strictly inside it, which is always the case after
#' a reduction (Chebyshev center) or a rounding (analytic center). Otherwise (no
#' reduction and no rounding), \pkg{volesti} computes its own starting point; the
#' polytope is then first checked to have an interior point (one linear program), and a
#' flat polytope, whose implicit equalities only the exfoliation or the reduction would
#' find, is refused rather than sampled outside.
#'
#' @examples
#' # Create a lim object from a Description file
#' DF <- system.file("extdata", "DeclarationFileBOWF-short.txt", package = "samplelim")
#' BOWF <- df2lim(DF)
#' # Manage sampling in this LIM with rlim()
#' rlim(lim = BOWF, nsamp = 20, seed = 123)
#' # Alternatively, you can use a Hpolytope object as input
#' # It allows using volesti input inside rlim
#' A = matrix(c(-1,0,0,-1,1,1), ncol=2, nrow=3, byrow=TRUE)
#' b = c(0,0,1)
#' P = Hpolytope(A = A, b = b)
#' rlim(lim=NULL, Hpol = P, nsamp = 20, seed = 123)
#' # Samples can be thinned and burnt-in
#' rlim(lim= BOWF, nsamp = 20, burn = 50, thin =10, seed = 123)
#' # Samples can be thinned and/or burnt-in
#' sample1 <- rlim(lim= BOWF, nsamp = 20, burn = 50, thin =10, seed = 123)
#' # Default behaviour is to set the size nsamp of the returned sample,
#' # taking into account burn-in and thinning.
#' # Alternatively, the pilot sample size (i.e., the number of points actually
#' # sampled before burn-in and thinning) nsim can be set
#' sample2 <- rlim(lim = BOWF, nsim = 250, burn = 50, thin = 10, seed = 123)
#' all(sample1 == sample2)
#' # Pre-processing: by default, exfoliate, reduce, round. Without rounding:
#' rlim(lim = BOWF, nsamp = 20, seed = 123, round = FALSE)
#' # Another order, applied by hand (reduce, then exfoliate), and the record of what
#' # was removed; rlim() then only applies the rounding
#' BOWFpre <- lim.exfoliate(lim.redpol(BOWF))
#' lim.trace(BOWFpre)
#' rlim(lim = BOWFpre, nsamp = 20, seed = 123)
#' @seealso \code{\link{df2lim}()} for creating an lim object from a declaration file,
#' \link{Hpolytope-class} for class Hpolytope,
#' \code{\link{lim.exfoliate}()}, \code{\link{lim.redpol}()} and \code{\link{lim.round}()}
#' for the pre-processing steps, and \code{\link{lim.trace}()} for their record.
#' @references {
#' D. Van Oevelen, K. Van den Meersche, F. J. R. Meysman, K. Soetaert,
#' J. J. Middelburg and A. F. Vézina,
#' \emph{Quantifying Food Web Flows Using Linear Inverse Models},
#'  Ecosystems \strong{13}, 32-45 (2010).
#'
#' B.T. Polyak and E.N. Gryazina,
#' \emph{Billiard walk - a new sampling algorithm for control and optimization},
#' IFAC Proceedings Volumes, \strong{47(3)}, 6123-6128 (2014).
#'
#' V. Girardin, T. Grente, N. Niquil and P. Regnault,
#' \emph{Comparing and updating R packages of MCMC Algorithms for
#' Linear Inverse Modeling of Metabolic Networks},
#' hal:    (2023)
#' }
rlim<- function(lim, Hpol = NULL,
                type = "MiW", jmp = NULL, scale = 10,
                thin = 1, burn = 0, nsamp = 3000, nsim = NULL,
                starting_point = NULL,
                tol = sqrt(.Machine$double.eps),
                seed = NULL,
                exfoliate = TRUE, reduce = TRUE, round = TRUE){

  automatedjump <- function(G,H,scale)   {
    ranges<-pol.ranges(G=G,H=H)[,3]
    return(ranges/scale)

  }

  # `lim` is read first, so that a call without it fails at once, even with Hpol (as in
  # the first versions of the package).
  use_lim <- !is.null(lim)
  if (use_lim && !is.null(Hpol)) use_lim <- FALSE

  if (use_lim) {
    if (!is.list(lim) || is.null(lim$G) || is.null(lim$H))
      stop("G is null, the polytope is not defined")
    for (a in c("exfoliate", "reduce", "round")) {
      v <- get(a)
      if (!is.logical(v) || length(v) != 1L || is.na(v))
        stop("`", a, "` must be TRUE or FALSE.", call. = FALSE)
    }

    # Conversions of the historical inputs: data frames and single rows become matrices,
    # in the object itself, so that the pre-processing functions receive matrices.
    if (is.data.frame(lim$A)) lim$A <- as.matrix(lim$A)
    if (is.data.frame(lim$G)) lim$G <- as.matrix(lim$G)
    if (is.vector(lim$A) && length(lim$A) > 0L) lim$A <- t(lim$A)
    if (is.vector(lim$G)) lim$G <- t(lim$G)

    # Names of the unknowns, read before the pre-processing: after a reduction or a
    # rounding, G is written in coordinates y whose columns are not unknowns. The
    # component Unknowns of df2lim() comes first; otherwise the column names of A or G,
    # unless the object was already reduced or rounded by hand (x0 and Z present), in
    # which case its columns are coordinates y as well.
    xnames <- lim$Unknowns
    if (is.null(xnames) && is.null(lim$Z) && is.null(lim$x0)) {
      xnames <- colnames(lim$A)
      if (is.null(xnames)) xnames <- colnames(lim$G)
    }

    # Pre-processing, in the order decided on 16/10/2026 (task 4 of the review of the
    # pre-processing: each step can be switched off, and all are on by default). Each
    # step is skipped when it is already in the record lim$preprocess$steps, so that an
    # object pre-processed by hand, possibly in another order, is not processed twice:
    # this is how another order is forced (see the section Pre-processing). An object
    # without record (raw, or built by hand) has no step done.
    done <- function(step) step %in% lim$preprocess$steps

    # 1. Exfoliation. First, because the two other steps work better on a clean
    #    description: the reduction needs every implicit equality to reach a polytope
    #    of full dimension (lim.redpol() looks for them too, but the exfoliation also
    #    removes the redundant constraints), and the rounding is distorted by redundant
    #    constraints, each of which adds a term to the Hessian of the log-barrier.
    if (exfoliate && !done("exfoliate")) lim <- lim.exfoliate(lim)

    # 2. Reduction. The walks of volesti sample a polytope of full dimension
    #    {y : g y >= h}, which ignores equality constraints: a polytope with equalities
    #    left (declared, or found by the exfoliation, even after an earlier reduction)
    #    must be reduced, whatever `reduce`. Refusing reduce = FALSE in that case, rather
    #    than reducing silently, tells the user that the argument cannot be honoured.
    #    Without equalities, the reduction is optional: it then moves the origin to a
    #    Chebyshev center (Z the identity), which gives the walk a well-centred start.
    has_eq <- length(lim$A) > 0L
    if (has_eq && !reduce)
      stop("Equality constraints remain (declared, or found by the exfoliation): ",
           "the polytope must be reduced before sampling, set reduce = TRUE.", call. = FALSE)
    if (has_eq || (reduce && !done("reduce"))) lim <- lim.redpol(lim)

    # 3. Rounding. Last, because it needs a polytope of full dimension (no equality),
    #    which the reduction provides; lim.round() refuses an object with equalities.
    if (round && !done("round")) lim <- lim.round(lim)

    # 4. An object neither reduced nor rounded (no x0, no Z: every step switched off, or
    #    only an exfoliation that found no equality) reaches volesti as it was declared.
    #    If it is flat (an inequality holding as an equality on the whole polytope, which
    #    only the exfoliation or the reduction detect), volesti does not stop: it samples
    #    a polytope without interior and returns points outside it (on a cube with
    #    x3 >= 0.3 and -x3 >= -0.3, the three steps FALSE gave x2 = -0.14 with MiW). The
    #    reduction and the rounding cannot reach this point with a flat polytope, since
    #    both compute a center strictly inside (Chebyshev, analytic) and stop otherwise.
    #    Here one linear program does the same check: pol.center() stops, with a message
    #    pointing to lim.exfoliate() and lim.redpol(), when no ball fits in the polytope
    #    (flat, empty or unbounded). Its center is not used, so that the starting point
    #    chosen below, and the draws, are those of a polytope that passes the check.
    if (is.null(lim$Z) && is.null(lim$x0)) {
      tryCatch(pol.center(G = as.matrix(lim$G), H = as.numeric(lim$H), type = "chebyshev"),
               error = function(e)
                 stop("The polytope has no interior point and cannot be sampled without ",
                      "pre-processing (set exfoliate = TRUE or reduce = TRUE). ",
                      conditionMessage(e), call. = FALSE))
    }

    # The polytope to sample, in the current coordinates y, and the change of
    # coordinates x = x0 + Z y back to the unknowns. An object never reduced nor rounded
    # has neither x0 nor Z: its coordinates are the unknowns (x0 = 0, Z the identity).
    # A missing x0 alone is the zero vector of the unknowns (NROW(Z) of them), as in
    # lim.round().
    g <- as.matrix(lim$G)
    h <- as.numeric(lim$H)
    Z <- if (is.null(lim$Z)) diag(ncol(g)) else as.matrix(lim$Z)
    x0 <- if (is.null(lim$x0)) numeric(nrow(Z)) else as.numeric(lim$x0)
    P <- Hpolytope(A = -g, b = -h)
  } else {
    # If Hpol is a Hpolytope object, then lim is ignored and sampling is performed
    # directly into Hpol, without pre-processing (unchanged from the first versions).
    if (is.null(Hpol))
      stop("Either `lim` or `Hpol` must be given.", call. = FALSE)
    if (!inherits(Hpol, "Hpolytope"))
      stop("Hpol must be an object of class Hpolytope.", call. = FALSE)
    warning("Argument lim is ignored as Hpol has been set manually.
            Sampling is performed directly into Hpol.")
    P <- Hpol
    g <- -Hpol@A
    h <- -Hpol@b
  }
  #exploration
  if (type=="BiW"){
    if (is.null(jmp)) {
      random_walk <- list("walk"="BiW")
    }else{
      if (!is.numeric(jmp) | length(jmp) != 1) {
        stop("jmp has to be a single numeric value for type='BiW'.")
      }
      random_walk <- list("walk"="BiW",L=jmp)
    }
  }
  #mirror
  else if (type=="MiW"){
    if (is.null(jmp)) {

      random_walk <- list("walk"="mirror","jump"=automatedjump(g,h,scale=scale))
    }else{
      random_walk <- list("walk"="mirror","jump"=jmp)
    }
  }
  else{
    stop("The walk type is not valid")

  }

  if (use_lim) {
    # Starting point. A zero row of g (0 >= h, always true) has no direction and plays
    # no part: the reduction removes such rows, but its historical cleaning of small
    # entries may still produce one, and an object never reduced may have one.
    nz <- rowSums(g != 0) > 0
    if (!is.null(starting_point)) {
      # The starting point is given in the coordinates of the unknowns, the only ones
      # the user knows: the coordinates y depend on the steps applied (the rounding
      # changes them). It is mapped to y by least squares, y = (Z'Z)^(-1) Z' (x - x0)
      # (full2red()), exact when x lies on {Ax = B}; a point off {Ax = B}, or not
      # strictly inside the kept inequalities, is refused here with a clear message,
      # rather than by volesti.
      starting_point <- as.numeric(starting_point)
      if (length(starting_point) != nrow(Z))
        stop("starting_point must have one entry per unknown (", nrow(Z), ").",
             call. = FALSE)
      y0 <- as.numeric(solve(crossprod(Z), crossprod(Z, starting_point - x0)))
      back <- x0 + as.numeric(Z %*% y0)
      if (max(abs(back - starting_point)) > 1e-8 * max(1, abs(starting_point)))
        stop("starting_point does not satisfy the equality constraints.", call. = FALSE)
      if (any((as.numeric(g %*% y0) - h)[nz] <= 0))
        stop("starting_point is not strictly inside the polytope.", call. = FALSE)
      random_walk<-c(random_walk,list("starting_point"=y0))
    } else if (any(nz)) {
      # Without starting point, the walk starts at the origin y = 0 when it is strictly
      # inside: always after a reduction (the origin is then a Chebyshev center) or a
      # rounding (the analytic center), possibly by chance for an object neither reduced
      # nor rounded. Starting there spares volesti the computation of its inner ball with
      # lp_solve, which may fail at the origin without volesti checking it (the chain then
      # starts from a meaningless point, as observed on two models outside the package).
      # The origin is strictly inside when its distance r0 to every hyperplane
      # g_i y = h_i, -h_i / |g_i|, is positive beyond rounding errors.
      r0 <- min(-h[nz] / sqrt(rowSums(g[nz, , drop = FALSE]^2)))
      if (r0 > sqrt(.Machine$double.eps)) {
        random_walk<-c(random_walk,list("starting_point"=numeric(ncol(g))))
      }
    }
    # For BiW, without jmp, volesti takes L = 4 sqrt(d) r, r the radius of its inner
    # ball (a largest ball inside the polytope), which it computes only when it chooses
    # the starting point: when the starting point is given (above), L must be given too.
    # r is the Chebyshev radius, computed by one linear program (pol.center(), with
    # GLPK, as in the reduction) rather than read as r0: r0 is that radius only when the
    # origin is a Chebyshev center (after a reduction), whereas after a rounding the
    # origin is the analytic center, closer to the boundary.
    if (type=="BiW" && is.null(jmp) && !is.null(random_walk$starting_point)){
      r <- pol.center(G = g, H = h, type = "chebyshev")$radius
      random_walk<-c(random_walk,list("L"=4*sqrt(ncol(g))*r))
    }
  } else if (!is.null(starting_point)){
    random_walk<-c(random_walk,list("starting_point"=starting_point))
  }
  if (!is.null(thin)){
    random_walk<-c(random_walk,list("walk_length"=thin))
  }
  if (!is.null(burn)){
    random_walk<-c(random_walk,list("nburns"=burn))
  }
  if (!is.null(seed)){
    random_walk<-c(random_walk,list("seed"=seed))
  }
  if ((!is.null(nsim)) && is.numeric(nsim) && length(nsim) == 1L) {
    warning("nsamp is ignored as nsim has been set manually.
            nsamp is set to (nsim-burn)/thin.")
    nsamp <- (nsim-burn)/thin
  }
  if (!is.null(nsim) && !is.numeric(nsim)){
    warning("nsim is ignored as it is not numeric.")
  }
  res_redspace<-as.matrix(sample_points(P,n=nsamp,random_walk = random_walk))

  if (use_lim) {
    # Back to the unknowns: x = x0 + Z y for each sampled point (a column of
    # res_redspace). x0 and Z compose every change of coordinates applied, so that this
    # single product undoes the reduction and the rounding together.
    x <- t(x0 + Z %*% res_redspace)
    if (!is.null(xnames) && length(xnames) == ncol(x)) colnames(x) <- xnames
  } else {
    x <- t(res_redspace)
  }
  return(x)

}
