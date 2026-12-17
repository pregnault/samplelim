# Exfoliation of a lim object: pol.exfoliate() (R/pol_exfoliate.R) applied to the
# current description of the polytope, with the record of the pre-processing
# (R/lim_trace.R) updated.
#
# The exfoliation is one of the three pre-processing steps, with the reduction
# (lim.redpol()) and the rounding (lim.round()). The steps can be applied in several
# orders (the default one, chosen on 16/10/2026, is exfoliate, reduce, round), so
# lim.exfoliate() must accept an object at any stage: raw, as returned by df2lim();
# reduced or rounded, described in coordinates y with x = x0 + Z y and without
# equalities; or reduced, then given new equalities. It never changes coordinates: it
# only cleans the description it receives, in the coordinates in which it receives it.

#' Exfoliate a lim object, at any stage of the pre-processing
#'
#' The function \code{lim.exfoliate()} applies \code{\link{pol.exfoliate}()} to the
#' current description of the polytope held by a \code{lim} object, and records the
#' result: the implicit equalities are moved from \code{G} to \code{A}, and the redundant
#' equality and inequality constraints are removed. The polytope is unchanged, up to the
#' tolerances described in \code{\link{pol.exfoliate}()}.
#'
#' The object may be at any stage of the pre-processing:
#' \itemize{
#' \item a raw \code{lim} object, as returned by \code{\link{df2lim}()}, with or without
#'   equality constraints;
#' \item a reduced or rounded object, described by \code{G} and \code{H} in coordinates
#'   \eqn{y} related to the unknowns by \eqn{x = x_0 + Z y}, without equality
#'   constraints (\code{A} is \code{NULL}).
#' }
#' The exfoliation never changes coordinates: \code{x0} and \code{Z} are left as they are,
#' and the tests are made in the coordinates of the object. If a reduced object turns out
#' to be flat (an inequality holds as an equality on the whole polytope, which may happen
#' when the reduction did not look for implicit equalities), these implicit equalities
#' become the rows of \code{A} and \code{B}, in the current coordinates \eqn{y}: the object
#' is then no longer reduced, and \code{\link{lim.redpol}()} has to reduce it again before
#' sampling.
#'
#' The record of the pre-processing, returned by \code{\link{lim.trace}()}, is created if
#' needed and updated with the step \code{"exfoliate"}: the status of each row of
#' \code{G} (\code{"kept"}, \code{"redundant"} or \code{"implicit"}, with the value
#' \eqn{b} of each implicit equality \eqn{g y = b}), the implicit equalities appended to
#' \code{A} (with origin \code{"implicit"} and the row of \code{G} of the model they come
#' from) and the redundant equalities. The indices of the record always refer to the rows
#' of \code{G} and \code{A} of the model as declared (or of the object when its record was
#' started), whatever the steps applied before. Exfoliating twice changes nothing but the
#' list of steps.
#'
#' @param lim A list with components \code{G} and \code{H}, and possibly \code{A},
#'   \code{B}, \code{x0}, \code{Z} and the record \code{preprocess}: a \code{lim} object,
#'   as returned by \code{\link{df2lim}()}, or an object returned by one of the
#'   pre-processing functions.
#' @param tol A numeric value specifying the tolerance of the redundancy test, as a
#'   distance within \eqn{\{Ax = B\}} (see \code{\link{pol.exfoliate}()}).
#'
#' @return \code{lim}, with its components \code{A}, \code{B}, \code{G} and \code{H}
#'   replaced by those returned by \code{\link{pol.exfoliate}()} (\code{A} and \code{B}
#'   are removed when no equality is left), and its record \code{preprocess} updated. Its
#'   other components, \code{x0} and \code{Z} included, and the names and numbers of the
#'   declared constraints, are left unchanged: the record relates the current rows to the
#'   declared ones.
#' @seealso \code{\link{pol.exfoliate}()} for the matrix function, and
#'   \code{\link{lim.trace}()} for the record.
#' @export
#'
#' @examples
#' # The square [0, 1]^2 with x1 >= -1 (implied by x1 >= 0), and x2 = 1/2 hidden as
#' # x2 >= 1/2 and -x2 >= -1/2
#' lim <- list(G = rbind(diag(2), -diag(2), c(1, 0), c(0, 1), c(0, -1)),
#'             H = c(0, 0, -1, -1, -1, 0.5, -0.5))
#' exf <- lim.exfoliate(lim)
#' exf$A           # x2 = 1/2
#' lim.trace(exf)
#' lim.trace(exf)$G
#'
#' # The same square, reduced by hand to the coordinates y = x - (0.5, 0.5): the
#' # equality comes back in these coordinates (y2 = 0), x0 and Z are unchanged
#' red <- list(G = lim$G, H = lim$H - as.numeric(lim$G %*% c(0.5, 0.5)),
#'             x0 = c(0.5, 0.5), Z = diag(2))
#' lim.exfoliate(red)$A
lim.exfoliate <- function(lim, tol = 1e-9) {
  if (!is.list(lim) || is.null(lim$G) || is.null(lim$H))
    stop("`lim` must be a list with components G and H.", call. = FALSE)

  # The record before this step: the stored one, or the initial one for an object that
  # no step has touched yet (its current rows are then its original rows).
  trace <- if (is.null(lim$preprocess)) .lim_trace_init(lim) else lim$preprocess
  # The record relates the current rows to the original ones through their current
  # indices (column `row`). If the object was modified by hand after the last recorded
  # step, these indices no longer describe it, and updating the record would attach the
  # statuses to the wrong constraints: refuse rather than record something false.
  mA <- if (length(lim$A) == 0L) 0L else NROW(lim$A)
  if (sum(!is.na(trace$G$row)) != NROW(lim$G) || sum(!is.na(trace$A$row)) != mA)
    stop("The pre-processing record does not match the current G and A of `lim` ",
         "(modified by hand?): remove lim$preprocess to start a new record.", call. = FALSE)

  # The exfoliation itself, on the current description, whatever its coordinates. A is
  # NULL (or has no row) for a reduced or rounded object: pol.exfoliate() then works in
  # the whole space of the current coordinates, which is the right space for a reduced
  # polytope.
  exf <- pol.exfoliate(A = lim$A, B = lim$B, G = lim$G, H = lim$H, tol = tol)

  # Record of the step, in the indices of the description that pol.exfoliate() received
  # (.lim_trace_update() translates them into original rows):
  # - the rows of G removed, each one either an implicit equality (with its value b, in
  #   the current coordinates) or redundant. pol.exfoliate() settles each row by one
  #   test only, so the two vectors never overlap;
  # - the rows of G appended to A (attribute implicit_rows, in the order of the new rows
  #   of A). An implicit equality implied by the equalities already in A is not appended:
  #   its row of G is recorded as "implicit", without a row of A, so that A keeps full
  #   row rank and the record says why the row disappeared;
  # - the redundant equalities, among the rows of A received. pol.exfoliate() appends
  #   the new rows after the kept ones, and .lim_trace_update() numbers the rows of A
  #   after the appended ones: since the appended rows come last, the indices of the
  #   rows received are the same in both numberings.
  removed <- which(exf$implicit | exf$redundant)
  lim$preprocess <- .lim_trace_update(
    trace, "exfoliate",
    G_removed = removed,
    G_status = ifelse(exf$implicit[removed], "implicit", "redundant"),
    G_value = exf$value[removed],
    A_added = attr(exf, "implicit_rows"),
    A_redundant = which(exf$redundant_eq))

  # The cleaned description. The rows of G keep their order (pol.exfoliate() only deletes
  # rows), as the record assumes. When no equality is left (a raw object whose equalities
  # are all zero rows, or a reduced object that is not flat), A and B are removed rather
  # than set to empty matrices, as for an object without equalities. On a reduced object
  # that turned out to be flat, A and B now hold the implicit equalities in the current
  # coordinates y; x0 and Z are deliberately left unchanged, so that x = x0 + Z y still
  # maps the current polytope to the fluxes, and the next reduction composes its own
  # change of coordinates with them.
  lim$G <- exf$G
  lim$H <- exf$H
  lim$A <- exf$A
  lim$B <- exf$B
  lim
}
