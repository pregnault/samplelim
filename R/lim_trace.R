# Record of the pre-processing of a lim object.
#
# The pre-processing steps (exfoliation, reduction, rounding) can be applied in several
# orders, and each of them may remove rows of G or add, remove or absorb equalities.
# Once a few steps have been applied, the rows of the current G and A no longer match
# the constraints of the model as declared. The record kept in lim$preprocess links them
# back: one row per original row of G, one row per equality, with what became of it.
# The record is only bookkeeping: no step reads it to decide anything, so a lim object
# without record (raw, or built by hand) is handled exactly as one with a fresh record.
#
# Conventions, shared with the functions of the next files:
# - the rows of G are never permuted by any step (the reduction and the rounding
#   transform G into G Z but keep its order, the exfoliation only deletes rows), so the
#   column `row` is enough to find the current row of each original row;
# - the equalities are numbered in the order in which they appear: the declared ones
#   first, then those added by the exfoliation or the reduction (implicit equalities),
#   appended at the end of A in the order in which they are found.

#' Record of the pre-processing of a lim object
#'
#' The function \code{lim.trace()} returns the record of the pre-processing steps applied
#' to a \code{lim} object (exfoliation, reduction, rounding): which steps were applied,
#' in which order, and what became of each inequality and of each equality of the model.
#' It is only needed to know which constraints were removed, and why; the sampling does
#' not depend on it.
#'
#' The record has three components:
#' \describe{
#'   \item{\code{steps}}{The steps applied, in order: \code{"exfoliate"},
#'     \code{"reduce"} or \code{"round"}. Empty for a raw \code{lim} object.}
#'   \item{\code{G}}{A data frame with one row per row of \code{G} of the model as
#'     declared, in the same order, and the columns \code{status} (see below),
#'     \code{step} (the step that removed the row, \code{NA} for a kept row),
#'     \code{row} (the index of the row in the current \code{G}, \code{NA} if it was
#'     removed) and \code{value} (for an implicit equality \eqn{g x = b}, the value
#'     \eqn{b}, in the coordinates of the step that found it; \code{NA} otherwise).}
#'   \item{\code{A}}{A data frame with one row per equality: the declared ones first,
#'     then the implicit equalities added by the pre-processing, in the order in which
#'     they were found. Its columns are \code{origin} (\code{"declared"}, or
#'     \code{"implicit"} for an equality found among the inequalities), \code{G_row} (for
#'     an implicit equality, the row of \code{G} of the model it comes from; \code{NA}
#'     otherwise), \code{status} (\code{"kept"} or \code{"redundant"}), \code{step} and
#'     \code{row} (the index of the equality in the current \code{A}, \code{NA} if it was
#'     removed, or absorbed by a reduction).}
#' }
#'
#' The three statuses mean:
#' \describe{
#'   \item{\code{"kept"}}{The constraint defines the polytope, and stays in its
#'     description. An equality absorbed by a reduction is still \code{"kept"}, with
#'     \code{row = NA}: it defines the affine space \eqn{\{Ax = B\}} on which the reduced
#'     coordinates live, and it is now encoded in \code{x0} and \code{Z}.}
#'   \item{\code{"redundant"}}{The constraint follows from the other ones: removing it
#'     does not change the polytope. For an equality, it is a linear combination of the
#'     other equalities, compatible with them.}
#'   \item{\code{"implicit"}}{The inequality holds as an equality on the whole polytope.
#'     It became an equality of \code{A}, or it follows from the equalities (it is
#'     constant on \eqn{\{Ax = B\}}). Removing it from \code{G} without keeping the
#'     corresponding equality would change the dimension of the polytope.}
#' }
#'
#' The record is created by the first pre-processing step, and updated by each of them.
#' On a \code{lim} object without record, \code{lim.trace()} returns the initial record,
#' in which every constraint is kept. It then describes the rows of \code{G} and \code{A}
#' that the object holds when the function is called.
#'
#' @param lim A list containing the matrices \code{G} and \code{H} (and, optionally,
#'   \code{A} and \code{B}) describing the polytope, as returned by \code{df2lim()} or by
#'   one of the pre-processing functions.
#' @param x An object of class \code{"lim_trace"}, as returned by \code{lim.trace()}.
#' @param ... Unused, for compatibility with the generic \code{print()}.
#'
#' @return \code{lim.trace()} returns a list of class \code{"lim_trace"}, with components
#'   \code{steps}, \code{G} and \code{A} as described above. \code{print()} displays the
#'   steps and the number of constraints with each status, and returns its argument
#'   invisibly.
#'
#' @examples
#' # The square [0, 1]^2 with a duplicated bound
#' lim <- list(G = rbind(diag(2), -diag(2), c(1, 0)), H = c(0, 0, -1, -1, 0))
#' tr <- lim.trace(lim)
#' tr
#' tr$G
#'
#' @rdname lim.trace
#' @export
lim.trace <- function(lim) {
  if (!is.list(lim) || is.null(lim$G) || is.null(lim$H))
    stop("`lim` must be a list with components G and H.", call. = FALSE)
  # A lim object that no step has touched yet has no record: its record is the initial
  # one, built on the fly and not stored (lim.trace() does not modify its argument).
  if (is.null(lim$preprocess)) return(.lim_trace_init(lim))
  lim$preprocess
}

#' @rdname lim.trace
#' @export
print.lim_trace <- function(x, ...) {
  steps <- if (length(x$steps) == 0L) "none" else paste(x$steps, collapse = ", ")
  cat("Pre-processing steps: ", steps, "\n", sep = "")
  # Counts per status, every status listed even when it is empty, so that the output
  # always has the same shape (0 implicit tells that the search found none).
  n <- function(d, s) sum(d$status == s)
  cat("G: ", n(x$G, "kept"), " kept, ", n(x$G, "redundant"), " redundant, ",
      n(x$G, "implicit"), " implicit\n", sep = "")
  A <- x$A
  cat("A: ", n(A, "kept"), " kept (", sum(A$status == "kept" & A$origin == "declared"),
      " declared, ", sum(A$status == "kept" & A$origin == "implicit"), " implicit), ",
      n(A, "redundant"), " redundant\n", sep = "")
  # Kept equalities without a current row were absorbed by a reduction: say so, since
  # they no longer appear in lim$A although they still define the polytope.
  absorbed <- sum(A$status == "kept" & is.na(A$row))
  if (absorbed > 0L)
    cat("   ", absorbed, " kept equalities absorbed by a reduction (in x0 and Z)\n", sep = "")
  invisible(x)
}


# Initial record of a lim object: every row of the current G and A is kept, at its own
# place. The current rows are taken as the original ones, so a record started on an
# object already reduced by hand refers to the rows of that object.
.lim_trace_init <- function(lim) {
  k <- NROW(lim$G)
  # A may be NULL, or a matrix (or data frame) with no row: no equality in both cases.
  m <- if (length(lim$A) == 0L) 0L else NROW(lim$A)
  G <- data.frame(status = rep("kept", k), step = rep(NA_character_, k),
                  row = seq_len(k), value = rep(NA_real_, k), stringsAsFactors = FALSE)
  A <- data.frame(origin = rep("declared", m), G_row = rep(NA_integer_, m),
                  status = rep("kept", m), step = rep(NA_character_, m),
                  row = seq_len(m), stringsAsFactors = FALSE)
  structure(list(steps = character(0), G = G, A = A), class = "lim_trace")
}


# Record of one pre-processing step. All indices refer to the description that the step
# received (the current rows, not the original ones); the function translates them into
# rows of the record through the column `row`. Arguments:
# - trace: the record before the step (lim$preprocess, or the initial record);
# - step: the name of the step, appended to trace$steps;
# - G_removed: indices of the current rows of G removed by the step;
# - G_status: their status, "redundant" or "implicit" (one value, or one per row);
# - G_value: for each removed row, the value b of the implicit equality g y = b, in the
#   current coordinates (NA for a redundant row);
# - A_added: indices of the current rows of G turned into new equalities, appended at the
#   end of A in this order (the exfoliation and the reduction find implicit equalities);
# - A_redundant: indices of the equalities removed as redundant, in the current A after
#   the new equalities were appended (so that a step may append equalities, then remove
#   the dependent ones, in one record);
# - reduced: TRUE when the step absorbs all the remaining equalities into x0 and Z (the
#   reduction): they stay kept, but have no row any more.
#
# The order of the updates follows the order in which the steps act: rows of G removed,
# equalities appended, redundant equalities removed, then the reduction. The kept rows
# are numbered again after each removal, since the step deletes the removed rows from the
# matrices without permuting the others.
.lim_trace_update <- function(trace, step, G_removed = integer(0), G_status = "redundant",
                              G_value = NA_real_, A_added = integer(0),
                              A_redundant = integer(0), reduced = FALSE) {
  if (is.null(trace)) stop("Internal error: no pre-processing record to update.")
  G <- trace$G
  A <- trace$A
  kG <- sum(!is.na(G$row))                       # number of rows of the current G
  # Original row of G for each current row: current row r is the record row with row r.
  orig_G <- match(seq_len(kG), G$row)

  # Rows of G removed by the step. Their status, step and value are recorded, then the
  # remaining rows are renumbered in their order, as the step keeps them.
  G_removed <- as.integer(G_removed)
  if (length(G_removed) > 0L) {
    if (anyNA(G_removed) || any(G_removed < 1L | G_removed > kG) || anyDuplicated(G_removed))
      stop("Internal error: invalid rows of G removed by step ", step, ".")
    G_status <- rep_len(G_status, length(G_removed))
    if (!all(G_status %in% c("redundant", "implicit")))
      stop("Internal error: a removed row of G must be redundant or implicit.")
    G_value <- rep_len(as.numeric(G_value), length(G_removed))
    i <- orig_G[G_removed]
    G$status[i] <- G_status
    G$step[i] <- step
    G$value[i] <- ifelse(G_status == "implicit", G_value, NA_real_)
    G$row[i] <- NA_integer_
    keep <- !is.na(G$row)
    G$row[keep] <- rank(G$row[keep])
  }

  # New equalities, appended at the end of the current A, each one coming from a row of
  # the current G (taken before the removals above, as the step found it).
  A_added <- as.integer(A_added)
  if (length(A_added) > 0L) {
    if (anyNA(A_added) || any(A_added < 1L | A_added > kG))
      stop("Internal error: invalid rows of G turned into equalities by step ", step, ".")
    mA <- sum(!is.na(A$row))
    A <- rbind(A, data.frame(origin = "implicit", G_row = orig_G[A_added], status = "kept",
                             step = step, row = mA + seq_along(A_added),
                             stringsAsFactors = FALSE))
  }

  # Equalities removed as redundant, among the current ones (new ones included).
  A_redundant <- as.integer(A_redundant)
  if (length(A_redundant) > 0L) {
    mA <- sum(!is.na(A$row))
    if (anyNA(A_redundant) || any(A_redundant < 1L | A_redundant > mA) ||
        anyDuplicated(A_redundant))
      stop("Internal error: invalid redundant equalities in step ", step, ".")
    i <- match(A_redundant, A$row)
    A$status[i] <- "redundant"
    A$step[i] <- step
    A$row[i] <- NA_integer_
    keep <- !is.na(A$row)
    A$row[keep] <- rank(A$row[keep])
  }

  # A reduction moves to the coordinates of {Ax = B}: the kept equalities are absorbed
  # into x0 and Z, and the current A is empty. Their status stays "kept", since they
  # still define the polytope.
  if (reduced) A$row <- rep(NA_integer_, nrow(A))

  G$row <- as.integer(G$row)
  A$row <- as.integer(A$row)
  rownames(A) <- NULL
  structure(list(steps = c(trace$steps, step), G = G, A = A), class = "lim_trace")
}
