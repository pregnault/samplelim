# Tests on the record of the pre-processing (lim.trace, .lim_trace_init, .lim_trace_update) ----

# The square [0, 1]^2 as Gx >= H, with a duplicated bound (row 5 = row 1), and a third
# variable fixed by an equality x3 = 1/2 written twice (the second row is redundant).
.lim_sq <- function() list(G = cbind(rbind(diag(2), -diag(2), c(1, 0)), 0),
                           H = c(0, 0, -1, -1, 0),
                           A = rbind(c(0, 0, 1), c(0, 0, 2)), B = c(0.5, 1))

test_that(".lim_trace_init keeps every row at its place", {
  tr <- .lim_trace_init(.lim_sq())
  expect_s3_class(tr, "lim_trace")
  expect_identical(tr$steps, character(0))
  expect_identical(tr$G$status, rep("kept", 5))
  expect_identical(tr$G$row, 1:5)
  expect_true(all(is.na(tr$G$step)) && all(is.na(tr$G$value)))
  expect_identical(tr$A$origin, rep("declared", 2))
  expect_identical(tr$A$status, rep("kept", 2))
  expect_identical(tr$A$row, 1:2)
  expect_true(all(is.na(tr$A$G_row)))
})

test_that(".lim_trace_init works without equalities", {
  for (A in list(NULL, matrix(numeric(0), 0, 3))) {
    lim <- .lim_sq(); lim$A <- A; lim$B <- NULL
    tr <- .lim_trace_init(lim)
    expect_identical(nrow(tr$A), 0L)
    expect_identical(names(tr$A), c("origin", "G_row", "status", "step", "row"))
    expect_identical(nrow(tr$G), 5L)
  }
})

test_that("lim.trace returns the initial record of a raw lim object, and checks it", {
  lim <- .lim_sq()
  expect_identical(lim.trace(lim), .lim_trace_init(lim))
  lim$preprocess <- .lim_trace_update(.lim_trace_init(lim), "exfoliate", G_removed = 5)
  expect_identical(lim.trace(lim), lim$preprocess)
  expect_error(lim.trace(list(G = diag(2))), "components G and H")
})

test_that(".lim_trace_update records removed rows of G and renumbers the others", {
  tr <- .lim_trace_update(.lim_trace_init(.lim_sq()), "exfoliate",
                          G_removed = c(5, 2), G_status = c("redundant", "implicit"),
                          G_value = c(NA, 0))
  expect_identical(tr$steps, "exfoliate")
  expect_identical(tr$G$status, c("kept", "implicit", "kept", "kept", "redundant"))
  expect_identical(tr$G$step, c(NA, "exfoliate", NA, NA, "exfoliate"))
  expect_identical(tr$G$row, c(1L, NA, 2L, 3L, NA))
  expect_identical(tr$G$value, c(NA, 0, NA, NA, NA))
  # A second step refers to the current rows: current row 2 is original row 3.
  tr2 <- .lim_trace_update(tr, "reduce", G_removed = 2)
  expect_identical(tr2$steps, c("exfoliate", "reduce"))
  expect_identical(tr2$G$status, c("kept", "implicit", "redundant", "kept", "redundant"))
  expect_identical(tr2$G$row, c(1L, NA, NA, 2L, NA))
})

test_that(".lim_trace_update records new, redundant and absorbed equalities", {
  lim <- .lim_sq()
  # Rows 1 and 3 of G turned into equalities (appended as rows 3 and 4 of A), the second
  # declared equality and the first new one removed as redundant, in one step.
  tr <- .lim_trace_update(.lim_trace_init(lim), "exfoliate",
                          G_removed = c(1, 3), G_status = "implicit", G_value = c(0, -1),
                          A_added = c(1, 3), A_redundant = c(2, 3))
  expect_identical(tr$A$origin, c("declared", "declared", "implicit", "implicit"))
  expect_identical(tr$A$G_row, c(NA, NA, 1L, 3L))
  expect_identical(tr$A$status, c("kept", "redundant", "redundant", "kept"))
  expect_identical(tr$A$step, c(NA, "exfoliate", "exfoliate", "exfoliate"))
  expect_identical(tr$A$row, c(1L, NA, NA, 2L))
  expect_identical(tr$G$value, c(0, NA, -1, NA, NA))
  # The reduction absorbs the kept equalities: still kept, without a current row.
  tr2 <- .lim_trace_update(tr, "reduce", reduced = TRUE)
  expect_identical(tr2$A$status, tr$A$status)
  expect_true(all(is.na(tr2$A$row)))
  # An equality found after the reduction comes back as row 1 of the new A, and its
  # original row of G is found through the current numbering (current row 2 = row 4).
  tr3 <- .lim_trace_update(tr2, "exfoliate", G_removed = 2, G_status = "implicit",
                           G_value = 1, A_added = 2)
  expect_identical(tr3$A$row, c(NA, NA, NA, NA, 1L))
  expect_identical(tr3$A$G_row[5], 4L)
  expect_identical(tr3$steps, c("exfoliate", "reduce", "exfoliate"))
})

test_that(".lim_trace_update refuses invalid indices", {
  tr <- .lim_trace_init(.lim_sq())
  expect_error(.lim_trace_update(tr, "exfoliate", G_removed = 6), "invalid rows of G")
  expect_error(.lim_trace_update(tr, "exfoliate", G_removed = c(1, 1)), "invalid rows of G")
  expect_error(.lim_trace_update(tr, "exfoliate", G_removed = 1, G_status = "kept"),
               "redundant or implicit")
  expect_error(.lim_trace_update(tr, "exfoliate", A_redundant = 3), "redundant equalities")
  expect_error(.lim_trace_update(NULL, "exfoliate"), "no pre-processing record")
})

test_that("print.lim_trace shows the steps and the counts per status", {
  lim <- .lim_sq()
  expect_output(print(lim.trace(lim)), "steps: none")
  expect_output(print(lim.trace(lim)), "G: 5 kept, 0 redundant, 0 implicit")
  tr <- .lim_trace_update(.lim_trace_init(lim), "exfoliate", G_removed = 5, A_redundant = 2)
  tr <- .lim_trace_update(tr, "reduce", reduced = TRUE)
  out <- capture.output(res <- print(tr))
  expect_identical(res, tr)
  expect_match(out[1], "exfoliate, reduce")
  expect_match(out[2], "G: 4 kept, 1 redundant, 0 implicit")
  expect_match(out[3], "A: 1 kept \\(1 declared, 0 implicit\\), 1 redundant")
  expect_match(out[4], "1 kept equalities absorbed")
})
