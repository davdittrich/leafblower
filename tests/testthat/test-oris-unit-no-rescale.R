# GH #1 N1: ORIS returns finalize_weights_buf(final iterate) once. In
# bounds_mode = "unit" there is no rescale to sum n after the per-cell water-fill;
# a cell with no room keeps its bounds and sum w may differ from n.

test_that("unit mode, no room: bounds win and sum w is not rescaled to n", {
  df <- data.frame(x = factor(c("a", "a", "b", "b")))
  res <- suppressWarnings(
    harvest(df, list(x = c(a = .25, b = .75)), method = "oris",
            design_weights = c(2.55, .05, 1.35, .05),
            min_weight = .3, max_weight = 1.1, bounds_mode = "unit",
            max_iterations = 10L))
  # Hand derivation (calib_dispatch.hpp finalize_weights_buf): the cell caps
  # (2 * 1.1 = 2.2 per cell) leave a feasible iterate of mass 1.8 / 2.2, so each
  # cell holds one weight above 1.1 and one below .3: the water-fill pins them
  # (L433-438), n_free == 0 breaks (L447), result 1.1 / .3 per cell, sum 2.8.
  expect_equal(res$weights, c(1.1, .3, 1.1, .3), tolerance = 1e-10)
  expect_equal(sum(res$weights), 2.8, tolerance = 1e-10)
  expect_equal(attr(res, "result")$status, 5L)  # unit regate: returned error .25
})

test_that("unit mode, with room: sum w = n and every weight in bounds", {
  set.seed(404); n <- 500L
  d <- c(runif(n - 5, .5, 1.5), rexp(5, rate = .2))
  df <- data.frame(a = sample(letters[1:3], n, TRUE, prob = c(.5, .3, .2)),
                   b = sample(letters[1:3], n, TRUE, prob = c(.3, .4, .3)))
  res <- suppressWarnings(
    harvest(df, list(a = c(a = .4, b = .35, c = .25), b = c(a = .33, b = .33, c = .34)),
            method = "oris", design_weights = d, min_weight = .3, max_weight = 3,
            bounds_mode = "unit", max_iterations = 500L,
            convergence = list(absolute = 1e-5)))
  expect_lt(abs(sum(res$weights) - n), 1e-10 * n)
  expect_true(all(res$weights >= .3 - 1e-12 & res$weights <= 3 + 1e-12))
})
