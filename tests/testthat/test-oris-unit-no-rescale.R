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
  # Hand derivation (calib_dispatch.hpp). The ORIS iterate keeps cell a at its
  # target mass 1 and caps cell b at 2 * 1.1 = 2.2, total 3.2. finalize_weights_buf
  # scales to n (L497): cell masses S = (1.25, 2.75). Cell b has S >= sum of hi
  # = 2.2, so kl_box_project (L425) returns both units at 1.1 (no room: bounds
  # win). Cell a: v = d * X/X_init * 1.25 = (1.226, .024); trial t = v has
  # Up = 1.226 - 1.1 = .126 < Dn = .3 - .024 = .276, so the lower unit is fixed
  # at .3 and the free unit takes S - .3 = .95 (exact KL fill, mass 1.25 kept).
  # No rescale follows: sum w = 1.25 + 2.2 = 3.45.
  expect_equal(res$weights, c(.95, .3, 1.1, 1.1), tolerance = 1e-10)
  expect_equal(sum(res$weights), 3.45, tolerance = 1e-10)
  expect_equal(attr(res, "result")$status, 4L)  # returned error .11 at the full budget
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
