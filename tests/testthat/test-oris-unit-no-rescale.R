# GH #1 N1, GH1-F20: ORIS returns finalize_weights_buf(best candidate) once. In
# bounds_mode = "unit" the cell masses are bounded at total n before the per-cell
# water-fill; nothing rescales after it.

test_that("unit mode, no room: the full cell takes its caps and the other cell takes the rest", {
  df <- data.frame(x = factor(c("a", "a", "b", "b")))
  res <- suppressWarnings(
    harvest(df, list(x = c(a = .25, b = .75)), method = "oris",
            design_weights = c(2.55, .05, 1.35, .05),
            min_weight = .3, max_weight = 1.1, bounds_mode = "unit",
            max_iterations = 10L))
  # Hand derivation: cell b (target 3) takes its cap 2 * 1.1 = 2.2; cell a takes
  # 4 - 2.2 = 1.8, inside [.6, 2.2]. The KL fill of design (2.55, .05) to 1.8 caps row 1
  # at 1.1 and gives row 2 the rest .7, above .3.
  expect_equal(res$weights, c(1.1, .7, 1.1, 1.1), tolerance = 1e-10)
  .expect_total_n(res$weights, 4)
  expect_equal(attr(res, "result")$status, 6L)  # the caps rule the targets out: error .2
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
            convergence = list(metric = "max_err", absolute = 1e-5)))
  expect_lt(abs(sum(res$weights) - n), 1e-10 * n)
  expect_true(all(res$weights >= .3 - 1e-12 & res$weights <= 3 + 1e-12))
})
