## GH1-F33 (leafblower-5gyp.35): a zero-target category must leave finite weights
## on every ORIS sweep. R has no FP-flag reader, so this is a guard that is
## green at the base; the red proof is python/leafblower/test_oris_fe_invalid.py.

d2p <- function(n = 300L) {
  i <- seq_len(n) - 1L
  list(
    df = data.frame(a = factor(i %% 3L, levels = 0:2), b = factor(i %% 2L, levels = 0:1)),
    dw = 0.2 + (37L * i) %% 11L,
    tg = list(a = c("0" = .6, "1" = .4, "2" = 0), b = c("0" = .5, "1" = .5)))
}

test_that("oris keeps a zero-target category at zero", {
  fx <- d2p()
  w <- suppressWarnings(harvest(fx$df, fx$tg, method = "oris", design_weights = fx$dw,
                                max_weight = 50, max_iterations = 200L))$weights
  expect_true(all(is.finite(w)))
  expect_equal(sum(w[fx$df$a == "2"]), 0)
  expect_equal(sum(w), nrow(fx$df), tolerance = 1e-9)
})

test_that("a positive target whose scaled mass underflows does not raise", {
  df <- data.frame(a = factor(c(0, 1)))
  r <- suppressWarnings(harvest(df, list(a = c("0" = 5e-324, "1" = 1)),
                                method = "oris", design_weights = c(.125, .125)))
  expect_true(all(is.finite(r$weights)))
})
