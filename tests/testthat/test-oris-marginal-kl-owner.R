# GH1-T3 (leafblower-5gyp.8): marginal_kl has one owner. The ORIS convergence check,
# compute_cell_metrics and result$margin_kl all use the smoothed per-bin term
# of kl_bin (gh1_kl in helper-gh1-fixtures.R).
# Before this change oris_solve kept an inline loop that dropped bins with achieved
# share S <= 1e-300, so a near-empty bin with a positive target contributed nothing.

test_that("marginal_kl counts a near-zero achieved bin", {
  x <- .Call(getNativeSymbolInfo("C_lbw_metric_probe", "leafblower")$address, list(c(0L, 1L, 1L, 1L)),
             list(c(.1, .9)), c(1e-100, 4 / 3, 4 / 3, 4 / 3), 4, 0L, 1, numeric(0))
  expect_equal(x$metrics[["marginal_kl"]], gh1_kl(c(.1, .9), c(0, 1)), tolerance = 1e-10)
})

test_that("R margin_kl of the returned weights equals the reported marginal_kl (K=3, no NA)", {
  set.seed(31L); n <- 600L
  df <- data.frame(
    a = factor(sample(c("x", "y", "z"), n, TRUE, prob = c(0.5, 0.3, 0.2))),
    b = factor(sample(c("M", "F"), n, TRUE, prob = c(0.6, 0.4))),
    c = factor(sample(c("p", "q", "r"), n, TRUE))
  )
  tg <- list(a = c(x = 0.4, y = 0.35, z = 0.25),
             b = c(M = 0.5, F = 0.5),
             c = c(p = 0.3, q = 0.3, r = 0.4))
  m <- "oris"
  r <- harvest(df, tg, method = m, max_iterations = 400L,
               convergence = list(metric = "marginal_kl", tol = 1e-12),
               attach_weights = FALSE)
  res <- attr(r, "result")
  # the returned candidate is the best iterate; its summed KL is best_error
  expect_equal(res$margin_kl, res$best_error, tolerance = 1e-8, info = m)
})
