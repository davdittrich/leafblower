# GH1-F19 (leafblower-5gyp.18): a negative design weight is rejected, never used.
# Owners: validate_calibrate_inputs (src/validation.cpp), design_effect_compute
# (src/design_effect.cpp); standalone aggregators get one R helper.

# 39-arg C_rk_calibrate call (mirrors test-cr-wave10-call-guards.R) resized to n = 20.
.f19_call <- function(method, w) {
  callr::r(function(method, w) {
    library(leafblower)
    n <- 20L
    args <- list(
      list(as.integer(rep(c(0L, 1L), length.out = n))), 2L, list(c(0.5, 0.5)), n,
      0.0, 5.0, method, 0L, 10L, w,
      -1.0, -1.0, 1e-6, 0L,
      1L, 1.0, 1.0, 0.5,
      "round_robin", "fixed", 1.0, 1.0, 0.5,
      0.001, 0.0, 0L, 1L, 0L,
      0L, 0L, 1.0, 0.3, 1.5, -1.0, 20L, 2L,
      0L, 1e-8, 0.0)
    tryCatch({
      do.call(function(...) .Call("C_rk_calibrate", ..., PACKAGE = "leafblower"), args)
      "OK"
    }, error = function(e) paste0("ERR:", conditionMessage(e)))
  }, args = list(method = method, w = w))
}

methods <- c("raking", "oris", "oris_soft", "sinkhorn", "chebyshev", "greg",
             "greenkhorn", "logit", "newton_kl", "auto")

test_that("every solver rejects a negative design weight at the .Call boundary", {
  skip_if_not_installed("callr")
  for (m in methods) {
    res <- .f19_call(m, c(-0.1, rep(1, 19)))
    expect_true(startsWith(res, "ERR:"), info = paste(m, res))
    expect_match(res, "weights[0] = -0.1 is negative", fixed = TRUE, info = m)
  }
})

test_that("zero and negative zero design weights stay valid", {
  skip_if_not_installed("callr")
  expect_equal(.f19_call("raking", c(0, rep(1, 19))), "OK")
  expect_equal(.f19_call("raking", c(-0, rep(1, 19))), "OK")
})

test_that("design_effect owner rejects a negative weight even when the sum is positive", {
  expect_error(.Call("C_rk_design_effect", c(-1, 2), NULL, NULL, NULL, 0L, PACKAGE = "leafblower"),
               "weights[0] = -1 is negative", fixed = TRUE)
  expect_error(design_effect(c(-1, 2)), "weights[0] = -1 is negative", fixed = TRUE)
  expect_error(effective_sample_size(c(-1, 2)), "weights[0] = -1 is negative", fixed = TRUE)
  expect_true(is.finite(design_effect(c(0, 1, 1))))
})

test_that("standalone aggregators reject a negative weight", {
  d <- data.frame(a = factor(rep(c("x", "y"), length.out = 20)))
  tg <- list(a = c(x = .5, y = .5))
  w <- c(-5, rep(1, 19))
  expect_error(diagnose_weights(d, tg, w), "non-negative")
  expect_error(get_current_miss(d, tg, w), "non-negative")
  expect_error(weighted_pct(d$a, w), "non-negative")
  w1 <- rep(1, 20)
  expect_no_error(diagnose_weights(d, tg, w1))
  expect_no_error(get_current_miss(d, tg, w1))
  expect_no_error(weighted_pct(d$a, w1))
})
