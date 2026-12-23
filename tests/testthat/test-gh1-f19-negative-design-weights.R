# GH1-F19 (leafblower-5gyp.18): a negative design weight is rejected, never used.
# Owners: validate_calibrate_inputs (src/validation.cpp), design_effect_compute
# (src/design_effect.cpp); standalone aggregators get one R helper.

methods <- c("raking", "oris", "sinkhorn", "chebyshev", "greg",
             "greenkhorn", "logit", "newton_kl", "auto")

test_that("every solver rejects a negative design weight at the .Call boundary", {
  for (m in methods)
    expect_error(.rk_call(method = m, start_weights = c(-0.1, rep(1, 11))), "weights[0] = -0.1 is negative",
                 fixed = TRUE, info = m)
})

test_that("zero and negative zero design weights stay valid", {
  for (z in c(0, -0)) expect_no_error(.rk_call(start_weights = c(z, rep(1, 11))))
})

test_that("design_effect owner rejects a negative weight even when the sum is positive", {
  expect_error(.Call("C_rk_design_effect", c(-1, 2), NULL, NULL, NULL, 0L, PACKAGE = "leafblower"),
               "weights[0] = -1 is negative", fixed = TRUE)
  expect_error(design_effect(c(-1, 2)), "weights[0] = -1 is negative", fixed = TRUE)
  expect_error(effective_sample_size(c(-1, 2)), "weights[0] = -1 is negative", fixed = TRUE)
  expect_true(is.finite(design_effect(c(0, 1, 1))))
})

test_that("standalone aggregators reject a negative or non-finite weight", {
  d <- data.frame(a = factor(rep(c("x", "y"), length.out = 20)))
  tg <- list(a = c(x = .5, y = .5))
  for (bad in c(-5, NA, NaN, Inf)) {
    w <- c(bad, rep(1, 19))
    expect_error(diagnose_weights(d, tg, w), "finite and non-negative")
    expect_error(get_current_miss(d, tg, w), "finite and non-negative")
    expect_error(weighted_pct(d$a, w), "finite and non-negative")
  }
  w1 <- rep(1, 20)
  expect_no_error(diagnose_weights(d, tg, w1))
  expect_no_error(get_current_miss(d, tg, w1))
  expect_no_error(weighted_pct(d$a, w1))
})
