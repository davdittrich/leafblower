# CR-D7 (leafblower-j7x8.7): a direct .Call to C_rk_calibrate with n_obs <= 0
# (e.g. -1 or NA_integer_) must produce a graceful R error, NOT a std::terminate
# / R session abort. The std::vector<double> weights(n) allocation sits outside the
# solver try-block, so a negative/NA n would otherwise throw length_error/bad_alloc
# uncaught. Unreachable via harvest() (it enforces nrow >= 1) — direct-.Call only.
# In a subprocess: a regression is a crash.

test_that("direct .Call with n_obs=-1 errors gracefully, no crash (CR-D7)", {
  expect_error(.rk_call_isolated(n_obs = -1L), "n_obs must be a positive integer")
  expect_error(.rk_call_isolated(n_obs = NA_integer_), "'n_obs' must be an integer, not NA")
})
