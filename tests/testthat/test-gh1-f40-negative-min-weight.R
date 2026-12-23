# GH1-F40 (leafblower-5gyp.42): a negative min_weight is rejected, never used.
# Owner: validate_calibrate_inputs (src/validation.cpp), reached by the R bridge and the C API.
# Before, the KL solvers returned a weight of -1 with status 0 for min_weight = -1.

.f40_methods <- c("raking", "oris", "sinkhorn", "chebyshev", "greg",
                  "greenkhorn", "logit", "newton_kl")

.f40_data <- function() {
  list(d = data.frame(a = factor(rep(c("x", "y"), length.out = 20))),
       tg = list(a = c(x = .5, y = .5)),
       dw = c(1, 1, 0, rep(1, 17)))
}

test_that("harvest rejects a negative min_weight for every method in both bounds modes", {
  f <- .f40_data()
  for (m in .f40_methods) for (bm in c("unit", "cell")) {
    expect_error(
      suppressWarnings(harvest(f$d, f$tg, method = m, min_weight = -1, max_weight = 5,
                               bounds_mode = bm, design_weights = f$dw)),
      "min_weight must be >= 0; got -1", fixed = TRUE, info = paste(m, bm))
  }
})

test_that("the .Call boundary rejects a negative min_weight with the same error", {
  for (m in .f40_methods)
    expect_error(.rk_call(method = m, min_weight = -1), "min_weight must be >= 0; got -1", fixed = TRUE, info = m)
})

test_that("min_weight 0 and -0 stay valid", {
  f <- .f40_data()
  for (z in c(0, -0)) expect_no_error(.rk_call(min_weight = z))
  expect_no_error(suppressWarnings(harvest(f$d, f$tg, method = "raking", min_weight = 0)))
  expect_no_error(suppressWarnings(harvest(f$d, f$tg, method = "raking", min_weight = -0)))
})
