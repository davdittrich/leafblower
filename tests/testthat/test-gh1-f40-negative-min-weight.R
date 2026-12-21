# GH1-F40 (leafblower-5gyp.42): a negative min_weight is rejected, never used.
# Owner: validate_calibrate_inputs (src/validation.cpp), reached by the R bridge and the C API.
# Before, the KL solvers returned a weight of -1 with status 0 for min_weight = -1.

.f40_methods <- c("raking", "oris", "oris_soft", "sinkhorn", "chebyshev", "greg",
                  "greenkhorn", "logit", "newton_kl")

.f40_data <- function() {
  list(d = data.frame(a = factor(rep(c("x", "y"), length.out = 20))),
       tg = list(a = c(x = .5, y = .5)),
       dw = c(1, 1, 0, rep(1, 17)))
}

# 39-arg C_rk_calibrate call (mirrors test-gh1-f19-negative-design-weights.R); min_weight is arg 5.
.f40_call <- function(method, min_weight) {
  callr::r(function(method, min_weight) {
    library(leafblower)
    n <- 20L
    args <- list(
      list(as.integer(rep(c(0L, 1L), length.out = n))), 2L, list(c(0.5, 0.5)), n,
      min_weight, 5.0, method, 0L, 10L, rep(1, n),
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
  }, args = list(method = method, min_weight = min_weight))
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
  skip_if_not_installed("callr")
  for (m in .f40_methods) {
    res <- .f40_call(m, -1.0)
    expect_true(startsWith(res, "ERR:"), info = paste(m, res))
    expect_match(res, "min_weight must be >= 0; got -1", fixed = TRUE, info = m)
  }
})

test_that("min_weight 0 and -0 stay valid", {
  skip_if_not_installed("callr")
  f <- .f40_data()
  expect_equal(.f40_call("raking", 0.0), "OK")
  expect_equal(.f40_call("raking", -0.0), "OK")
  expect_no_error(suppressWarnings(harvest(f$d, f$tg, method = "raking", min_weight = 0)))
  expect_no_error(suppressWarnings(harvest(f$d, f$tg, method = "raking", min_weight = -0)))
})
