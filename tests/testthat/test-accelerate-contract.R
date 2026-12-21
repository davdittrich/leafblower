# GH #1 / G1: accelerate = TRUE raises an error for every method without
# acceleration (one C++ predicate in validate_calibrate_inputs owns the list).

.acc_fixture <- function() {
  set.seed(1); n <- 200
  df  <- data.frame(a = factor(sample(c("x", "y"), n, TRUE)),
                    b = factor(sample(c("p", "q"), n, TRUE)))
  tgt <- list(a = c(x = .5, y = .5), b = c(p = .5, q = .5))
  list(df = df, tgt = tgt)
}

test_that("accelerate = TRUE errors for methods without acceleration", {
  f <- .acc_fixture()
  for (m in c("chebyshev", "sinkhorn", "greg", "logit", "newton_kl", "auto"))
    expect_error(harvest(f$df, f$tgt, method = m, accelerate = TRUE),
                 "only supported", info = m)
})

test_that("accelerate = TRUE still runs where acceleration exists", {
  f <- .acc_fixture()
  for (m in c("raking", "greenkhorn", "oris", "oris_soft"))
    expect_no_error(suppressWarnings(
      harvest(f$df, f$tgt, method = m, accelerate = TRUE, attach_weights = FALSE)))
})

test_that("accelerate = FALSE never errors for any method", {
  f <- .acc_fixture()
  for (m in c("chebyshev", "raking"))
    expect_no_error(suppressWarnings(
      harvest(f$df, f$tgt, method = m, accelerate = FALSE, attach_weights = FALSE)))
})
