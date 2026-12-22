# tests/testthat/test-newton-large-first-step.R
# WL-3: targets far from the sample give a large first Newton step.
library(leafblower)

test_that("WL-3: a large first step keeps finite weights and a sane fit", {
  set.seed(1L)
  n  <- 200L
  df <- data.frame(
    a = factor(sample(c("x", "y"), n, TRUE, prob = c(0.85, 0.15))),
    b = factor(sample(c("p", "q"), n, TRUE, prob = c(0.85, 0.15)))
  )
  tgt <- list(a = c(x = 0.15, y = 0.85), b = c(p = 0.15, q = 0.85))
  r <- suppressWarnings(harvest(
    df, tgt,
    method         = "newton_kl",
    max_weight     = 50,
    min_weight     = 0,
    max_iterations = 100L,
    attach_weights = FALSE,
    verbose        = 0L
  ))
  res <- attr(r, "result")
  expect_true(
    all(is.finite(r)),
    label = sprintf(
      "finite weights; min=%.3g max=%.3g",
      min(r), max(r)
    )
  )
  expect_lt(
    res$max_error, 1e-1,
    label = sprintf("sane fit; got %.3e", res$max_error)
  )
})
