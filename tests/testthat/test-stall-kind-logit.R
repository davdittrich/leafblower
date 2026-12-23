test_that("logit reports a stall on tight bounds that cannot hold a target", {
  # b=x needs 80, but only 50 rows are x and each holds at most 1.001.
  data <- data.frame(
    a = factor(c(rep("1", 50), rep("2", 50))),
    b = factor(c(rep("x", 50), rep("y", 50)))
  )
  target <- list(a = c("1" = 0.5, "2" = 0.5), b = c(x = 0.8, y = 0.2))
  w <- suppressWarnings(harvest(data, target, method = "logit", min_weight = 0.999, max_weight = 1.001,
                                convergence = list(metric = "max_err", improvement = 1e-15), attach_weights = FALSE))
  r <- attr(w, "result")
  expect_identical(r$status, 5L)
  expect_identical(r$convergence_used$convergence_reason, "stall")
  expect_lte(max(w), 1.001 + 1e-9)
})
