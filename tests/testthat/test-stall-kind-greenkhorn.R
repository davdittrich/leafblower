test_that("0ai8.1: greenkhorn RK_ERR_STALL emits stall_kl convergence_reason", {
  library(leafblower)
  set.seed(42)
  # Perfectly correlated data: a=1 <-> b=x, a=2 <-> b=y.
  # Conflicting targets (b=0.8/0.2 incompatible with joint structure) force a
  # plateau. The improvement rule fires at iteration 40, before the budget, and the gate on
  # the returned weights demotes it to RK_ERR_STALL.
  data <- data.frame(
    a = factor(c(rep("1", 50), rep("2", 50))),
    b = factor(c(rep("x", 50), rep("y", 50)))
  )
  target <- list(a = c("1" = 0.5, "2" = 0.5), b = c(x = 0.8, y = 0.2))
  w <- harvest(
    data, target,
    method        = "greenkhorn",
    convergence   = list(improvement = 1e-15),
    max_iterations = 50L,
    attach_weights = FALSE
  )
  r <- attr(w, "result")
  expect_equal(r$status, 5L, label = "status must be RK_ERR_STALL=5")
  expect_equal(r$iterations, 40L)
  expect_equal(r$convergence_used$convergence_reason, "stall_kl")
})
