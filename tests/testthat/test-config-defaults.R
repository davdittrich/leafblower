test_that("the default scheduler is round_robin", {
  set.seed(1)
  n <- 2000
  data <- data.frame(
    a = factor(sample(c("x","y","z"), n, replace = TRUE)),
    b = factor(sample(c("p","q"), n, replace = TRUE))
  )
  target <- list(
    a = c(x = 0.3, y = 0.5, z = 0.2),
    b = c(p = 0.6, q = 0.4)
  )
  baseline <- leafblower::harvest(
    data, target, max_weight = 3, method = "raking",
    convergence = list(metric = "max_err", absolute = 1e-6),
    attach_weights = FALSE
  )
  defaulted <- leafblower::harvest(
    data, target, max_weight = 3, method = "raking",
    scheduler = "round_robin",
    convergence = list(metric = "max_err", absolute = 1e-6),
    attach_weights = FALSE
  )
  expect_equal(as.numeric(baseline), as.numeric(defaulted), tolerance = 1e-12)
})
