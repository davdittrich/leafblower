test_that("harvest(method='oris') returns algorithm='oris'", {
  set.seed(1L)
  n   <- 500L
  df  <- data.frame(x = factor(sample(c("a", "b", "c"), n, replace = TRUE)))
  tgt <- list(x = c(a = 0.4, b = 0.35, c = 0.25))
  r   <- harvest(df, tgt, method = "oris",
                 convergence = list(metric = "max_err", absolute = 1e-6),
                 attach_weights = FALSE)
  expect_equal(attr(r, "algorithm"), "oris")
})
