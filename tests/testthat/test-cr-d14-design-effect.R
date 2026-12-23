test_that("harvest() reports a finite design_effect", {
  set.seed(6); n <- 500
  df <- data.frame(a = factor(sample(c("x", "y", "z"), n, TRUE)),
                   b = factor(sample(c("p", "q"), n, TRUE)))
  tg <- list(a = c(x = 1/3, y = 1/3, z = 1/3), b = c(p = .5, q = .5))
  r <- attr(suppressWarnings(harvest(df, tg, method = "raking", max_iterations = 200)), "result")
  expect_true(is.finite(r$design_effect))
  expect_gt(r$design_effect, 0)
})

test_that("levels without rows do not change deff_H, and a one-level margin adds nothing", {
  set.seed(6); n <- 60L
  df <- data.frame(a = sample(c("x", "y", "z"), n, TRUE), b = sample(c("p", "q"), n, TRUE), one = "k")
  w <- runif(n, .5, 2); y <- rnorm(n)
  tg <- list(a = c(x = 1, y = 1, z = 1), b = c(p = 1, q = 1))  # any numbers: only the level names count
  want <- design_effect(w, y, df, tg)
  expect_identical(design_effect(w, y, df, list(a = c(e1 = 1, x = 1, e2 = 1, y = 1, z = 1), b = tg$b)), want)
  empty <- stats::setNames(numeric(50000), paste0("e", 1:50000))  # a matrix of level x level needs 10 GB
  expect_identical(design_effect(w, y, df, list(a = c(tg$a, empty), b = tg$b)), want)
  expect_equal(design_effect(w, y, df, c(tg, list(one = c(k = 1)))), want, tolerance = 1e-12)
  expect_identical(design_effect(1:3, c(1, 5, 2), data.frame(g = c("a", "b", "c")),
                                 list(g = c(a = .2, b = .3, c = .4, d = .1))), 0)
  expect_error(design_effect(w, y, df, list(a = c(x = 1, y = 1))), "value without a target: 'z'")
  df$a[1] <- NA
  expect_error(design_effect(w, y, df, tg), "contains NA")
})
