# raking with a target outside the masses that its bounds allow ends with status 5, not 0.

test_that("a rare category that its floor keeps above the target ends with status 5 (jy0m.1)", {
  # Rare category 'r' ≈1.4% empirical, target 0.005, min_weight=0.7. Best achievable
  # r-mass is min_weight·n_r ≈ 0.7·0.014 ≈ 0.0098 > target 0.005 ⇒ no weights
  # within the bounds meet the r target. The miss (about 0.0048) is small but above the tolerance.
  set.seed(11); n <- 20000L
  df <- data.frame(
    a = factor(sample(c("p", "q", "r"), n, TRUE, prob = c(0.5, 0.486, 0.014))),
    b = factor(sample(c("s", "t"), n, TRUE)))
  tg <- list(a = c(p = 0.4, q = 0.595, r = 0.005), b = c(s = 0.5, t = 0.5))
  w <- suppressWarnings(harvest(df, tg, method = "raking",
                                min_weight = 0.7, max_weight = 1.3,
                                max_iterations = 500L, attach_weights = FALSE))
  r <- attr(w, "result")
  expect_equal(r$status, 5L)          # stopped without progress
})

test_that("the same problem at the default bounds is met (jy0m.1)", {
  # With min_weight 0, category r can reach its target.
  set.seed(11); n <- 20000L
  df <- data.frame(
    a = factor(sample(c("p", "q", "r"), n, TRUE, prob = c(0.5, 0.486, 0.014))),
    b = factor(sample(c("s", "t"), n, TRUE)))
  tg <- list(a = c(p = 0.4, q = 0.595, r = 0.005), b = c(s = 0.5, t = 0.5))
  w <- suppressWarnings(harvest(df, tg, method = "raking",
                                max_iterations = 500L, attach_weights = FALSE))
  r <- attr(w, "result")
  expect_equal(r$status, 0L)          # feasible ⇒ RK_OK
  expect_lt(r$max_error, 1e-2)
})

test_that("tight-but-satisfiable bounds converge → RK_OK (jy0m.1)", {
  # Near-uniform empirical + uniform targets under tight bounds [0.7, 1.5]: every
  # margin's target ratio ≈ 1 ∈ [0.7, 1.5] ⇒ box-feasible; must still converge RK_OK.
  set.seed(1); n <- 2000L
  df <- data.frame(a = factor(sample(c("p", "q", "r"), n, TRUE)),
                   b = factor(sample(c("s", "t"), n, TRUE)))
  tg <- list(a = c(p = 1/3, q = 1/3, r = 1/3), b = c(s = .5, t = .5))
  w <- suppressWarnings(harvest(df, tg, method = "raking",
                                min_weight = 0.7, max_weight = 1.5,
                                max_iterations = 500L, attach_weights = FALSE))
  r <- attr(w, "result")
  expect_equal(r$status, 0L)          # tight but satisfiable ⇒ RK_OK, not STALL
  expect_lt(r$max_error, 1e-2)
})
