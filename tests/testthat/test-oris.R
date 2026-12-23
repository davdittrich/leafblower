test_that("ORIS converges: 1 margin, 2 cats, no bounds", {
  set.seed(42)
  n   <- 100L
  df  <- data.frame(x = factor(sample(c("a","b"), n, replace=TRUE, prob=c(0.7,0.3))))
  tgt <- list(x = c(a=0.5, b=0.5))
  result <- harvest(df, tgt, method="oris", convergence = list(metric = "max_err", absolute = 1e-6))
  expect_true(attr(result, "algorithm") == "oris")
  diag <- diagnose_weights(result, tgt, result$weights)
  expect_true(all(abs(diag$error_weighted) < 1e-6))
})

test_that("ORIS respects max_weight=2 on tight bounds", {
  set.seed(7)
  n   <- 10000L
  df  <- data.frame(
    age = factor(sample(c("Y","M","O"), n, replace=TRUE, prob=c(0.40,0.33,0.27))),
    sex = factor(sample(c("M","F"), n, replace=TRUE, prob=c(0.55,0.45))),
    edu = factor(sample(c("HS","Col","Grad"), n, replace=TRUE, prob=c(0.4,0.4,0.2)))
  )
  tgt <- list(
    age = c(Y=0.33, M=0.34, O=0.33),
    sex = c(M=0.50, F=0.50),
    edu = c(HS=0.35, Col=0.45, Grad=0.20)
  )
  result <- harvest(df, tgt, method="oris", max_weight=2, convergence = list(metric = "max_err", absolute = 1e-6))
  expect_true(max(result$weights) <= 2.0 + 1e-8)
  diag <- diagnose_weights(result, tgt, result$weights)
  expect_true(all(abs(diag$error_weighted) < 1e-6))
})

test_that("ORIS respects min_weight=0.5", {
  set.seed(3)
  n   <- 10000L
  df  <- data.frame(
    x = factor(sample(c("a","b","c","d","e"), n, replace=TRUE))
  )
  tgt <- list(x = c(a=0.2, b=0.2, c=0.2, d=0.2, e=0.2))
  result <- harvest(df, tgt, method="oris", min_weight=0.5, max_weight=5, convergence = list(metric = "max_err", absolute = 1e-6))
  expect_true(min(result$weights) >= 0.5 - 1e-8)
  diag <- diagnose_weights(result, tgt, result$weights)
  expect_true(all(abs(diag$error_weighted) < 1e-6))
})

test_that("ORIS output weights have mean=1 and respect bounds", {
  set.seed(5L)
  n   <- 1000L
  df  <- data.frame(x = factor(sample(c("a", "b", "c"), n, replace = TRUE)))
  tgt <- list(x = c(a = 0.5, b = 0.3, c = 0.2))
  res <- leafblower::harvest(df, tgt, method = "oris",
                              max_weight = 2.0, min_weight = 0.2,
                              convergence = list(metric = "max_err", absolute = 1e-6),
                              attach_weights = FALSE)
  # mean=1 is guaranteed by both the old fixup loop and the new Dykstra projection;
  # this test guards against regressions in the P2 refactor.
  expect_equal(mean(res), 1.0, tolerance = 1e-10)
  expect_true(max(res) <= 2.0 + 1e-8)
  expect_true(min(res) >= 0.2 - 1e-8)
})

test_that("B11: X_prev initialized from X_init not zeros at the first sweep", {
  # A nearly-converged problem: targets match empirical proportions.
  # With bug: X_prev=zeros → pct_change huge on iter=1 → convergence check corrupted.
  # With fix: X_prev=X_init → pct_change reflects real change from X_init.
  result <- harvest(
    data.frame(x = factor(c("A","A","B","B","B")), w=rep(1,5)),
    target = list(x = c(A=0.4, B=0.6)),
    method = "oris",
    max_iterations = 5L,
    convergence = list(rule="improvement", pct=0.5)
  )
  # With correct X_prev initialization, already-calibrated input converges at iter=1.
  expect_lte(attr(result,"result")$iterations, 3L)
})

test_that("oris reaches the best fit under a tight cap that rules the targets out (GH1-F78)", {
  set.seed(31415)
  n <- 5000
  K <- 5
  data <- data.frame(
    v1 = factor(sample(1:4, n, replace = TRUE)),
    v2 = factor(sample(1:3, n, replace = TRUE)),
    v3 = factor(sample(1:5, n, replace = TRUE)),
    v4 = factor(sample(1:2, n, replace = TRUE)),
    v5 = factor(sample(1:6, n, replace = TRUE))
  )
  target <- list(
    v1 = c("1"=0.1, "2"=0.4, "3"=0.4, "4"=0.1),
    v2 = c("1"=0.5, "2"=0.3, "3"=0.2),
    v3 = c("1"=0.1, "2"=0.1, "3"=0.4, "4"=0.3, "5"=0.1),
    v4 = c("1"=0.7, "2"=0.3),
    v5 = c("1"=0.05, "2"=0.05, "3"=0.5, "4"=0.2, "5"=0.15, "6"=0.05)
  )
  w <- suppressWarnings(harvest(data, target, max_weight = 2, method = "oris", max_iterations = 500,
                                convergence = list(metric = "max_err", absolute = 1e-12), attach_weights = FALSE))
  expect_lte(attr(w, "result")$max_error, .1645)
})

# ──────────────────────────────────────────────────────────────────────────────
# CR-A6 (mxcl.6): oris must report max_error consistent with the RETURNED,
# capacity-clamped weights, also on a tight/infeasible problem where the
# unconstrained sweep and the clamped output diverge.
# ──────────────────────────────────────────────────────────────────────────────

test_that("oris reports max_error consistent with returned weights (CR-A6)", {
  set.seed(99)
  n <- 1000L
  # n/M_cell ~ 83 -> log path under natural dispatch; tight max_weight makes
  # the unconstrained sweep and the bounds-clamped output diverge.
  x <- factor(sample(c("H", "L"), n, replace = TRUE, prob = c(0.7, 0.3)))
  y <- factor(sample(c("P", "Q"), n, replace = TRUE, prob = c(0.3, 0.7)))
  z <- factor(sample(c("M", "N", "O"), n, replace = TRUE, prob = c(0.5, 0.3, 0.2)))
  data <- data.frame(x = x, y = y, z = z)
  target <- list(x = c(H = 0.4, L = 0.6),
                 y = c(P = 0.7, Q = 0.3),
                 z = c(M = 0.4, N = 0.35, O = 0.25))

  w <- suppressWarnings(harvest(data, target, method = "oris", accelerate = FALSE,
                                max_iterations = 500L, min_weight = 0.5, max_weight = 1.5,
                                attach_weights = FALSE, verbose = 0))
  r <- attr(w, "result")

  # Achieved max margin error recomputed from the RETURNED weights.
  Wt <- sum(w)
  achieved <- max(vapply(names(target), function(v) {
    max(abs(tapply(w, data[[v]], sum)[names(target[[v]])] / Wt - target[[v]]))
  }, numeric(1)))

  # Reported max_error must reflect the returned weights.
  expect_lt(abs(r$max_error - achieved), 1e-6)
})
