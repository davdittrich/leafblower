# GH1-T3 (leafblower-5gyp.8): marginal_kl has one owner. The ORIS convergence check,
# compute_cell_metrics and the R margin_kl helper all use the smoothed per-bin term
#   T * log((T + eps) / (S + eps)),  eps = 1e-10,  summed over bins with T > 0.
# Before this change oris_solve kept an inline loop that dropped bins with achieved
# share S <= 1e-300, so a near-empty bin with a positive target contributed nothing.

smoothed_kl <- function(T, S, eps = 1e-10) {
  pos <- T > 0
  sum(T[pos] * log((T[pos] + eps) / (S[pos] + eps)))
}

test_that("first-check marginal_kl counts a near-zero achieved bin (oris, oris_soft)", {
  df <- data.frame(g = factor(c("a", "b", "b", "b")))
  tg <- list(g = c(a = 0.1, b = 0.9))
  # Start mass of bin a is 1e-100: the first check sees S_a ~ 3e-101, S_b = 1.
  expected <- smoothed_kl(c(0.1, 0.9), c(0, 1))
  for (m in c("oris", "oris_soft")) {
    r <- suppressWarnings(harvest(df, tg, method = m,
                                  start_weights = c(1e-100, 4 / 3, 4 / 3, 4 / 3),
                                  convergence = list(metric = "marginal_kl"),
                                  attach_weights = FALSE))
    first <- attr(r, "result")$metric_first_check
    expect_equal(first, expected, tolerance = 1e-10, info = m)
  }
})

test_that("R margin_kl of the returned weights equals the reported marginal_kl (K=3, no NA)", {
  set.seed(31L); n <- 600L
  df <- data.frame(
    a = factor(sample(c("x", "y", "z"), n, TRUE, prob = c(0.5, 0.3, 0.2))),
    b = factor(sample(c("M", "F"), n, TRUE, prob = c(0.6, 0.4))),
    c = factor(sample(c("p", "q", "r"), n, TRUE))
  )
  tg <- list(a = c(x = 0.4, y = 0.35, z = 0.25),
             b = c(M = 0.5, F = 0.5),
             c = c(p = 0.3, q = 0.3, r = 0.4))
  for (m in c("oris", "oris_soft")) {
    r <- harvest(df, tg, method = m, max_iterations = 400L,
                 convergence = list(metric = "marginal_kl", tol = 1e-12),
                 attach_weights = FALSE)
    res <- attr(r, "result")
    # the returned candidate is the best iterate; its summed KL is best_error
    expect_equal(res$margin_kl, res$best_error, tolerance = 1e-8, info = m)
  }
})

test_that("margin_kl: an absent bin with a positive target counts as zero mass (finite)", {
  set.seed(5L); n <- 60L
  df <- data.frame(
    a = factor(sample(c("x", "y"), n, TRUE), levels = c("x", "y", "z")),
    b = factor(sample(c("p", "q"), n, TRUE))
  )
  tg <- list(a = c(x = 0.4, y = 0.4, z = 0.2), b = c(p = 0.5, q = 0.5))
  w <- runif(n, 0.5, 2)
  qm <- leafblower:::compute_quality_metrics(w, tg, df)
  Wa <- as.vector(tapply(w, df$a, sum)[c("x", "y")]) / sum(w)
  Wb <- as.vector(tapply(w, df$b, sum)[c("p", "q")]) / sum(w)
  exp_kl <- smoothed_kl(c(0.4, 0.4, 0.2), c(Wa, 0)) + smoothed_kl(c(0.5, 0.5), Wb)
  expect_true(is.finite(qm$margin_kl))
  expect_equal(qm$margin_kl, exp_kl, tolerance = 1e-12)
})

test_that("margin_kl: NA rows leave the target a share of the non-NA weight (denominator unchanged)", {
  set.seed(7L); n <- 300L
  a <- sample(c("x", "y", "z"), n, TRUE, prob = c(0.5, 0.3, 0.2))
  a[sample(n, 60L)] <- NA
  df <- data.frame(a = factor(a))
  tg <- list(a = c(x = 0.5, y = 0.3, z = 0.2))
  w <- runif(n, 0.5, 2)
  qm <- leafblower:::compute_quality_metrics(w, tg, df)
  ok <- !is.na(a)
  Wk <- as.vector(tapply(w[ok], droplevels(factor(a[ok])), sum)[c("x", "y", "z")]) / sum(w[ok])
  expect_equal(qm$margin_kl, smoothed_kl(c(0.5, 0.3, 0.2), Wk), tolerance = 1e-12)
})
