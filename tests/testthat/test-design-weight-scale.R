# GH1-F16 (leafblower-9lj1): results do not depend on the scale of the design weights.
# Owner of the rule: lbw::normalize_to_sum_n (src/lbw_math.hpp), called at the head of
# dispatch_solver; design_effect_compute takes relative weights and each aggregator sum scales itself.

TINY <- 2^-1074
BIG  <- .Machine$double.xmax

# 38-argument C_rk_calibrate payload (mirrors R/harvest.R; see test-cr-wave10-call-guards.R).
.call_solve <- function(method, d, cap, gid, cats, tgt, max_iter = 500L) {
  .Call(leafblower:::C_rk_calibrate, gid, cats, tgt, length(d),
        0.0, cap, method, 0L, max_iter, d,
        -1.0, -1.0, 1e-6, 0L, 1L, 1.0, 0.5,
        "round_robin", "fixed", 1.0, 1.0, 0.5,
        0.001, 0.0, 0L, 1L, 0L, 0L, 0L, 1.0, 0.3, 1.5, -1.0, 20L, 2L,
        0L, 1e-8, 0.0)
}

test_that("GH1-F16: d and 2d give one result for every method", {
  set.seed(1); n <- 300L
  gid <- list(sample(0:2, n, TRUE), sample(0:3, n, TRUE))
  tgt <- list(c(.5, .3, .2), c(.1, .2, .3, .4))
  for (m in c("oris", "oris_soft", "raking", "sinkhorn", "chebyshev", "greg",
              "greenkhorn", "logit", "newton_kl")) for (cap in c(2, 5)) {
    a <- .call_solve(m, rep(1, n), cap, gid, c(3L, 4L), tgt)
    b <- .call_solve(m, rep(2, n), cap, gid, c(3L, 4L), tgt)
    expect_identical(b$weights, a$weights, label = paste(m, cap, "weights"))
    expect_identical(b$result$status, a$result$status, label = paste(m, cap, "status"))
  }
})

test_that("GH1-F16: a solver's own BADARG return is on the n scale", {
  n <- 2100L; d <- rep(c(1, 3), n / 2)  # over the solvers' limit of 2048 categories
  for (m in c("chebyshev", "logit")) {
    a <- .call_solve(m, d, 5, list(seq_len(n) - 1L), n, list(rep(1 / n, n)))
    b <- .call_solve(m, 2 * d, 5, list(seq_len(n) - 1L), n, list(rep(1 / n, n)))
    expect_identical(a$result$status, 3L, label = m)
    expect_identical(b$result$status, 3L, label = m)
    expect_identical(b$weights, a$weights, label = m)
  }
})

test_that("GH1-F16: harvest() accepts design weights of any positive scale", {
  set.seed(1); n <- 300L
  df <- data.frame(a = sample(c("x", "y", "z"), n, TRUE))
  tg <- list(a = c(x = .5, y = .3, z = .2))
  dn <- runif(n, .5, 2)
  run <- function(d) as.numeric(harvest(df, tg, method = "raking", design_weights = d,
                                        attach_weights = FALSE))
  expect_identical(run(dn * 2^-1000), run(dn))
  expect_equal(run(dn * 1e-18), run(dn), tolerance = 1e-12)
})

test_that("GH1-F16: a positive design weight stays positive; DBL_MAX does not overflow", {
  one <- function(d) as.numeric(harvest(data.frame(a = rep("x", length(d))), list(a = c(x = 1)),
                                        method = "newton_kl", design_weights = d,
                                        max_weight = 100, attach_weights = FALSE))
  expect_gt(one(c(TINY, 7.8, .1, .1))[1], 0)
  expect_lte(max(abs(one(rep(BIG, 4)) - 1)), 4 * 2^-53)
})

test_that("GH1-F16: design_effect is scale-free in the weights", {
  set.seed(3); n <- 300L
  w <- runif(n, .5, 2); y <- rnorm(n)
  df <- data.frame(a = sample(c("x", "y", "z"), n, TRUE), b = sample(c("u", "v"), n, TRUE))
  tg <- list(a = c(x = .5, y = .3, z = .2), b = c(u = .5, v = .5))
  for (k in c(1e-310, 1e300)) {
    expect_equal(design_effect(w * k), design_effect(w), tolerance = 1e-12)
    expect_equal(design_effect(w * k, y, df, tg), design_effect(w, y, df, tg), tolerance = 1e-12)
  }
})

test_that("GH1-F16: zero-weight and tiny-weight rows enter design_effect with their own mass", {
  df <- data.frame(a = c("x", "x", "y")); tg <- list(a = c(x = .5, y = .5))
  expect_identical(design_effect(c(0, 1.5, 1.5), c(BIG, 1, 2), df, tg),
                   design_effect(c(0, 1.5, 1.5), c(0, 1, 2), df, tg))
  expect_lte(abs(design_effect(c(TINY, 1.5, 1.5), c(2^537, 1, 2), df, tg) - 6 / 7), 1e-12)
})

test_that("GH1-F16: the aggregators are scale-free and finite up to DBL_MAX", {
  x <- rep(c("x", "y", "y", "x"), 5); df <- data.frame(a = x)
  tg <- list(a = c(x = .5, y = .5))
  set.seed(2); wn <- runif(20, .5, 2)
  for (f in list(function(w) weighted_pct(x, w), function(w) get_current_miss(df, tg, w),
                 function(w) diagnose_weights(df, tg, w))) {
    expect_equal(f(rep(BIG, 20)), f(rep(1, 20)), tolerance = 1e-15)
    expect_identical(f(wn * 2^1020), f(wn))
  }
})

test_that("GH1-F16: each aggregator sum keeps its own scale", {
  w  <- c(BIG, TINY); df <- data.frame(a = c(NA, "x")); tg <- list(a = c(x = 1))
  expect_identical(weighted_pct(df$a, w), c(x = 1))
  expect_identical(get_current_miss(df, tg, w), c(a = 0))
  expect_identical(diagnose_weights(df, tg, w)$prop_weighted, 1)
  for (w in list(c(1, TINY), c(2, 2 * TINY), c(1.5, TINY)))
    expect_identical(weighted_pct(c("x", "y"), w)[["y"]], TINY)
  expect_identical(weighted_pct(c("x", "y", "y"), c(BIG, 2^-51, 2^-51))[["y"]], TINY)
})
