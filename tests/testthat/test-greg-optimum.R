# GH1-F7: greg ends at the optimum: the calibrated weights when the targets can be met within the
# caps, otherwise the weights with the smallest Pearson chi2 of the margins.
.gq <- function(df, tg, d = NULL, cap = 5, mn = 0, mode = "cell", it = 500L,
                conv = list(metric = "chi2", absolute = 1e-18)) {
  w <- suppressWarnings(harvest(df, tg, method = "greg", design_weights = d, max_weight = cap,
    min_weight = mn, bounds_mode = mode, max_iterations = it, attach_weights = FALSE, convergence = conv))
  c(list(w = as.numeric(w)), attr(w, "result")[c("status", "iterations", "max_error", "convergence_used")])
}
.gq_chi2 <- function(w, df, tg) sum(vapply(names(tg), function(v) {
  s <- tapply(w, df[[v]], sum)[names(tg[[v]])]; t <- tg[[v]] * length(w)
  sum(((s - t)^2 / t)[t > 0]) }, 0))

test_that("greg meets targets that need cells to leave their bound again", {
  df <- data.frame(a = factor(rep(c("x", "y", "z"), c(150, 90, 60))),
                   b = factor(rep(c("s", "t", "s", "t", "s", "t"), c(105, 45, 27, 63, 48, 12))))
  for (mode in c("cell", "unit")) {
    r <- .gq(df, list(a = c(x = .6, y = .4, z = 0), b = c(s = .5, t = .5)), mode = mode)
    expect_identical(r$status, 0L, label = mode)
    expect_lte(r$max_error, 1e-9, label = mode)
  }
})

test_that("greg meets a target of a category with a small design mass", {
  df <- data.frame(a = factor(c("l", rep("h", 999))))
  for (e in c(1, 3, 5, 8, 12, 300)) {
    r <- .gq(df, list(a = c(l = .001, h = .999)), d = c(10^-e, rep(1, 999)))
    expect_identical(r$status, 0L, label = paste("1e-", e))
    expect_lte(max(abs(r$w - 1)), 1e-7, label = paste("1e-", e))
  }
  r <- .gq(data.frame(a = factor(c("x", "x", "y", "y")), b = factor(c("p", "q", "p", "q"))),
           list(a = c(x = .6, y = .4), b = c(p = .5, q = .5)), d = c(2, 2^-1074, 1, 1), cap = 1.5)
  expect_lte(max(abs(r$w - c(1.5, .9, .5, 1.1))), 1e-8)
  r <- .gq(data.frame(a = factor(c("a1", "a1", "a2", "a2")), b = factor(c("b1", "b2", "b1", "b2"))),
           list(a = c(a1 = .75, a2 = .25), b = c(b1 = .25, b2 = .75)), d = c(1, 1e-20, 1e-20, 1), cap = Inf)
  expect_lte(max(abs(r$w - c(1, 2, 0, 1))), 1e-6)
  # y starts at its floor and must leave it
  r <- .gq(data.frame(a = factor(rep(c("x", "y"), each = 200)), b = factor(rep(c("p", "q"), 200))),
           list(a = c(x = .5, y = .5), b = c(p = .5, q = .5)), d = rep(c(1, 1e-20), each = 200), mn = .1)
  expect_lte(max(abs(r$w - 1)), 1e-7)
})

test_that("greg does not stop while a light cell still moves to its place", {
  # The only solution needs .9004 on a row of design weight 1e-12; the margin error is 5e-5 before.
  r <- .gq(data.frame(a = factor(c("x", "x", "y", "y")), b = factor(c("p", "q", "p", "q"))),
           list(a = c(x = .475, y = .525), b = c(p = .4751, q = .5249)),
           d = c(1e-6, 3.4 - 1e-6 - 1e-12, 1e-12, .6), cap = 1.9, mn = .9)
  expect_identical(r$status, 0L)
  expect_lte(max(abs(r$w - c(1, .9, .9004, 1.1996))), 1e-9)
  expect_lt(r$iterations, 50L)
})

test_that("greg returns the smallest Pearson chi2 when the caps rule the targets out", {
  # x needs 20 of 40 and holds 15; y and z share the other 25 in the ratio of their targets.
  df <- data.frame(a = factor(rep(c("x", "y", "z"), c(10, 10, 20))))
  for (mode in c("cell", "unit")) {
    r <- .gq(df, list(a = c(x = .5, y = .25, z = .25)), cap = 1.5, mode = mode)
    expect_identical(r$status, 5L, label = mode)
    expect_lte(max(abs(r$w - rep(c(1.5, 1.25, .625), c(10, 10, 20)))), 1e-7, label = mode)
  }
})

test_that("greg keeps a target of 0 at the floor unless the other cells are full", {
  df <- data.frame(a = factor(rep(c("w", "y", "z"), c(5, 5, 10))), b = factor(rep(c("p", "q"), 10)))
  tg <- list(a = c(w = 0, y = .4, z = .6), b = c(p = .3, q = .7))
  for (mode in c("cell", "unit")) {
    r <- .gq(df, tg, mn = .1, mode = mode)
    expect_equal(r$w[1:5], rep(.1, 5), tolerance = 1e-9, label = mode)
    expect_equal(.gq_chi2(r$w, df, tg), .0125, tolerance = 1e-6, label = mode)
    # y and z hold at most 15 * 1.3 = 19.5 of 20: they are full and w holds the rest
    r <- .gq(df, tg, cap = 1.3, mode = mode)
    expect_equal(r$w[6:20], rep(1.3, 15), tolerance = 1e-9, label = mode)
    expect_equal(sum(r$w), 20, tolerance = 1e-9, label = mode)
  }
})

test_that("greg meets a target below the limit that the metric counts", {
  df <- data.frame(a = factor(rep(c("x", "y"), each = 5)))
  r <- .gq(df, list(a = c(x = 1e-12, y = 1 - 1e-12)))
  expect_equal(sum(r$w[1:5]) / 1e-11, 1, tolerance = 1e-3)
})

test_that("greg splits a light category in the ratio of its design masses", {
  df <- data.frame(a = factor(c("l", "l", "h", "h")), b = factor(c("p", "q", "p", "q")))
  r <- .gq(df, list(a = c(l = .3, h = .7), b = c(p = .5, q = .5)), d = c(1e-12, 1e-10, 1, 1), cap = Inf)
  expect_equal(r$w[2] / r$w[1], 100, tolerance = 1e-6)
  expect_equal(sum(r$w[1:2]), 1.2, tolerance = 1e-8)
})

test_that("greg meets a tolerance at rounding level and reports its exit", {
  df <- data.frame(a = factor(c("x", "x", "y", "y")), b = factor(c("p", "q", "p", "q")))
  d <- c(2, .5, 1, .5)
  r <- .gq(df, list(a = c(x = .6, y = .4), b = c(p = .5, q = .5)), d = d, cap = 1.4,
           conv = list(metric = "max_err", absolute = 1e-15))
  expect_identical(r$status, 0L)
  u <- r$convergence_used
  expect_identical(u$tol, 1e-15)
  expect_true(u$fired_at_iter %in% seq_len(r$iterations))
  expect_equal(u$solver_objective, sum((r$w - d)^2 / d), tolerance = 1e-12)
})

test_that("greg reaches the optimum of a many-margin problem before the budget", {
  g <- gh1_gen()
  for (cap in c(2, 4)) {
    r <- .gq(g$d, g$tg, cap = cap, it = 200L)
    expect_identical(r$status, 5L, label = paste("cap", cap))
    expect_lt(r$iterations, 200L)
    # reference: Clarabel, two-stage quadratic program
    expect_equal(.gq_chi2(r$w, g$d, g$tg), if (cap == 2) 3148.456571 else 439.6615109, tolerance = 1e-8)
  }
})

test_that("greg stops at the optimum when a zero target empties cells", {
  g <- gh1_gen()
  w <- withr::with_seed(1, rlnorm(nrow(g$d), 0, 1.5))
  w[g$d$m_rwag %in% levels(g$d$m_rwag)[1:20]] <- 0
  w <- gh1_waterfill(w, 4, nrow(g$d))
  tg <- lapply(g$d, function(f) { s <- tapply(w, f, sum); s[is.na(s)] <- 0; setNames(as.numeric(s) / sum(s), levels(f)) })
  r <- .gq(g$d, tg, cap = 4, it = 300L)
  expect_identical(r$status, 0L)
  expect_lt(r$iterations, 100L)
})

test_that("greg meets targets near 1e-9 next to very light cells", {
  # The targets are the shares of w, so w is a solution.
  meets <- function(df, w, d, cap, mode) {
    tg <- lapply(df, function(x) { s <- tapply(w, x, sum); setNames(as.numeric(s) / sum(s), names(s)) })
    r <- .gq(df, tg, d, cap = cap, mode = mode, conv = list(metric = "max_err", absolute = 1e-9))
    expect_identical(r$status, 0L, label = mode)
    expect_lte(max(r$w), cap * (1 + 1e-12), label = mode)
    expect_equal(sum(r$w), nrow(df), tolerance = 1e-12, label = mode)
    for (v in names(tg))
      expect_lte(max(abs(tapply(r$w, df[[v]], sum) / nrow(df) - tg[[v]])), 1e-9, label = paste(mode, v))
  }
  meets(data.frame(a = c("b", "b", "a", "a", "a", "b"), b = c("e", "b", "a", "c", "e", "b"),
                   c = c("b", "c", "e", "a", "d", "a")),
        c(1.3, 1.3e-7, 1.3e-9, 1.4, 1.3, 2), c(9.1e-17, .0053, .18, .87, 4.6, .3), 2, "cell")
  meets(data.frame(a = c("d", "b", "c", "a", "d", "c"), b = c("a", "b", "b", "b", "b", "a"),
                   c = c("b", "b", "e", "d", "e", "c")),
        c(.43, 1.4, 1.4, 5e-8, 1.4, 1.4), c(2.7e-10, 1, 1.2e-10, .66, .061, 4.3), 1.4, "unit")
})

test_that("greg returns the smallest reported chi2 when a margin has missing rows", {
  n  <- c(4, 2, 4, 6, 1)
  df <- data.frame(a = rep(c("x", "x", "y", NA, NA), n), b = rep(c("p", "q", "q", "p", "q"), n))
  for (mode in c("cell", "unit")) {
    w <- suppressWarnings(harvest(df, list(a = c(x = .05, y = .95), b = c(p = .8, q = .2)), method = "greg",
      min_weight = .5, max_weight = 2, bounds_mode = mode, max_iterations = 500L, attach_weights = FALSE,
      convergence = list(metric = "chi2", absolute = 1e-18)))
    r <- attr(w, "result")
    expect_identical(r$status, 5L, label = mode)
    expect_lte(r$chi2, 31.36109588 * 1.001, label = mode)  # reference: Nelder-Mead from 200 starts
    expect_lte(max(w), 2 * (1 + 1e-12), label = mode)
    expect_gte(min(w), .5 * (1 - 1e-12), label = mode)
    expect_equal(sum(w), 17, tolerance = 1e-12, label = mode)
  }
})

test_that("greg aims at the reported chi2 as soon as the targets are proved out of reach", {
  # A later switch solves rounds that aim at another point (65 steps).
  set.seed(32)
  draw <- function() rexp(40) + .05
  df <- data.frame(a = factor(sample(40, 5000, TRUE, prob = draw()), 1:40),
                   b = factor(sample(40, 5000, TRUE, prob = draw()), 1:40))
  df$b[seq(1, 5000, 7)] <- NA
  tg <- lapply(df, function(x) { p <- draw(); setNames(p / sum(p), levels(x)) })
  w <- suppressWarnings(harvest(df, tg, method = "greg", min_weight = 0, max_weight = 5, attach_weights = FALSE))
  expect_identical(attr(w, "result")$status, 5L)
  expect_lt(attr(w, "result")$iterations, 45L)
})

test_that("greg does not empty a margin with missing rows when no weights meet the targets", {
  # The rows with a value share both margins: the chi2 is smallest, 4 * (.4^2 / .9 + .4^2 / .1) * 2 = 128 / 9, at half each
  # in the first two rows.
  df <- data.frame(a = c("0", "1", "1", NA), b = c("0", "1", "0", NA))
  tg <- list(a = c("0" = .9, "1" = .1), b = c("0" = .1, "1" = .9))
  for (mode in c("cell", "unit")) for (metric in c("chi2", "kl")) {
    r <- attr(w <- suppressWarnings(harvest(df, tg, method = "greg", design_weights = c(.1, 2, 2, 1), max_weight = 4,
      bounds_mode = mode, max_iterations = 300L, attach_weights = FALSE,
      convergence = list(metric = metric, absolute = 1e-8))), "result")
    expect_identical(r$status, 5L, label = paste(mode, metric))
    expect_lte(r$chi2, 128 / 9 * 1.001, label = paste(mode, metric))
    expect_gt(sum(w[1:3]), 1, label = paste(mode, metric))
  }
})

test_that("greg has no numerical failure at a min_weight near the smallest double", {
  # The rows with a value in a stay at min_weight: they belong to the category of b with target 0.
  df <- data.frame(a = c("0", "1", NA, NA, NA, NA), b = c("0", "0", "1", "1", "1", "1"),
                   c = c("0", "0", "0", "1", "1", "1"))
  tg <- list(a = c("0" = .3, "1" = .7), b = c("0" = 0, "1" = 1), c = c("0" = .5, "1" = .5))
  for (mn in c(1e-310, 5e-324, 1e-20)) for (mode in c("cell", "unit")) {
    r <- attr(w <- suppressWarnings(harvest(df, tg, method = "greg", min_weight = mn, max_weight = 2, bounds_mode = mode,
      max_iterations = 300L, attach_weights = FALSE, convergence = list(metric = "max_err", absolute = 1e-6))), "result")
    expect_identical(r$status, 5L, label = paste(mn, mode))
    expect_equal(as.numeric(w), c(mn, mn, 2, 4 / 3, 4 / 3, 4 / 3), tolerance = 1e-12, label = paste(mn, mode))
    expect_equal(r$max_error, .2, tolerance = 1e-12, label = paste(mn, mode))
  }
})
