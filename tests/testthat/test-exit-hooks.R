# GH1-F6 (leafblower-xlef): the exit owners, called through R-only hooks: lbw::expand_obs,
# the metric and status chain, compute_weight_kl and the chebyshev warm start.

u <- 2^-1074
XMAX <- .Machine$double.xmax
XMIN <- .Machine$double.xmin
hook <- function(name, ...) .Call(name, ..., PACKAGE = "leafblower")
expand <- function(d, X, D, cell = seq_along(d) - 1L) hook("C_lbw_expand_obs", d, as.integer(cell), X, D)

test_that("expand_obs returns d * X / D correctly rounded on the subnormal grid", {
  one <- function(d, X, D, want, lab) expect_identical(expand(d, X, D), want, label = lab)
  one(3 * u, XMAX, 3 * u, XMAX, "largest mass on a subnormal design cell")
  one(1.001953125, XMAX, 1.001953125, XMAX - 2^971, "largest mass, normal design (two roundings)")
  one((2^52 - 1) * u, 2^53 * u, (2^53 - 1) * u, (2^52 - 1) * u, "just below the smallest normal")
  one(1 + 2^-52, 2 * XMIN - u, 2, XMIN, "a quotient that rounds up to the smallest normal")
  one(u, 2.5 + 2^-51, 5, u, "just above the first midpoint")
  one(u, 5.5, 9, u, "above the first midpoint")
  one(u, 4.5, 9, 0, "exact tie, to even")
  one(1, 0, 1, 0, "zero mass")
  one(0, 1, 0, 0, "zero design")
  one(u, 1, u, 1, "whole cell")
  for (X in c(1, 1.5, XMAX, 2^-1000, 3 * u)) one(u, X, u, X, paste("singleton", X))
})

test_that("expand_obs shares each cell's mass by design weight", {
  expect_identical(expand(c(u, 4/3, 4/3, 4/3), c(1, 3), c(u, 4), c(0, 1, 1, 1)), c(1, 1, 1, 1))
  expect_identical(expand(c(u, u, 3 * u, 2), c(1, 1.5, 1.5), c(u, 4 * u, 2), c(0, 1, 1, 2)),
                   c(1, .375, 1.125, 1.5))
})

test_that("expand_obs turns an invalid mass into NaN", {
  expect_identical(expand(c(1, 1, 1), c(NaN, Inf, -1), c(1, 1, 1)), rep(NaN, 3))
  expect_identical(expand(1, NaN, 0), NaN)
})

test_that("expand_obs equals exact scaling by powers of two", {
  set.seed(1)
  j <- 0:1100
  for (rep in 1:4) for (kind in c("normal", "subnormal")) {
    d <- if (kind == "normal") runif(length(j), 1, 2) * 2^-1020 else sample.int(2^20, length(j)) * u
    D <- d * 2^pmin(j, 1000) * 2^(j - pmin(j, 1000))
    X <- runif(length(j), 1, 2)
    w <- expand(d, X, D)
    low <- j >= 1023  # the exact result X * 2^-j is subnormal: one correct rounding
    expect_identical(w[low], (X[low] * 2^-600) * 2^(600 - j[low]), label = kind)
    e <- X[!low] * 2^-j[!low]
    expect_true(all(abs(w[!low] - e) <= e * 2^-52), label = kind)
  }
})

test_that("expand_obs resolves quotients next to a tie", {
  set.seed(2)
  g <- expand.grid(M = c(1:8, 4095, sample.int(4095, 60)), delta = -2:2, s = c(0, 1, 300, 1000), rep = 1:12)
  jmax <- floor((2^53 - 3) / (2 * g$M + 1))  # keeps Dp + j below 2^53, so X is exact
  j <- pmax(2, floor(jmax^runif(nrow(g))))
  Dp <- 2 * g$M * j + g$delta
  X <- ((Dp + j) * u) * 2^g$s; D <- (Dp * u) * 2^g$s
  k <- ifelse(g$delta < 0, g$M + 1, ifelse(g$delta == 0, g$M + g$M %% 2, g$M))
  expect_identical(expand(g$M * u, X, D), k * u)
})

# ── metric and status chain ─────────────────────────────────────────────────────────
a <- rep(0:1, each = 200); b <- rep(0:1, 200)
tg <- list(c(.5, .5), c(.5, .5))
RAKING <- 0L; GREENKHORN <- 9L
probe <- function(w, W = sum(w), status_in = 0L, abs_tol = .6, best_w = numeric(0), alg = RAKING, ga = a)
  hook("C_lbw_metric_probe", alg, list(as.integer(ga), as.integer(b)), tg, w, W, status_in, abs_tol, best_w)
CELL_METRICS <- c("errRp", "mean_err", "kl", "chi2", "grake_norm", "marginal_kl")
msg_ret <- function(k) paste("non-finite weights:", k,
  "of 400 returned weights are NaN or Inf; they are not valid calibration weights")

test_that("non-finite returned weights give NaN metrics, status 1 and a message", {
  for (bad in list(list(i = 201:400, v = Inf, k = 200), list(i = 400, v = NaN, k = 1))) {
    w <- rep(1, 400); w[bad$i] <- bad$v
    r <- probe(w)
    expect_true(all(is.nan(r$metrics[CELL_METRICS])))
    expect_true(is.nan(r$max_error))
    expect_identical(r$status_regated, 5L)
    expect_identical(r$status, 1L)
    expect_identical(r$message, msg_ret(bad$k))
    for (s in 2:3) expect_identical(probe(w, status_in = s)$status, s)
  }
})

test_that("compute_cell_metrics sees a NaN in an NA cell and a non-finite total", {
  w <- rep(1, 400); w[1] <- NaN; ga <- a; ga[1] <- -1L
  expect_true(all(is.nan(probe(w, W = 400, ga = ga)$metrics[CELL_METRICS])))
  expect_true(all(is.nan(probe(rep(1, 400), W = Inf)$metrics[CELL_METRICS])))
})

test_that("the validator reads the buffer the method returns and its snapshot", {
  ok <- rep(1, 400); bad <- ok; bad[1:3] <- NaN; one <- ok; one[7] <- NaN
  r <- probe(ok, best_w = bad)
  expect_identical(r$status, 1L)
  expect_identical(r$message, paste("non-finite weights: 0 of 400 returned weights and 3 of 400",
    "best_weights are NaN or Inf; they are not valid calibration weights"))
  r <- probe(ok, best_w = one, alg = GREENKHORN)
  expect_identical(r$status, 1L)
  expect_identical(r$message, msg_ret(1))
  expect_identical(probe(ok, best_w = numeric(400))$status, 0L)  # all zero: "no best" sentinel
  r <- probe(numeric(400), abs_tol = .4)
  expect_identical(r$max_error, .5)
  expect_identical(r$status_regated, 5L)
  expect_identical(r$status, 2L)  # a returned total of 0 is not n
})

test_that("greenkhorn's unreturned weight buffer does not change the status", {
  w <- rep(1, 400); w[1] <- NaN
  r <- probe(w, best_w = rep(1, 400), alg = GREENKHORN, status_in = 5L)
  expect_identical(r$status, 5L)
  expect_identical(r$message, "")
})

test_that("compute_weight_kl keeps the mass of tiny cells and never hides a non-finite one", {
  kl <- function(X, X0, n) hook("C_lbw_weight_kl", X, X0, as.integer(n))
  tail_kl <- 100 * (log(100) - log(2e-318))
  expect_true(is.nan(kl(c(NaN, 1), c(0, 1), 2)))
  expect_true(is.nan(kl(c(Inf, 1), c(1, 1), 2)))
  expect_equal(kl(c(0, 2), c(1, 1), 2), log(2), tolerance = 1e-14)
  expect_equal(kl(100, 2e-318, 1), tail_kl, tolerance = 1e-14)
  expect_equal(kl(c(100, 100), c(2e-318, 200), 4), (tail_kl + 100 * log(.5)) / 4, tolerance = 1e-14)
})

test_that("a warm vector without finite positive mass gives chebyshev's cold run", {
  for (warm in list(numeric(400), replace(rep(1, 400), 5, NaN))) {
    r <- hook("C_lbw_chebyshev_warm", list(a, b), list(c(.4, .6), c(.5, .5)), rep(1, 400), warm, 0, 5)
    expect_identical(r$warm, r$cold)
    expect_identical(r$status_warm, r$status_cold)
    expect_true(all(is.finite(r$cold)))
  }
})

test_that("the hooks reject malformed input", {
  expect_error(expand(c(1, 1), 1, 1, c(0, 1)), "outside")
  expect_error(probe(rep(1, 400), ga = rep(2L, 400)), "outside")
  expect_error(hook("C_lbw_weight_kl", 1, c(1, 1), 1L), "X_init")
})
