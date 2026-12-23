# GH #1 fixtures: reporter-like survey data with 8 margins and zero-target 4-way cells that hold rows. tg are
# population targets: some categories need more than 4 per row, so no capped solution exists at cap 4. w_tilt
# is a weight per row whose margins are solvable targets (gh1_targets_capped).
gh1_gen <- function(n = 20000, R = 8, seed = 1003) withr::with_seed(seed, {
  J <- expand.grid(reg = seq_len(R), wt = 1:3, age = 1:6, gen = 1:2, edu = 1:5)
  pop <- exp(rnorm(nrow(J), 0, 0.8)) * (1 + J$reg / R)
  k4 <- paste(J$reg, J$wt, J$age, J$gen); u4 <- unique(k4)
  pop[k4 %in% sample(u4, round(0.10 * length(u4)))] <- 0; pop <- pop / sum(pop)
  q <- exp(rnorm(nrow(J), 0, 1.5)) * (pop + 0.3 / nrow(J)); q <- q / sum(q)
  idx <- sample.int(nrow(J), n, TRUE, prob = q)
  add <- function(x, f = identity) { x[] <- lapply(x, f)
    x$m_rwag <- interaction(x$reg, x$wt, x$age, x$gen, sep = "_")
    x$m_reg_edu_gen <- interaction(x$reg, x$edu, x$gen, sep = "_")
    x$m_age_edu <- interaction(x$age, x$edu, sep = "_"); x }
  d <- droplevels(add(J[idx, ], factor)); JJ <- add(J, factor); rownames(d) <- NULL
  tg <- lapply(setNames(names(d), names(d)), function(v) { t <- tapply(pop, JJ[[v]], sum); t[is.na(t)] <- 0
    t <- t[levels(d[[v]])]; setNames(as.numeric(t), levels(d[[v]])) })
  list(d = d, tg = tg, w_tilt = (pop / q)[idx]) })
gh1_waterfill <- function(w, U, N) { for (i in 1:500) { w <- pmin(w, U); if (abs(sum(w) - N) < 1e-10 * N) break
  f <- w < U & w > 0; w[f] <- w[f] * (N - sum(w[!f])) / sum(w[f]) }; w }
# Solvable capped targets: margins of a known weight vector with max weight `cap`.
gh1_targets_capped <- function(g, cap = 4) { n <- nrow(g$d); ws <- gh1_waterfill(g$w_tilt / mean(g$w_tilt), cap, n)
  lapply(g$d, function(f) { t <- tapply(ws, f, sum) / n; t[is.na(t)] <- 0; setNames(as.numeric(t), levels(f)) }) }
# Shares of the weight of the rows without a missing value in the margin.
gh1_margins <- function(w, d, tg) lapply(names(tg), function(v) { a <- as.numeric(tapply(w, d[[v]], sum)[names(tg[[v]])])
  a[is.na(a)] <- 0; list(a = a / sum(w[!is.na(d[[v]])]), t = tg[[v]]) })
# Unsmoothed KL, independent of the solver's: infinite when a positive target has no weight.
gh1_mkl <- function(w, d, tg) sum(sapply(gh1_margins(w, d, tg), function(m) { i <- m$t > 0; sum(m$t[i] * log(m$t[i] / m$a[i])) }))
gh1_mxe <- function(w, d, tg) max(sapply(gh1_margins(w, d, tg), function(m) max(abs(m$a - m$t))))

# GH1-F27 (leafblower-5gyp.29): "the reported residual equals the residual recomputed from the
# returned weights" as ONE absolute bound. Both are max over bins of |share - target|, a difference
# of O(1) numbers: their rounding error does not scale with a small residual, so a relative
# tolerance fails (newton_kl: residual 3.4e-7, difference 5.6e-17, relative 1.6e-10).
# Basis of 1e-11 (approval comment of leafblower-5gyp.29): the proven first-order bound
# 2 * n * eps (u = eps/2, weights finite and >= 0, the target the same double on both sides;
# native share fl(S/W) with Higham 4.2 error <= (m+n)u, the R/numpy side <= (m+n-1)u, shares <= 1 and
# ||a-t| - |b-t|| <= |a-b|, so the max over bins differs by <= (4n-1)u < 4 n u) is <= 2.2e-12 for
# every non-ORIS fixture (n <= 5000). ORIS best_error (scored on cell masses, best_weights is the
# observation exit) has no proved general bound (clipping breaks (3m_c+4)u); it is empirical
# (measured <= 0.5 eps). 1e-11 still rejects a 1e-6 error by 1e5.
.expect_resid <- function(reported, recomputed, label = NULL) {
  expect_lte(abs(reported - recomputed), 1e-11, label = label)
}

# GH1-T4b: five 5-level margins with one large target each.
gh1_k5 <- function(seed) withr::with_seed(seed, { n <- 300
  d <- as.data.frame(setNames(lapply(1:5, function(k) factor(sample(letters[1:5], n, TRUE))), paste0("m", 1:5)))
  list(d = d, tg = lapply(d, function(f) setNames(c(.7, .075, .075, .075, .075), levels(f)))) })

# KL of one margin in the solver's form (kl_bin, src/calib_dispatch.hpp), the one R copy: targets
# T, achieved shares S. A bin with T > 0
# adds t * (x - log(1 + x)), t = T + 1e-10, x = (S - T) / t; a bin with T = 0 adds S. The Taylor
# series near x = 0 has no cancellation (relative error below 1e-12 at the switch).
gh1_kl <- function(T, S) {
  T <- as.numeric(T); S <- as.numeric(S); t <- T + 1e-10; x <- (S - T) / t
  h <- ifelse(abs(x) < 1e-3, x^2 * (1 / 2 - x * (1 / 3 - x * (1 / 4 - x / 5))),
              x - log((S + 1e-10) / t))
  sum(ifelse(T > 0, t * h, S))
}
# marginal_kl of the solver.
gh1_mkl_solver <- function(w, d, tg) sum(sapply(gh1_margins(w, d, tg), function(m) gh1_kl(m$t, m$a)))
# kl of the solver: the worst margin.
gh1_kl_max <- function(w, d, tg) max(sapply(gh1_margins(w, d, tg), function(m) gh1_kl(m$t, m$a)))

# Rounding bound of "never worse with budget" (leafblower-5gyp.11, section 3): the loop scores
# cell masses, the exit expands them to n rows; each share moves by at most 8 (n + 4) 2^-53.
gh1_slack <- function(n, K) 8 * K * (n + 4) * 2^-53

# GH1-F20 (leafblower-5gyp.22): the returned total is n within n * gamma_{4n+17}, gamma_k = k u / (1 - k u),
# u = 2^-53. Reduce() sums left to right in double like the C scan; sum() uses long double.
.sum_n_slack <- function(n) { k <- 4 * n + 17; n * (k * 2^-53 / (1 - k * 2^-53)) }
.expect_total_n <- function(w, n, label = NULL)
  expect_lte(abs(Reduce(`+`, as.numeric(w)) - n), .sum_n_slack(n), label = paste(label, "|total - n|"))

# The 20 arguments of C_rk_calibrate in order; `...` replaces some by name.
.rk_args <- function(...) {
  a <- list(group_ids = lapply(1:3, function(k) (0:11 + k) %% 3L), cat_counts = rep(3L, 3),
            targets = rep(list(rep(1 / 3, 3)), 3), n_obs = 12L, min_weight = 0, max_weight = 100, method = "raking",
            verbose = 0L, max_iterations = 50L, start_weights = rep(1, 12), tol_abs = 1e-6, bounds_mode = 0L,
            scheduler = "round_robin", pct_tol = 0.001, absolute_tol = 0, metric = 0L, rule = 1L, stop_when = 0L,
            accelerate = 0L, ridge_lambda = 0)
  o <- list(...)
  stopifnot(names(o) %in% names(a))
  a[names(o)] <- o
  a
}
.rk_call <- function(...) do.call(.Call, c("C_rk_calibrate", unname(.rk_args(...)), PACKAGE = "leafblower"))
# In a subprocess, so that a crash fails one test and not the whole suite.
.rk_call_isolated <- function(...) {
  skip_if_not_installed("callr")
  callr::r(function(args) {
    library(leafblower)
    do.call(.Call, c("C_rk_calibrate", unname(args), PACKAGE = "leafblower"))
  }, list(args = .rk_args(...)))
}

# GH1-F14, GH1-F21: small problems without a capped solution. P: category t of b occurs only with p.
gh1_P <- function() {
  i <- 0:59
  list(df = data.frame(a = factor(ifelse(i %% 10 < 6, "p", ifelse(i %% 10 < 9, "q", "r"))),
                       b = factor(ifelse(i %% 5 == 0, "t", "s"))),
       tg = list(a = c(p = .3, q = .4, r = .3), b = c(s = .5, t = .5)),
       d = 0.5 + ((7 * i) %% 11) / 4)
}
gh1_G <- function() list(
  df = data.frame(a = factor(rep(c("1", "2"), each = 50)), b = factor(rep(c("x", "y"), each = 50))),
  tg = list(a = c("1" = .5, "2" = .5), b = c(x = .8, y = .2)))
gh1_R20 <- function() list(
  df = data.frame(a = factor(0:19 %% 5), b = factor(0:19 %/% 5)),
  tg = list(a = setNames(c(.6, .1, .1, .1, .1), 0:4), b = setNames(rep(.25, 4), 0:3)))
# GH1-F33: solvable, with a zero-target category and unequal design weights.
gh1_d2p <- function(i = 0:299) list(
  df = data.frame(a = factor(i %% 3L), b = factor(i %% 2L)), d = .2 + (37 * i) %% 11,
  tg = list(a = c("0" = .6, "1" = .4, "2" = 0), b = c("0" = .5, "1" = .5)))

# GH1-T4b, GH1-F23: run helpers and fixtures of the best-reached tests.
.br_run <- function(d, tg, method, budget, ..., verbose = 0L) {
  warns <- character(); w <- NULL
  log <- capture.output(w <- withCallingHandlers(
    harvest(d, tg, method = method, max_iterations = budget, attach_weights = FALSE,
            verbose = verbose, ...),
    warning = function(c) { warns <<- c(warns, conditionMessage(c)); invokeRestart("muffleWarning") }))
  r <- attr(w, "result")
  list(w = as.numeric(w), r = r, status = r$status, iter = r$iterations, log = log, warns = warns,
       alg = r$algorithm_used, reason = r$convergence_used$convergence_reason)
}
.br_thr <- function(metric, tol = 1e-12) list(metric = metric, rule = "threshold", tol = tol)
.br_score <- function(x, d, tg, metric) (if (metric == "max_err") gh1_mxe else gh1_mkl_solver)(x$w, d, tg)

.crd5 <- function() withr::with_seed(11, { n <- 500
  list(d = data.frame(a  = factor(sample(c("x", "y", "z"), n, TRUE, c(.85, .10, .05))),
                      b  = factor(sample(c("p", "q"),      n, TRUE, c(.75, .25))),
                      cc = factor(sample(c("m", "o"),      n, TRUE, c(.6, .4)))),
       tg = list(a = c(x = .34, y = .33, z = .33), b = c(p = .5, q = .5), cc = c(m = .5, o = .5))) })
.br_skewed <- function() withr::with_seed(7, { n <- 60L
  list(d = data.frame(a = factor(sample(c("p", "q", "r"), n, TRUE, c(.6, .3, .1))),
                      b = factor(sample(c("s", "t"), n, TRUE, c(.8, .2)))),
       dw = rlnorm(n, 0, 1), tg = list(a = c(p = .3, q = .4, r = .3), b = c(s = .5, t = .5))) })

# GH1-N2: w is a product of category factors, cut at the cap, so by the KKT conditions it is the
# closest vector of weights for its own shares.
gh1_gen_capped <- function(cap) {
  z <- 0:399
  d <- data.frame(a = factor(z %/% 80), b = factor(((z + 37 * (z %% 3)) %% 400) %/% 80),
                  c = factor(((z + 61 * (z %% 2)) %% 400) %/% 100))
  w <- exp(c(0, .8, -.5, 1.1, -.9)[as.integer(d$a)] + c(.6, -.7, .9, -.3, 0)[as.integer(d$b)] +
             c(-.4, .7, 0, .5)[as.integer(d$c)])
  for (i in 1:200) w <- pmin(w / mean(w), cap)
  w <- w / mean(w)
  list(d = d, w = w, cap = max(w) * (1 + 1e-7),
       tg = lapply(d, function(f) { t <- tapply(w, f, sum) / sum(w); setNames(as.numeric(t), levels(f)) }))
}
