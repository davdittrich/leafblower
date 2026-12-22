# GH1-T4b (leafblower-5gyp.11): oris and oris_soft return the best candidate of the run's
# selected metric, a larger max_iterations never returns a worse one, and one classification
# on the returned weights sets the status (0 met, 1 overflow, 4 budget spent, 6 best reached).

.br_run <- function(d, tg, method, budget, ..., path = NULL, verbose = 0L) {
  if (!is.null(path)) withr::local_envvar(LBW_ORIS_FORCE_PATH = path)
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
.br_stepstone <- function() {
  skip_if_not_installed("arrow")
  d <- as.data.frame(arrow::read_parquet(test_path("fixtures", "stepstone_small.parquet")))
  tg <- readRDS(test_path("fixtures", "stepstone_small_targets.rds"))
  d <- d[names(tg)]; d[] <- lapply(d, factor)
  list(d = d, tg = tg)
}

test_that("Test 1: a larger budget never returns a worse selected metric", {
  g <- gh1_gen_small(); eps <- gh1_slack(nrow(g$d), length(g$tg))
  for (metric in c("marginal_kl", "max_err")) for (m in c("oris", "oris_soft"))
    for (mode in c("cell", "unit")) for (lv in c(1L, 3L)) {
      lab <- paste(metric, m, mode, lv)
      s <- vapply(c(10L, 35L, 150L, 300L, 1000L, 2000L), function(b) {
        x <- .br_run(g$d, g$tg, m, b, max_weight = 4, min_weight = 0, bounds_mode = mode,
                     homotopy_levels = lv, homotopy_start_factor = 2, convergence = .br_thr(metric))
        v <- .br_score(x, g$d, g$tg, metric)
        expect_lte(abs(v - x$r$best_error), eps, label = paste(lab, b, "gap to best_error"))
        expect_identical(x$status, 4L, label = paste(lab, b, "status"))
        expect_identical(x$iter, b, label = paste(lab, b, "iterations"))
        expect_lte(max(x$w), 4, label = paste(lab, b, "max weight"))
        v
      }, 0)
      expect_lte(max(diff(s)), eps, label = paste(lab, "largest rise"))
    }
})

test_that("Test 2: the linear-to-log restart never returns a worse fit", {
  f <- .br_stepstone(); eps <- gh1_slack(nrow(f$d), length(f$tg))
  for (m in c("oris", "oris_soft")) for (mode in c("cell", "unit")) {
    lab <- paste(m, mode)
    x <- lapply(c(10L, 16L, 35L, 60L), function(b)
      .br_run(f$d, f$tg, m, b, max_weight = 5, min_weight = 0, bounds_mode = mode, path = "linear",
              sor = list(omega = 1.9), convergence = .br_thr("max_err"), verbose = 1L))
    trip <- vapply(x, function(r) any(grepl("fallback to log-space", r$log)), NA)
    expect_false(trip[1], label = paste(lab, "trip at 10"))
    expect_true(trip[3], label = paste(lab, "trip at 35"))
    s <- vapply(x, .br_score, 0, f$d, f$tg, "max_err")
    expect_lte(max(diff(s)), eps, label = paste(lab, "largest rise"))
    # Test 6 b: the restart does not rewind the sweep counter.
    it <- as.integer(sub(".*ORIS iter ([0-9]+):.*", "\\1", grep("ORIS iter", x[[4]]$log, value = TRUE)))
    expect_true(all(diff(it) > 0L), label = paste(lab, "check labels increase"))
  }
})

test_that("Test 2a: the start is a candidate at every budget, also across a restart", {
  d <- data.frame(a = factor(c("x", "y")), b = factor(c("p", "q")))
  tg <- list(a = c(x = 0, y = 1), b = c(p = .5, q = .5))
  for (m in c("oris", "oris_soft")) {
    s <- vapply(c(1L, 2L, 10L, 50L), function(b)
      gh1_mkl_solver(.br_run(d, tg, m, b, max_weight = 5, min_weight = .01)$w, d, tg), 0)
    expect_lte(max(diff(s)), gh1_slack(2, 2), label = paste(m, "largest rise"))
    # Start weights that already meet the targets win: no sweep is strictly better.
    f <- data.frame(v = factor(c("a", "a", "b", "b")))
    x <- .br_run(f, list(v = c(a = .5, b = .5)), m, 5L, max_weight = 5, min_weight = 0)
    expect_identical(c(x$status, x$r$best_iter), c(0L, 0L), label = m)
    expect_identical(x$w, rep(1, 4), label = m)
  }
})

test_that("Test 4: a rule that stops early above the tolerance returns status 6", {
  g <- gh1_gen_small()
  x <- .br_run(g$d, g$tg, "oris", 2000L, max_weight = 4, min_weight = 0, verbose = 1L)
  expect_identical(x$status, 6L)
  expect_lt(x$iter, 2000L)
  expect_identical(x$reason, "best_reached")
  expect_identical(x$r$convergence_used$fired_at_iter, -1L)
  expect_true(any(grepl(sprintf("ORIS best reached in %d iters", x$iter), x$log)))
  expect_true(any(grepl(sprintf("^leafblower: oris best reached in %d iterations \\(best at iteration %d\\); marginal_kl=.* misses the tolerance$",
                                x$iter, x$r$best_iter), x$warns)))
  expect_false(any(grepl("optimum|fixed point|[Ii]ncrease|Try", c(x$log, x$warns))))
  expect_equal(x$r$best_weights, x$w)
})

test_that("Test 5: l1_weight scores the change of one sweep", {
  f <- .br_skewed()
  for (m in c("oris", "oris_soft")) for (b in c(20L, 50L)) {
    x <- .br_run(f$d, f$tg, m, b, design_weights = f$dw, max_weight = 2, min_weight = 0,
                 convergence = .br_thr("l1_weight", 1e-3))
    expect_identical(x$status, 0L, label = paste(m, b))
    expect_lt(x$r$l1_weight_change, 1e-3, label = paste(m, b))
    expect_identical(x$r$l1_weight_change, x$r$best_error, label = paste(m, b))
  }
})

test_that("Test 6: homotopy levels share one max_iterations allowance", {
  f <- .crd5()
  for (m in c("oris", "oris_soft")) for (lv in c(2L, 3L, 5L)) for (b in 1:4) {
    x <- .br_run(f$d, f$tg, m, b, max_weight = 5, min_weight = 0, homotopy_levels = lv,
                 homotopy_start_factor = 2, convergence = .br_thr("max_err"))
    expect_identical(x$iter, b, label = paste(m, lv, "levels"))
  }
  # (c) F6 fixture R28: the default path trips on its first sweep; that sweep counts once.
  lv <- sprintf("c%02d", 0:63); t <- c(2^-1028, rep(2^-20, 62)); t <- c(t, 1 - sum(t))
  d <- data.frame(g = factor(lv)); tg <- list(g = setNames(t, lv))
  for (m in c("oris", "oris_soft"))
    expect_identical(.br_run(d, tg, m, 500L, max_weight = 1.5, min_weight = 0)$iter,
                     .br_run(d, tg, m, 500L, max_weight = 1.5, min_weight = 0, path = "log")$iter,
                     label = paste(m, "R28"))
})

test_that("Test 7: auto keeps the newton_kl retry only when it is usable and better", {
  # (a) the retry fails at the start weights: the primary stays.
  f <- .crd5()
  a <- .br_run(f$d, f$tg, "auto", 8L, max_weight = 5, min_weight = 0, verbose = 1L)
  o <- .br_run(f$d, f$tg, "oris", 8L, max_weight = 5, min_weight = 0)
  expect_true(any(grepl("retrying with newton_kl", a$log)))
  expect_true(any(grepl("newton_kl retry not kept", a$log)))
  expect_identical(a$alg, "oris"); expect_identical(a$w, o$w)
  # (b) the retry leaves the caps.
  k <- gh1_k5(1)
  a <- .br_run(k$d, k$tg, "auto", 200L, max_weight = 10, min_weight = 0)
  expect_identical(a$alg, "oris"); expect_lte(max(a$w), 10 + 1e-8)
  # (c) the retry fits worse than the primary.
  for (s in c(5, 6)) {
    k <- gh1_k5(s)
    a <- .br_run(k$d, k$tg, "auto", 50L, max_weight = 130, min_weight = 0, convergence = .br_thr("marginal_kl"))
    o <- .br_run(k$d, k$tg, "oris", 50L, max_weight = 130, min_weight = 0, convergence = .br_thr("marginal_kl"))
    expect_identical(a$alg, "oris", label = paste("seed", s)); expect_identical(a$w, o$w)
  }
  # (d) a status-6 primary fires the retry too.
  g <- gh1_gen_small()
  a <- .br_run(g$d, g$tg, "auto", 2000L, max_weight = 4, min_weight = 0, verbose = 1L)
  expect_true(any(grepl("retrying with newton_kl", a$log)))
  expect_identical(a$alg, "oris"); expect_identical(a$status, 6L)
  # (e) guard: a better retry inside the caps is kept, and its ORIS-only fields hold the
  # documented non-ORIS defaults.
  for (s in c(8, 12)) {
    k <- gh1_k5(s)
    a <- .br_run(k$d, k$tg, "auto", 50L, max_weight = 130, min_weight = 0, convergence = .br_thr("marginal_kl"))
    o <- .br_run(k$d, k$tg, "oris", 50L, max_weight = 130, min_weight = 0, convergence = .br_thr("marginal_kl"))
    expect_identical(a$alg, "newton_kl", label = paste("seed", s))
    expect_lt(gh1_mkl_solver(a$w, k$d, k$tg), gh1_mkl_solver(o$w, k$d, k$tg))
    expect_lte(max(a$w), 130)
    expect_gte(o$r$homotopy_levels_used, 1L)
    expect_identical(a$r$homotopy_levels_used, 0L)
    expect_identical(a$r$n_xcur_writes_per_iter_last, 0L)
    expect_identical(a$r$greedy_sweeps_taken, 0L)
    for (fld in c("min_alpha_seen", "final_alpha", "homotopy_final_factor")) expect_identical(a$r[[fld]], 1)
    expect_identical(a$r$eta_final, 0)
    expect_identical(a$r$sor$omega_mean, 1); expect_identical(a$r$sor$min_omega, 1)
  }
  # (f) both runs are exact fits: their marginal_kl is their real KL, not rounding noise near
  # 1e-16 (GH1-F62), so the run that meets the tolerance wins.
  k <- gh1_k5(1)
  a <- .br_run(k$d, k$tg, "auto", 30L, max_weight = 130, min_weight = 0, convergence = .br_thr("l1_weight"))
  expect_identical(a$alg, "newton_kl"); expect_identical(a$status, 0L)
  # (g) l1_weight does not measure fit: marginal_kl ranks the two runs.
  for (s in c(130, 235)) {
    k <- gh1_k5(s)
    a <- .br_run(k$d, k$tg, "auto", 30L, max_weight = 130, min_weight = 0, convergence = .br_thr("l1_weight"))
    n <- .br_run(k$d, k$tg, "newton_kl", 30L, max_weight = 130, min_weight = 0, convergence = .br_thr("l1_weight"))
    expect_identical(a$alg, "oris", label = paste("l1 seed", s))
    expect_lte(gh1_mkl_solver(a$w, k$d, k$tg), gh1_mkl_solver(n$w, k$d, k$tg))
  }
})

test_that("Test 8: status 0 needs the user's own criterion", {
  st <- function(d, tg, b, cap, conv, ...) .br_run(d, tg, "oris", b, max_weight = cap, min_weight = 0, convergence = conv, ...)
  # (a) a history rule alone: one sweep fits the targets, but the rule needs two checks.
  d <- data.frame(v = factor(c("a", "a", "a", "b"))); tg <- list(v = c(a = .5, b = .5))
  pl <- list(metric = "max_err", rule = "plateau", tol = 1e-3)
  expect_identical(st(d, tg, 1L, 5, pl)$status, 4L)
  expect_identical(st(d, tg, 2L, 5, pl)$status, 0L)
  f <- .crd5()
  for (rule in c("plateau", "improvement"))
    expect_identical(st(f$d, f$tg, 10L, 50, list(metric = "max_err", rule = rule, tol = 1e-3))$status, 4L, label = rule)
  # (c) under the fallback tolerance 1e-6, the default rule has not fired.
  s <- .br_skewed()
  expect_identical(st(s$d, s$tg, 500L, 4, list(), design_weights = s$dw)$status, 4L)
  # (d) "all" with a history rule and an absolute tolerance; (e) "any" with both.
  both <- function(sw) list(metric = "max_err", rule = "plateau", tol = 1e-3, absolute = .2, stop_when = sw)
  expect_identical(vapply(c(1L, 2L, 10L, 50L), function(b) st(f$d, f$tg, b, 50, both("all"))$status, 0L), c(4L, 4L, 4L, 0L))
  e <- st(f$d, f$tg, 50L, 50, both("any"))
  expect_identical(c(e$status, e$iter), c(0L, 1L))
  # (f) "all" with only the absolute criterion.
  only <- list(metric = "max_err", absolute = .2, stop_when = "all")
  for (b in c(1L, 2L, 10L, 50L)) expect_identical(st(f$d, f$tg, b, 50, only)$status, 0L, label = paste("all, absolute only", b))
})

test_that("Test 9: a log overflow returns the best finite iterate with status 1 and says so", {
  d <- data.frame(a = factor(c("x", "x", "y", "y")), b = factor(c("p", "q", "p", "q")))
  tg <- list(a = c(x = .7, y = .3), b = c(p = .4, q = .6))
  for (m in c("oris", "oris_soft")) {
    x <- .br_run(d, tg, m, 50L, design_weights = 1:4, max_weight = Inf, min_weight = 0, path = "log",
                 sor = list(omega = 3), convergence = .br_thr("max_err"), verbose = 2L)
    expect_identical(x$status, 1L, label = m)
    expect_equal(sum(x$w), 4, tolerance = 1e-12, label = m)
    expect_lte(abs(x$r$max_error - x$r$best_error), gh1_slack(4, 2), label = m)
    expect_lt(x$r$max_error, .6, label = m)
    expect_true(any(grepl("ORIS log-factor overflow in", x$log)), label = m)
    expect_true(any(grepl("^leafblower: log-factor overflow:", x$warns)), label = m)
    expect_false(any(grepl("looser|tighter|method=|legacy", c(x$log, x$warns))), label = m)
  }
})
