# GH1-T4b (leafblower-5gyp.11): oris returns the best candidate of the run's
# selected metric, a larger max_iterations never returns a worse one, and one classification
# on the returned weights sets the status (0 met, 4 budget spent, 6 best reached).

test_that("Test 1: a larger budget never returns a worse selected metric", {
  g <- gh1_gen_small(); eps <- gh1_slack(nrow(g$d), length(g$tg)); m <- "oris"
  for (metric in c("marginal_kl", "max_err")) for (mode in c("cell", "unit")) for (lv in c(1L, 3L)) {
      lab <- paste(metric, m, mode, lv)
      s <- vapply(c(10L, 35L, 150L, 300L, 1000L, 2000L), function(b) {
        x <- .br_run(g$d, g$tg, m, b, max_weight = 4, min_weight = 0, bounds_mode = mode,
                     homotopy_levels = lv, homotopy_start_factor = 2, convergence = .br_thr(metric))
        v <- .br_score(x, g$d, g$tg, metric)
        expect_lte(abs(v - x$r$best_error), eps, label = paste(lab, b, "gap to best_error"))
        # With marginal_kl the run can end at the proof that the caps rule the targets out (GH1-F64).
        expect_true(x$status == 4L || (metric == "marginal_kl" && x$status == 6L), label = paste(lab, b, "status"))
        if (x$status == 4L) expect_identical(x$iter, b, label = paste(lab, b, "iterations"))
        else expect_lte(x$iter, b, label = paste(lab, b, "iterations"))
        expect_lte(max(x$w), 4, label = paste(lab, b, "max weight"))
        v
      }, 0)
      expect_lte(max(diff(s)), eps, label = paste(lab, "largest rise"))
    }
})

test_that("Test 2a: the start is a candidate at every budget", {
  d <- data.frame(a = factor(c("x", "y")), b = factor(c("p", "q")))
  tg <- list(a = c(x = 0, y = 1), b = c(p = .5, q = .5))
  m <- "oris"
  s <- vapply(c(1L, 2L, 10L, 50L), function(b)
    gh1_mkl_solver(.br_run(d, tg, m, b, max_weight = 5, min_weight = .01)$w, d, tg), 0)
  expect_lte(max(diff(s)), gh1_slack(2, 2), label = paste(m, "largest rise"))
  # Start weights that already meet the targets win: no sweep is strictly better.
  f <- data.frame(v = factor(c("a", "a", "b", "b")))
  x <- .br_run(f, list(v = c(a = .5, b = .5)), m, 5L, max_weight = 5, min_weight = 0)
  expect_identical(c(x$status, x$r$best_iter), c(0L, 0L), label = m)
  expect_identical(x$w, rep(1, 4), label = m)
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
  m <- "oris"
  for (b in c(20L, 50L)) {
    x <- .br_run(f$d, f$tg, m, b, design_weights = f$dw, max_weight = 2, min_weight = 0,
                 convergence = .br_thr("l1_weight", 1e-3))
    expect_identical(x$status, 0L, label = paste(m, b))
    expect_lt(x$r$l1_weight_change, 1e-3, label = paste(m, b))
    expect_identical(x$r$l1_weight_change, x$r$best_error, label = paste(m, b))
  }
})

test_that("Test 6: homotopy levels share one max_iterations allowance", {
  f <- .crd5()
  m <- "oris"
  for (lv in c(2L, 3L, 5L)) for (b in 1:4) {
    x <- .br_run(f$d, f$tg, m, b, max_weight = 5, min_weight = 0, homotopy_levels = lv,
                 homotopy_start_factor = 2, convergence = .br_thr("max_err"))
    expect_identical(x$iter, b, label = paste(m, lv, "levels"))
  }
})

test_that("Test 7: auto keeps the newton_kl retry only when it is usable and better", {
  # (a) the retry has the larger grake_norm (1.60 against 1.32): the primary stays.
  f <- gh1_k5(4); conv <- list(metric = "grake_norm")
  a <- .br_run(f$d, f$tg, "auto", 50L, max_weight = 10, min_weight = 0, convergence = conv, verbose = 1L)
  o <- .br_run(f$d, f$tg, "oris", 50L, max_weight = 10, min_weight = 0, convergence = conv)
  expect_true(any(grepl("retrying with newton_kl", a$log)))
  expect_true(any(grepl("newton_kl retry not kept", a$log)))
  expect_identical(a$alg, "oris"); expect_identical(a$w, o$w)
  # (b) the retry stays within the caps where the cap binds, and fits better.
  k <- gh1_k5(13)
  a <- .br_run(k$d, k$tg, "auto", 20L, max_weight = 130, min_weight = 0)
  o <- .br_run(k$d, k$tg, "oris", 20L, max_weight = 130, min_weight = 0)
  expect_identical(a$alg, "newton_kl"); expect_lte(max(a$w), 130 + 1e-8)
  expect_lt(gh1_mkl_solver(a$w, k$d, k$tg), gh1_mkl_solver(o$w, k$d, k$tg))
  # (d) a status-6 primary fires the retry too; oris fits better here and stays.
  g <- gh1_gen_small()
  o <- .br_run(g$d, g$tg, "oris", 2000L, max_weight = 4, min_weight = 0)
  a <- .br_run(g$d, g$tg, "auto", 2000L, max_weight = 4, min_weight = 0, verbose = 1L)
  expect_identical(o$status, 6L)
  expect_true(any(grepl("retrying with newton_kl", a$log)))
  expect_true(any(grepl("newton_kl retry not kept", a$log)))
  expect_identical(a$alg, "oris"); expect_identical(a$status, 6L); expect_identical(a$w, o$w)
  # (e) guard: a better retry inside the caps is kept, and its ORIS-only fields hold the
  # documented non-ORIS defaults.
  for (s in c(3, 5, 7, 13)) {
    k <- gh1_k5(s)
    a <- .br_run(k$d, k$tg, "auto", 20L, max_weight = 130, min_weight = 0, convergence = .br_thr("marginal_kl"))
    o <- .br_run(k$d, k$tg, "oris", 20L, max_weight = 130, min_weight = 0, convergence = .br_thr("marginal_kl"))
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
  a <- .br_run(k$d, k$tg, "auto", 12L, max_weight = 130, min_weight = 0, convergence = .br_thr("l1_weight"))
  expect_identical(a$alg, "newton_kl"); expect_identical(a$status, 0L)
  # (g) l1_weight does not measure fit: marginal_kl ranks the two runs.
  for (s in c(130, 235)) {
    k <- gh1_k5(s)
    a <- .br_run(k$d, k$tg, "auto", 30L, max_weight = 130, min_weight = 0, convergence = .br_thr("l1_weight"))
    o <- .br_run(k$d, k$tg, "oris", 30L, max_weight = 130, min_weight = 0, convergence = .br_thr("l1_weight"))
    expect_identical(a$alg, "newton_kl", label = paste("l1 seed", s))
    expect_lt(gh1_mkl_solver(a$w, k$d, k$tg), gh1_mkl_solver(o$w, k$d, k$tg))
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
    expect_identical(st(f$d, f$tg, 5L, 50, list(metric = "max_err", rule = rule, tol = 1e-3))$status, 4L, label = rule)
  # (c) under the fallback tolerance 1e-6, the default rule has not fired.
  s <- .br_skewed()
  expect_identical(st(s$d, s$tg, 20L, 4, list(), design_weights = s$dw)$status, 4L)
  # (d) "all" with a history rule and an absolute tolerance; (e) "any" with both.
  both <- function(sw) list(metric = "max_err", rule = "plateau", tol = 1e-3, absolute = .2, stop_when = sw)
  expect_identical(vapply(c(1L, 2L, 10L, 50L), function(b) st(f$d, f$tg, b, 50, both("all"))$status, 0L), c(4L, 4L, 4L, 0L))
  e <- st(f$d, f$tg, 50L, 50, both("any"))
  expect_identical(c(e$status, e$iter), c(0L, 1L))
  # (f) "all" with only the absolute criterion.
  only <- list(metric = "max_err", absolute = .2, stop_when = "all")
  for (b in c(1L, 2L, 10L, 50L)) expect_identical(st(f$d, f$tg, b, 50, only)$status, 0L, label = paste("all, absolute only", b))
})
