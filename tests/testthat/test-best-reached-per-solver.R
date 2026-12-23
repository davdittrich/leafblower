# GH1-F23 (leafblower-5gyp.25): every solver returns the best candidate of the run's selected
# metric, scored on the weights the exit returns, and a larger max_iterations never returns a
# worse one. test-oris-best-reached.R holds the oris rows. The metric is recomputed here from
# the weights (gh1_mkl_solver, gh1_mxe).

.brs_budgets <- c(1:12, 18L, 20L, 40L, 80L, 150L, 500L)
# Largest rise of the returned metric over the best at a smaller budget, and largest gap between
# best_error and the metric of the returned weights.
.brs_worst <- function(f, method, metric, mode, cap, acc = FALSE, budgets = .brs_budgets) {
  extra <- if (acc) list(accelerate = TRUE) else list()
  v <- vapply(budgets, function(b) {
    x <- do.call(.br_run, c(list(f$d, f$tg, method, b, design_weights = f$dw, max_weight = cap,
                                 min_weight = 0, bounds_mode = mode, convergence = .br_thr(metric)), extra))
    expect_identical(as.numeric(x$r$best_weights), x$w, label = paste(method, mode, b, "best_weights"))
    c(.br_score(x, f$d, f$tg, metric), x$r$best_error)
  }, c(0, 0))
  c(rise = max(v[1, -1] - cummin(v[1, ])[-ncol(v)]), gap = max(abs(v[1, ] - v[2, ])))
}
.brs_check <- function(f, name, cap, methods, metrics = c("marginal_kl", "max_err")) {
  eps <- gh1_slack(nrow(f$d), length(f$tg))
  for (m in methods) for (metric in metrics) for (mode in c("cell", "unit"))
    for (acc in if (m %in% c("raking", "greenkhorn")) c(FALSE, TRUE) else FALSE) {
      o <- .brs_worst(f, m, metric, mode, cap, acc)
      lab <- paste(name, m, if (acc) "accelerated", metric, mode)
      expect_lte(o[["rise"]], eps, label = paste(lab, "largest rise"))
      expect_lte(o[["gap"]], eps, label = paste(lab, "gap to best_error"))
    }
}
.brs_methods <- c("raking", "sinkhorn", "greenkhorn", "chebyshev", "greg")

test_that("Tests 1 and 2: a larger budget is never worse, best_error is the returned metric", {
  crd <- .crd5()
  .brs_check(crd, "crd", 5, .brs_methods)
  .brs_check(crd, "crd at an infeasible cap", 2, .brs_methods)
  .brs_check(crd, "crd at a wide cap", 9, "logit")
  .brs_check(.br_skewed(), "skewed design weights", 2, .brs_methods)
})

test_that("Tests 1 and 2 on survey-like margins", {
  skip_on_cran()
  .brs_check(gh1_gen_small(), "gen", 4, .brs_methods)
})

test_that("Test 3: l1_weight returns the smallest change of one sweep", {
  g <- gh1_gen_small(); eps <- gh1_slack(nrow(g$d), length(g$tg))
  for (m in list(list("raking", FALSE), list("raking", TRUE), list("sinkhorn", FALSE))) {
    v <- vapply(c(1L, 2L, 5L, 10L, 20L, 40L, 80L), function(b) {
      x <- .br_run(g$d, g$tg, m[[1]], b, max_weight = 4, min_weight = 0, accelerate = m[[2]],
                   convergence = .br_thr("l1_weight"))
      expect_identical(x$r$best_error, x$r$l1_weight_change, label = paste(m[[1]], b))
      x$r$l1_weight_change
    }, 0)
    expect_lte(max(diff(v)), eps, label = paste(m[[1]], m[[2]], "largest rise"))
  }
  # Two margins that meet the targets after a few sweeps: the reported change is the change of
  # the ONE sweep before the winner, recomputed from two runs that end there and one sweep earlier.
  f <- .crd5(); f$d$cell <- interaction(f$d$a, f$d$b, f$d$cc, drop = TRUE)
  for (m in c("raking", "sinkhorn")) {
    # accelerate = FALSE: an accelerated sweep of raking does not start where the run one sweep earlier ends.
    x <- lapply(4:5, function(b) .br_run(f$d, f$tg, m, b, max_weight = 50, min_weight = 0, accelerate = FALSE,
                                         convergence = .br_thr("l1_weight")))
    expect_identical(c(x[[1]]$r$best_iter, x[[2]]$r$best_iter), 4:5, label = m)
    cells <- vapply(x, function(o) tapply(o$w, f$d$cell, sum), numeric(nlevels(f$d$cell)))
    .expect_resid(x[[2]]$r$l1_weight_change, sum(abs(cells[, 2] - cells[, 1])) / nrow(f$d), m)
  }
})

test_that("Test 4: the chebyshev warm start does not depend on the budget", {
  f <- .crd5(); eps <- gh1_slack(500, 3)
  v <- vapply(c(4L, 80L), function(b)
    .br_score(.br_run(f$d, f$tg, "chebyshev", b, max_weight = 2, min_weight = 0,
                      convergence = .br_thr("marginal_kl")), f$d, f$tg, "marginal_kl"), 0)
  expect_lte(v[2], v[1] + eps)
  # A budget inside the warm start returns its winner and counts its sweeps.
  o <- .br_run(f$d, f$tg, "oris", 4L, max_weight = 2, min_weight = 0, convergence = .br_thr("marginal_kl"))
  x <- .br_run(f$d, f$tg, "chebyshev", 4L, max_weight = 2, min_weight = 0, convergence = .br_thr("marginal_kl"))
  expect_equal(x$w, o$w, tolerance = 1e-12)
  expect_identical(c(x$iter, x$r$best_iter), c(4L, o$r$best_iter))
  # The spent budget ends with status 0 when the last iterate meets the tolerance.
  one <- .br_run(data.frame(v = factor(c("a", "a"))), list(v = c(a = 1)), "chebyshev", 2L,
                 max_weight = 5, min_weight = 0)
  expect_identical(one$status, 0L)
})

test_that("Test 5: scoring a candidate does not change when a loop stops", {
  g <- gh1_gen_small()
  # status and iterations at cfa7e81, before BestExit (sinkhorn max_err: 40 since GH1-F17, which
  # empties the zero-target categories, so the plateau comes sooner). The "max_err" rows name no metric
  # there: they pin the run of metric "kl", named here since GH1-F83 changed sinkhorn's and
  # greenkhorn's default. raking and sinkhorn stop on a flat fit out of reach (GH1-F45, GH1-F108).
  for (x in list(list("raking", "marginal_kl", 5L, 50L), list("raking", "max_err", 5L, 20L),
                 list("sinkhorn", "marginal_kl", 5L, 30L), list("sinkhorn", "max_err", 5L, 40L),
                 list("greenkhorn", "marginal_kl", 4L, 150L), list("greenkhorn", "max_err", 5L, 20L))) {
    r <- .br_run(g$d, g$tg, x[[1]], 150L, max_weight = 4, min_weight = 0,
                 convergence = if (x[[2]] == "max_err") list(metric = "kl") else .br_thr(x[[2]]))
    expect_identical(c(r$status, r$iter), c(x[[3]], x[[4]]), label = paste(x[[1]], x[[2]]))
  }
})

test_that("Test 6: l1_weight is an error for a method that does not measure it", {
  f <- .crd5()
  for (m in c("greg", "chebyshev", "logit", "greenkhorn"))
    for (cv in list(list(metric = "l1_weight"), list(pct = 1e-3)))
      expect_error(harvest(f$d, f$tg, method = m, max_weight = 9, min_weight = 0, convergence = cv),
                   paste0("method '", m, "' does not measure .*l1_weight.*pct.*supported metrics: ",
                          "max_err, mean_err, kl, chi2, grake_norm, marginal_kl"), label = m)
  for (m in c("raking", "sinkhorn", "oris"))
    expect_identical(.br_run(f$d, f$tg, m, 5L, max_weight = 9, convergence = list(pct = 1e-3))$r$convergence_used$metric, "l1_weight")
})
