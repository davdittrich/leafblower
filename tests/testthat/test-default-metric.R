# GH #1 F66: one owner of the default metric (default_metric in src/calib_dispatch.hpp). Mirror:
# python/leafblower/test_default_metric.py, which also covers rk_calibrate (C API).
.f66 <- function(method, convergence = NULL, ...) {
  df <- data.frame(a = rep(c("x", "x", "y", "z"), 100), b = rep(c("p", "q", "p", "p", "q"), 80))
  tg <- list(a = c(x = .4, y = .35, z = .25), b = c(p = .5, q = .5))
  attr(suppressWarnings(harvest(df, tg, method = method, convergence = convergence,
                                attach_weights = FALSE, ...)), "result")
}

test_that("a run that names no metric uses the default of its method", {
  want <- c(auto = "marginal_kl", oris = "marginal_kl", raking = "marginal_kl", sinkhorn = "marginal_kl",
            greenkhorn = "marginal_kl", newton_kl = "marginal_kl", greg = "chi2",
            chebyshev = "max_err", logit = "max_err")
  for (conv in list(NULL, list(tol = 1e-3), list(absolute = 1e-6), list(improvement = 1e-3)))
    expect_identical(vapply(names(want), function(m) .f66(m, conv)$convergence_used$metric, ""), want,
                     info = deparse(conv))
})

test_that("a named metric, rule and stop_when hold with the shorthands", {
  for (conv in list(list(absolute = 1e-6), list(improvement = 1e-3)))
    for (metric in c("max_err", "kl"))
      expect_identical(.f66("oris", c(conv, metric = metric))$convergence_used$metric, metric)
  expect_identical(.f66("oris", list(improvement = 1e-3, rule = "plateau"))$convergence_used$rule, "plateau")
  p <- parse_convergence(list(improvement = 1e-3, absolute = 1e-6, stop_when = "all"))
  expect_identical(p[c("pct_tol", "absolute_tol", "stop_when")],
                   list(pct_tol = 1e-3, absolute_tol = 1e-6, stop_when = "all"))
})

test_that("a tolerance of the default metric bounds each share error by sqrt(tol / 2)", {
  tol <- 1e-3
  for (m in c("oris", "raking", "sinkhorn", "greenkhorn", "newton_kl")) {
    r <- .f66(m, list(absolute = tol))
    expect_identical(r$status, 0L, info = m)
    expect_lt(r$margin_kl, tol)
    expect_lte(r$max_error, sqrt(tol / 2))
  }
})
