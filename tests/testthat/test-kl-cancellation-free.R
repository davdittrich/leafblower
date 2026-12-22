# GH1-F62 (leafblower-5gyp.64): the KL metric is a sum of terms >= 0 and keeps its relative
# accuracy as the fit approaches the target. The old term T * log((T + e) / (S + e)) has both
# signs near a fit, so its sum was rounding noise near 1e-16 and could be negative.

.kl_probe <- function(masses, targets, cells = seq_along(masses) - 1L) {
  sym <- getNativeSymbolInfo("C_lbw_metric_probe", getLoadedDLLs()[["leafblower"]])
  .Call(sym, 0L, list(as.integer(cells)), list(targets), masses, sum(masses), 0L, .6, numeric(0))$metrics[["marginal_kl"]]
}

test_that("marginal_kl keeps its relative accuracy near an exact fit", {
  t <- .5 + 1e-10
  for (p in c(10, 20, 26, 30, 40)) {
    d <- 2^-p
    kl <- .kl_probe(c(1 + d, 1 - d), c(.5, .5))
    # t * (h(x) + h(-x)) with h(x) = x - log(1 + x) and x = d / 2 / t, in closed form.
    exact <- -t * log1p(-(d / 2 / t)^2)
    expect_gte(kl, 0, label = paste("d = 2^-", p))
    expect_lte(abs(kl / exact - 1), 1e-14, label = paste("relative error at d = 2^-", p))
  }
})

test_that("mass outside the positive targets counts once, as its share", {
  # Zero-target bin with mass m; the two target bins keep mass .5 each. x = -m / (2 + 2m) / t.
  t <- .5 + 1e-10; m <- 1e-9; x <- -(m / (2 + 2 * m)) / t
  exact <- 2 * t * (x^2 / 2 - x^3 / 3) + m / (1 + m)
  expect_lte(abs(.kl_probe(c(.5, .5, m), c(.5, .5, 0)) / exact - 1), 1e-14)
  # The same mass in rows with a missing category (id -1).
  expect_lte(abs(.kl_probe(c(.5, .5, m), c(.5, .5), c(0L, 1L, -1L)) / exact - 1), 1e-14)
})

test_that("result$margin_kl uses the same term", {
  t <- .5 + 1e-10
  for (p in c(26, 30, 40)) {
    d <- 2^-p
    kl <- leafblower:::compute_quality_metrics(c(1 + d, 1 - d), list(a = c(x = .5, y = .5)),
                                               data.frame(a = factor(c("x", "y"))))$margin_kl
    expect_lte(abs(kl / (-t * log1p(-(d / 2 / t)^2)) - 1), 1e-14, label = paste("2^-", p))
  }
})

.kl_solve <- function(method, conv, ...) {
  d <- gh1_k5(9)$d
  tg <- lapply(d, function(f) setNames(c(.3, .25, .2, .15, .1), levels(f)))
  w <- suppressWarnings(harvest(d, tg, method = method, max_iterations = 500L, attach_weights = FALSE,
                                convergence = c(list(metric = "marginal_kl"), conv), ...))
  c(attr(w, "result"), list(mkl = gh1_mkl_solver(as.numeric(w), d, tg)))
}

test_that("a plateau rule stops at an exact fit", {
  # The KL of an exact fit falls to 1e-30 in steps above tol; at 1e-15 the plateau has fired.
  r <- .kl_solve("greenkhorn", list(rule = "plateau", tol = 1e-3), max_weight = 3)
  expect_identical(r$status, 0L)
  expect_lt(r$iterations, 500L)
})

test_that("an unreachable KL tolerance ends at the rounding level, without status 0", {
  # Below K g^2 / 2 no step can gain more than rounding, so the run ends before its budget;
  # the status still compares the KL of the returned weights with the user's tolerance.
  for (m in c("greenkhorn", "sinkhorn", "raking", "newton_kl")) for (acc in if (m %in% c("greenkhorn", "raking")) c(FALSE, TRUE) else FALSE) {
    r <- .kl_solve(m, list(rule = "threshold", tol = 1e-300), max_weight = 10, min_weight = 0, accelerate = acc)
    lab <- paste(m, acc)
    expect_lt(r$iterations, 500L, label = lab)
    expect_identical(r$status, if (r$mkl < 1e-300) 0L else 5L, label = lab)
  }
})
