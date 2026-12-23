# GH1-F62 (leafblower-5gyp.64): the KL metric is a sum of terms >= 0 and keeps its relative
# accuracy as the fit approaches the target. The old term T * log((T + e) / (S + e)) has both
# signs near a fit, so its sum was rounding noise near 1e-16 and could be negative.

.kl_probe <- function(masses, targets, cells = seq_along(masses) - 1L) {
  sym <- getNativeSymbolInfo("C_lbw_metric_probe", getLoadedDLLs()[["leafblower"]])
  .Call(sym, list(as.integer(cells)), list(targets), masses, sum(masses), 0L, .6)$metrics[["marginal_kl"]]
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
  # The same mass in rows with a missing category (id -1) does not count.
  expect_identical(.kl_probe(c(.5, .5, m), c(.5, .5), c(0L, 1L, -1L)), 0)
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

# GH1-F74 (leafblower-5gyp.74): the weight KL sums X log(X / D) - X + D, which is >= 0 for each cell.
.wkl <- function(X, D) .Call("C_lbw_weight_kl", X, D, length(X), PACKAGE = "leafblower")

test_that("the weight KL keeps its relative accuracy near the design weights", {
  for (d in c(1e-5, 1e-7, 1e-9)) {
    w <- c(1 + d, 1 - d); y <- w - 1
    exact <- sum(y^2 / 2 - y^3 / 6 + y^4 / 12 - y^5 / 20) / 2  # sum of (1 + y) log(1 + y) - y, over n
    expect_lte(abs(.wkl(w, c(1, 1)) / exact - 1), 1e-14, label = paste("solver objective at", d))
    w <- harvest(data.frame(a = c("x", "y")), list(a = c(x = .5 + d / 2, y = .5 - d / 2)), attach_weights = FALSE,
                 method = "raking", convergence = list(metric = "max_err", absolute = 1e-15))
    y <- as.numeric(w) - 1
    exact <- sum(y^2 / 2 - y^3 / 6 + y^4 / 12 - y^5 / 20) / 2
    expect_lte(abs(attr(w, "result")$weight_kl / exact - 1), 1e-14, label = paste("result$weight_kl at", d))
  }
})

test_that("the weight KL is >= 0 for a total other than n", {
  expect_equal(.wkl(c(.5, .5), c(1, 1)), (1 - log(2)) / 2, tolerance = 1e-14)
  expect_equal(.wkl(c(2, 1), c(1, 1)), (2 * log(2) - 1) / 2, tolerance = 1e-14)
})

test_that("a row with design weight 0 adds nothing to the solver objective", {
  # In unit mode it stays at min_weight in every solution, where its distance is infinite.
  d <- data.frame(a = c("x", "x", "x", "y", "y", "y"))
  dw <- c(0, 1.2, 1.2, 1.2, 1.2, 1.2)
  for (m in c("oris", "raking", "sinkhorn", "greenkhorn", "newton_kl")) {
    w <- suppressWarnings(harvest(d, list(a = c(x = .5, y = .5)), method = m, design_weights = dw, min_weight = .2,
                                  bounds_mode = "unit", attach_weights = FALSE))
    # Weights .2, 1.4, 1.4, 1, 1, 1: the sum of w log(w / d) - w + d over the five rows with design weight.
    expect_equal(as.numeric(w), c(.2, 1.4, 1.4, 1, 1, 1), tolerance = 1e-7, label = m)
    expect_equal(attr(w, "result")$convergence_used$solver_objective,
                 (2.8 * log(7 / 6) - 3 * log(1.2) + .2) / 6, tolerance = 1e-6, label = m)
  }
})
