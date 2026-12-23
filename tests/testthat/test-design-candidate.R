# chi2 and grake_norm count a margin by its shares; no method returns a worse fit than the design weights.
.dc_methods <- c("oris", "raking", "sinkhorn", "greenkhorn", "greg", "logit", "newton_kl", "chebyshev")
.dc_run <- function(...) {
  w <- suppressWarnings(harvest(..., attach_weights = FALSE))
  c(attr(w, "result"), list(returned = as.numeric(w)))
}

test_that("status 0 under chi2 and grake_norm means that every share fits, also with little non-missing weight", {
  d  <- data.frame(a = c("a", "b", NA), x = c("x", "x", "y"))
  tg <- list(a = c(a = .3, b = .7), x = c(x = 0, y = 1))
  for (m in .dc_methods) for (metric in c("chi2", "grake_norm")) {
    r <- .dc_run(d, tg, method = m, max_weight = 3, max_iterations = 500, convergence = list(metric = metric, absolute = 1e-6))
    if (r$status == 0L) expect_lt(r$max_error, 1e-3, label = paste(m, metric)) else expect_gt(r$max_error, .1)
  }
})

test_that("no method returns weights that fit worse than the design weights, but greg keeps a target of 0", {
  d  <- data.frame(a = c("x", "z"), b = c("t", "s"))
  tg <- list(a = c(x = 1, z = 0), b = c(t = .5, s = .5))
  design <- c(max_err = .5, mean_err = .25, kl = log(2), chi2 = .5, grake_norm = 1, marginal_kl = log(2))
  field  <- c(max_err = "max_error", mean_err = "mean_error", kl = "kl", chi2 = "chi2", grake_norm = "grake_norm",
              marginal_kl = "margin_kl")
  for (metric in names(field)) {
    run <- function(m) .dc_run(d, tg, method = m, max_weight = 5, max_iterations = 200,
                               convergence = list(metric = metric, rule = "threshold", tol = 1e-6))
    for (m in setdiff(.dc_methods, "greg"))
      expect_lte(run(m)[[field[[metric]]]], design[[metric]] * (1 + 1e-9), label = paste(m, metric))
    expect_equal(run("greg")$returned, c(2, 0), label = paste("greg", metric))
  }
})
