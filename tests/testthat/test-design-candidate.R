# chi2 and grake_norm count a margin by its shares.
.dc_methods <- c("oris", "raking", "sinkhorn", "greenkhorn", "greg", "logit", "newton_kl", "chebyshev")
.dc_run <- function(...) attr(suppressWarnings(harvest(..., attach_weights = FALSE)), "result")

test_that("status 0 under chi2 and grake_norm means that every share fits, also with little non-missing weight", {
  d  <- data.frame(a = c("a", "b", NA), x = c("x", "x", "y"))
  tg <- list(a = c(a = .3, b = .7), x = c(x = 0, y = 1))
  for (m in .dc_methods) for (metric in c("chi2", "grake_norm")) {
    r <- .dc_run(d, tg, method = m, max_weight = 3, max_iterations = 500, convergence = list(metric = metric, absolute = 1e-6))
    if (r$status == 0L) expect_lt(r$max_error, 1e-3, label = paste(m, metric)) else expect_gt(r$max_error, .1)
  }
})
