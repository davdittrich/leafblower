# CR-D5 (leafblower-j7x8.5): the result of method="auto" carries the diagnostics of the solver
# whose weights it returns. GH #1 T4b: the newton_kl retry replaces the ORIS result only when it
# fits better; here ORIS fits better, so its diagnostics stay. test-oris-best-reached.R (Test 7 e)
# checks the reset of the ORIS-only fields on a kept retry.

test_that("AUTO keeps the ORIS result and its diagnostics when the retry fits worse (CR-D5)", {
  set.seed(11); n <- 500
  df <- data.frame(a  = factor(sample(c("x", "y", "z"), n, TRUE, c(.85, .10, .05))),
                   b  = factor(sample(c("p", "q"),      n, TRUE, c(.75, .25))),
                   cc = factor(sample(c("m", "o"),      n, TRUE, c(.6, .4))))
  tgt <- list(a = c(x = 0.34, y = 0.33, z = 0.33), b = c(p = 0.5, q = 0.5), cc = c(m = 0.5, o = 0.5))

  # A plain ORIS run at this budget misses its criterion (the retry trigger).
  oris_primary <- attr(suppressWarnings(
    harvest(df, tgt, method = "oris", max_iter = 8)), "result")
  expect_gte(oris_primary$homotopy_levels_used, 1L)
  expect_true(oris_primary$status %in% c(1L, 4L))    # NOCONV/BUDGET: retry trigger

  # The primary route and the retry are asserted separately from the verbose log lines.
  L <- NULL
  msgs <- capture.output(type = "output",
    L <- attr(suppressWarnings(
      harvest(df, tgt, method = "auto", max_iter = 8, verbose = 1L)), "result"))
  expect_true(any(grepl("ORIS iter 1:", msgs)))               # primary route = ORIS
  expect_true(any(grepl("retrying with newton_kl", msgs)))    # retry fired
  expect_true(any(grepl("newton_kl retry not kept", msgs)))
  expect_equal(L$algorithm_used, "oris")
  for (f in c("status", "iterations", "best_iter", "best_error", "homotopy_levels_used",
              "n_xcur_writes_per_iter_last", "final_alpha", "sor"))
    expect_identical(L[[f]], oris_primary[[f]], label = f)
})
