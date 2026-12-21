# CR-D5 (leafblower-j7x8.5): on method="auto" fallback (ORIS primary NOCONV/BUDGET
# → newton_kl), the exported result must carry the winning (newton) solver's
# diagnostics, NOT stale ORIS-only fields left over from the abandoned primary run.

test_that("auto-fallback resets stale ORIS diagnostics to non-ORIS defaults (CR-D5)", {
  set.seed(11); n <- 500
  df <- data.frame(a  = factor(sample(c("x", "y", "z"), n, TRUE, c(.85, .10, .05))),
                   b  = factor(sample(c("p", "q"),      n, TRUE, c(.75, .25))),
                   cc = factor(sample(c("m", "o"),      n, TRUE, c(.6, .4))))
  tgt <- list(a = c(x = 0.34, y = 0.33, z = 0.33), b = c(p = 0.5, q = 0.5), cc = c(m = 0.5, o = 0.5))

  # Sanity: a plain ORIS run on this fixture populates ORIS-only diagnostics
  # (homotopy_levels_used >= 1) and exhausts the tiny budget (the retry trigger),
  # so the reset below is load-bearing — without it, the fallback result would
  # surface these stale.
  oris_primary <- attr(suppressWarnings(
    harvest(df, tgt, method = "oris", max_iter = 8)), "result")
  expect_gte(oris_primary$homotopy_levels_used, 1L)
  expect_true(oris_primary$status %in% c(1L, 4L))    # NOCONV/BUDGET: retry trigger

  # method="auto" + tiny budget: the ORIS primary (compressed route, K = 3)
  # NOCONV/BUDGETs, triggering the newton_kl fallback. The primary route and the
  # retry are asserted separately from the verbose log lines of each stage.
  msgs <- character(0)
  L <- attr(withCallingHandlers(
    harvest(df, tgt, method = "auto", max_iter = 8, verbose = 1L),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") },
    warning = function(w) invokeRestart("muffleWarning")), "result")
  expect_true(any(grepl("ORIS iter 1:", msgs)))               # primary route = ORIS
  expect_true(any(grepl("retrying with newton_kl", msgs)))    # retry fired
  expect_equal(L$algorithm_used, "newton_kl")                 # final = retry result

  # ORIS-only diagnostics reset to documented non-ORIS defaults (leafblower.h):
  expect_equal(L$homotopy_levels_used, 0L)           # ORIS sets >=1; newton owns none
  expect_equal(L$n_xcur_writes_per_iter_last, 0L)
  expect_equal(L$min_alpha_seen, 1.0)
  expect_equal(L$final_alpha, 1.0)
  expect_equal(L$homotopy_final_factor, 1.0)
  expect_equal(L$greedy_sweeps_taken, 0L)
  expect_equal(L$eta_final, 0.0)
  expect_false(isTRUE(L$sraa_demoted))
  expect_equal(L$sor$omega_mean, 1.0)
  expect_equal(L$sor$min_omega, 1.0)
})
