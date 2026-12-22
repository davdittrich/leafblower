# GH1-F52 (leafblower-5gyp.54): oris runs one loop. Its old options and result fields are gone.

.f52 <- withr::with_seed(55, list(
  df = data.frame(a = sample(letters[1:3], 500L, TRUE), b = sample(letters[1:3], 500L, TRUE)),
  tg = list(a = c(a = .33, b = .33, c = .34), b = c(a = .33, b = .33, c = .34))))
.f52_run <- function(...) harvest(.f52$df, .f52$tg, max_weight = 5, min_weight = 0, attach_weights = FALSE, ...)

test_that("the result has no field of a removed option", {
  gone <- c("min_alpha_seen", "final_alpha", "eta_final", "sraa_demoted", "metric_first_check", "metric_prev_check",
            "prev_check_iter", "greedy_sweeps_taken", "homotopy_levels_used", "homotopy_final_factor")
  for (m in c("oris", "newton_kl", "raking"))
    expect_identical(intersect(names(attr(.f52_run(method = m), "result")), gone), character(), label = m)
})

test_that("harvest() names a removed option as unknown", {
  gone <- list(eta_schedule = "tang_dynamic", eta_start = 5, eta_end = 1, eta_schedule_power = 1,
               homotopy_levels = 3L, homotopy_start_factor = 2, homotopy_budget_p = 1)
  for (o in names(gone))
    expect_warning(do.call(.f52_run, c(list(method = "oris"), gone[o])),
                   paste0("unknown argument(s) ignored: ", o), fixed = TRUE)
})

test_that("LBW_ORIS_FORCE_DAMPING does not change the weights", {
  a <- .f52_run(method = "oris")
  b <- withr::with_envvar(c(LBW_ORIS_FORCE_DAMPING = "on"), .f52_run(method = "oris"))
  expect_identical(as.numeric(b), as.numeric(a))
})

test_that("verbose = 2 logs no count of capped cells", {
  log <- capture.output(.f52_run(method = "oris", verbose = 2L))
  expect_true(any(grepl("log10(f) range", log, fixed = TRUE)))
  expect_false(any(grepl("n_cap_active", log)))
})

test_that("scheduler = \"greedy\" is an option of raking only", {
  for (m in c("oris", "auto", "sinkhorn", "greg", "chebyshev", "greenkhorn", "logit", "newton_kl"))
    expect_error(.f52_run(method = m, scheduler = "greedy"),
                 "scheduler='greedy' is only supported for method='raking'", fixed = TRUE, label = m)
  expect_identical(attr(.f52_run(method = "raking", scheduler = "greedy"), "result")$status, 0L)
})
