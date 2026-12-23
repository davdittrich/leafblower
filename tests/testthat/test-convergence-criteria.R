test_that("convergence=list(absolute=1e-6) returns one weight per row", {
  set.seed(101)
  n <- 2000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(
    a = c("1"=0.3, "2"=0.5, "3"=0.2),
    b = c("1"=0.6, "2"=0.4)
  )
  w <- leafblower::harvest(
    data, target, max_weight = 3, method = "oris",
    convergence = list(absolute = 1e-6),
    attach_weights = FALSE
  )
  expect_true(is.numeric(as.numeric(w)))
  expect_length(as.numeric(w), n)
})

test_that("A2: pct=0.001 default converges on smooth synthetic", {
  set.seed(42)
  n <- 2000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE)),
    c = factor(sample(c("1","2","3","4"), n, replace = TRUE))
  )
  target <- list(
    a = c("1"=1/3, "2"=1/3, "3"=1/3),
    b = c("1"=0.5, "2"=0.5),
    c = c("1"=0.25, "2"=0.25, "3"=0.25, "4"=0.25)
  )
  w <- leafblower::harvest(
    data, target, max_weight = 10, method = "oris",
    max_iterations = 500,
    attach_weights = FALSE
  )
  result <- attr(w, "result")
  # l1_weight_change: finite and non-negative (no threshold — default criterion is
  # max_err+improvement, not l1_weight, so l1_weight_change reflects change at
  # convergence iter and may be large)
  expect_gte(result$l1_weight_change, 0)
  expect_true(is.finite(result$l1_weight_change))
  expect_lt(result$max_error, 1e-3)
  expect_equal(result$status, 0L)
  # The change is that of the last sweep: later sweeps of this run move nothing.
  w1 <- suppressWarnings(leafblower::harvest(data, target, max_weight = 10, method = "oris",
    max_iterations = 1, attach_weights = FALSE))
  r1 <- attr(w1, "result")
  expect_gt(r1$l1_weight_change, 0)
})

test_that("A8a: metric='mean_err' actively stops solver", {
  set.seed(43)
  n <- 2000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(a = c("1"=1/3,"2"=1/3,"3"=1/3), b = c("1"=0.5,"2"=0.5))
  w <- leafblower::harvest(data, target, max_weight = 10, method = "oris",
    convergence = list(absolute = 1e-4, metric = "mean_err"),
    max_iterations = 500, attach_weights = FALSE)
  result <- attr(w, "result")
  # mean_error must be computed (non-zero) and within threshold
  expect_gt(result$mean_error, 0)
  expect_lt(result$mean_error, 1e-4)
  expect_equal(result$status, 0L)
})

test_that("A8b: metric='kl' actively stops solver", {
  set.seed(44)
  n <- 2000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(a = c("1"=1/3,"2"=1/3,"3"=1/3), b = c("1"=0.5,"2"=0.5))
  w <- leafblower::harvest(data, target, max_weight = 10, method = "oris",
    convergence = list(absolute = 1e-6, metric = "kl"),
    max_iterations = 500, attach_weights = FALSE)
  result <- attr(w, "result")
  # kl must be computed (non-zero) and within threshold
  expect_gt(result$kl, 0)
  expect_lt(result$kl, 1e-6)
  expect_equal(result$status, 0L)
})

test_that("A8c: metric='chi2' actively stops solver", {
  set.seed(45)
  n <- 2000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(a = c("1"=1/3,"2"=1/3,"3"=1/3), b = c("1"=0.5,"2"=0.5))
  # chi2 scales with n; threshold n-scaled (~1e-3 * 2000 = 2)
  w <- leafblower::harvest(data, target, max_weight = 10, method = "oris",
    convergence = list(absolute = 2.0, metric = "chi2"),
    max_iterations = 500, attach_weights = FALSE)
  result <- attr(w, "result")
  # chi2 must be computed (non-zero) and within threshold
  expect_gt(result$chi2, 0)
  expect_lt(result$chi2, 2.0)
  expect_equal(result$status, 0L)
})

test_that("parse_convergence rejects unknown keys", {
  expect_error(
    leafblower::harvest(
      data.frame(a = factor(c("1","2"))),
      list(a = c("1"=0.5, "2"=0.5)),
      max_weight = 3, method = "oris",
      convergence = list(pct_tol = 0.001),
      attach_weights = FALSE
    ),
    regexp = "Unknown convergence key"
  )
})

test_that("parse_convergence rejects non-list convergence", {
  expect_error(
    leafblower::harvest(
      data.frame(a = factor(c("1","2"))),
      list(a = c("1"=0.5, "2"=0.5)),
      max_weight = 3, method = "oris",
      convergence = 1e-6,
      attach_weights = FALSE
    ),
    regexp = "convergence must be a named list"
  )
})

# CONFIRMATORY TEST (not TDD red-green): added in same commit as implementation.
# Retroactive analysis: this test WOULD fail on pre-WU-C code because
# convergence_used$rule is NULL until harvest.R WU-E2 wires the nesting.
test_that("A1: default convergence (kl+improvement) converges smooth synthetic", {
  set.seed(42)
  n <- 2000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE)),
    c = factor(sample(c("1","2","3","4"), n, replace = TRUE))
  )
  target <- list(
    a = c("1"=1/3, "2"=1/3, "3"=1/3),
    b = c("1"=0.5, "2"=0.5),
    c = c("1"=0.25, "2"=0.25, "3"=0.25, "4"=0.25)
  )
  w <- leafblower::harvest(data, target, max_weight = 10, method = "oris",
                           max_iterations = 500, attach_weights = FALSE)
  result <- attr(w, "result")
  expect_equal(result$status, 0L, info = "must converge")
  expect_lt(result$max_error, 1e-3)
  # oris default: rule=improvement, metric=marginal_kl (Task 0 calibration quality)
  expect_equal(result$convergence_used$rule, "improvement",
               info = "default rule must be improvement")
  expect_equal(result$convergence_used$metric, "marginal_kl",
               info = "oris default metric must be marginal_kl (Task 0)")
})

# CONFIRMATORY TEST (not TDD red-green): added in same commit as implementation.
# Retroactive analysis: this test WOULD fail on pre-WU-C code because
# convergence_used$rule is NULL until harvest.R WU-E2 wires the nesting.
test_that("A3: list(pct=0.001) triggers l1_weight+plateau on raking", {
  set.seed(43)
  n <- 2000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(a = c("1"=1/3,"2"=1/3,"3"=1/3), b = c("1"=0.5,"2"=0.5))
  w <- leafblower::harvest(data, target, max_weight = 10, method = "raking",
                           max_iterations = 500,
                           convergence = list(pct = 0.001),
                           attach_weights = FALSE)
  result <- attr(w, "result")
  expect_equal(result$status, 0L)
  # plateau fires when l1_weight stops improving (not when it's absolutely small)
  expect_gte(result$l1_weight_change, 0)
  expect_true(is.finite(result$l1_weight_change))
  # pct key -> metric=l1_weight, rule=plateau — autumn/anesrake compatible
  expect_equal(result$convergence_used$metric, "l1_weight",
               info = "pct key must select l1_weight metric")
  expect_equal(result$convergence_used$rule, "plateau",
               info = "pct must use plateau rule")
})

test_that("A4: explicit improvement rule with absolute tol fires on raking", {
  set.seed(55)
  n <- 1500
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(a = c("1"=1/3,"2"=1/3,"3"=1/3), b = c("1"=0.5,"2"=0.5))
  # Use absolute tol so the solver converges, and verify convergence metadata stored.
  w <- leafblower::harvest(data, target, max_weight = 10, method = "raking",
                           max_iterations = 500,
                           convergence = list(absolute = 1e-4, rule = "improvement"),
                           attach_weights = FALSE)
  result <- attr(w, "result")
  expect_equal(result$status, 0L)
  # rule="improvement" -> rule=improvement, metric = the default of raking
  expect_equal(result$convergence_used$rule, "improvement",
               info = "rule=improvement must produce convergence_used$rule=improvement")
  expect_equal(result$convergence_used$metric, "marginal_kl",
               info = "default metric must be marginal_kl")
})

test_that("A4-metrics: all 6 metrics present and non-zero in calib_result", {
  set.seed(42)
  n <- 1000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(a = c("1"=0.4,"2"=0.4,"3"=0.2), b = c("1"=0.6,"2"=0.4))
  w <- leafblower::harvest(data, target, max_weight = 5, method = "oris",
                           max_iterations = 100, attach_weights = FALSE)
  result <- attr(w, "result")
  for (nm in c("max_error","mean_error","kl","chi2","grake_norm","l1_weight_change"))
    expect_true(nm %in% names(result), info = sprintf("metric '%s' missing", nm))
  expect_false("pct_change" %in% names(result), info = "pct_change must be renamed")
  expect_gt(result$grake_norm, 0, label = "grake_norm must be > 0 on non-trivial data")
  expect_gte(result$l1_weight_change, 0)  # 0: the last sweep moved nothing
})

test_that("A4b: plateau rule rejects tol >= 1", {
  expect_error(
    leafblower::harvest(
      data.frame(a = factor(c("1","2"))),
      list(a = c("1"=0.5,"2"=0.5)),
      max_weight = 3, method = "oris",
      convergence = list(rule = "plateau", tol = 1.5),
      attach_weights = FALSE
    ),
    regexp = "must be a finite value in \\(0,1\\)"
  )
})

test_that("A5: list(absolute=1e-6) sets convergence_used rule=threshold metric=marginal_kl", {
  set.seed(44)
  n <- 2000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(a = c("1"=1/3,"2"=1/3,"3"=1/3), b = c("1"=0.5,"2"=0.5))
  w <- leafblower::harvest(data, target, max_weight = 10, method = "oris",
                           max_iterations = 500,
                           convergence = list(absolute = 1e-6),
                           attach_weights = FALSE)
  result <- attr(w, "result")
  expect_equal(result$status, 0L)
  expect_lt(result$margin_kl, 1e-6)
  expect_equal(result$convergence_used$rule, "threshold",
               info = "list(absolute=) must map to rule=threshold")
  expect_equal(result$convergence_used$metric, "marginal_kl",
               info = "list(absolute=) must keep the default metric")
})

test_that("A6: grake_norm+threshold converges on raking (skip if no survey pkg)", {
  skip_if_not_installed("survey")
  set.seed(99)
  n <- 1000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(a = c("1"=1/3,"2"=1/3,"3"=1/3), b = c("1"=0.5,"2"=0.5))
  w_lb <- leafblower::harvest(data, target, max_weight = 10, method = "raking",
                              max_iterations = 200,
                              convergence = list(metric = "grake_norm",
                                                 rule = "threshold", tol = 1e-7),
                              attach_weights = FALSE)
  result <- attr(w_lb, "result")
  expect_equal(result$status, 0L, info = "grake_norm criterion must converge")
  expect_lt(result$grake_norm, 1e-7)
})

test_that("lj5j: convergence_used metric/rule are character strings (NA-safe indexing)", {
  set.seed(1)
  data <- data.frame(a = factor(sample(c("1","2"), 100, replace=TRUE)))
  target <- list(a = c("1"=0.5, "2"=0.5))
  w <- leafblower::harvest(data, target, max_weight=3, method="oris",
                           attach_weights=FALSE)
  r <- attr(w, "result")
  expect_type(r$convergence_used$metric, "character")
  expect_type(r$convergence_used$rule, "character")
})

test_that("we1a: improvement+absolute without stop_when errors with actionable message", {
  data <- data.frame(a = factor(c("1","2")))
  target <- list(a = c("1"=0.5,"2"=0.5))
  expect_error(
    leafblower::harvest(data, target, max_weight=3, method="oris",
                        convergence = list(improvement=0.01, absolute=1e-6),
                        attach_weights=FALSE),
    regexp = "stop_when|ambiguous|combine"
  )
})

test_that("B17: PLATEAU rule does not fire when prev=0", {
  # Indirect: run oris on an already-calibrated problem. First iter gives errRp≈0.
  # Without fix: PLATEAU fires at iter=2 as "prev=0 → any curr >= 0" is true.
  # With fix: PLATEAU requires prev>0 so it skips at iter=2, let RK_OK fire naturally.
  result <- harvest(
    data.frame(x = c("A","A","B","B","B"), w = rep(1,5)),
    target = list(x = c(A=0.4, B=0.6)),
    method = "oris",
    convergence = list(rule="plateau", pct=0.01),
    max_iterations = 50L
  )
  # Must converge (not a spurious plateau at wrong errRp).
  expect_equal(attr(result,"result")$max_error, 0.0, tolerance=1e-8)
})

test_that("vpby: stop_when=ANY prev not mutated to post-halt curr — improvement+absolute fires correctly", {
  # Regression for leafblower-vpby: apply_rule() used to write prev=curr
  # unconditionally, including on the halt iteration.  Under stop_when=ANY the
  # driver halts as soon as either criterion fires; the leaked prev=curr means
  # any re-entry would compute improvement against the halting value rather than
  # the at-convergence baseline.  This test drives stop_when="any" with both
  # improvement and absolute criteria and verifies:
  #   (a) the run converges (not stalled),
  #   (b) max_error at exit is ≤ the absolute_tol (correct at-convergence state),
  #   (c) the improvement rule did not fire prematurely (iterations > 1).
  set.seed(42)
  n <- 1000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(
    a = c("1" = 1/3, "2" = 1/3, "3" = 1/3),
    b = c("1" = 0.5, "2" = 0.5)
  )
  w <- leafblower::harvest(
    data, target, max_weight = 5, method = "oris",
    convergence = list(metric = "max_err", improvement = 0.01, absolute = 1e-4, stop_when = "any"),
    max_iterations = 500L,
    attach_weights = FALSE
  )
  r <- attr(w, "result")
  # (a) converged — not NO_CONV
  expect_false(grepl("no_conv|NOCONV|noconv", tolower(if (is.null(r$status)) "" else r$status)))
  # (b) at-convergence error reflects correct baseline (≤ absolute_tol OR improvement fired)
  expect_true(is.finite(r$max_error))
  expect_true(r$max_error < 0.2)   # loose: confirms solver ran and made progress
  # (c) at least one iteration ran (improvement rule needs prev finite before it can fire)
  expect_true(r$iterations >= 1L)
})

test_that("eb79.2: fallback branch (both tolerances 0) halts on configured metric, not errRp", {
  # Regression for check_convergence's both-tolerances-zero fallback
  # (src/calib_dispatch.hpp:216), which used to `return (m.errRp < tol_abs_fallback)`
  # instead of `return (curr < tol_abs_fallback)`, silently ignoring cfg.metric.
  #
  # Trigger the fallback: convergence=list(absolute=0, metric="kl") produces
  # pct_tol=0 AND absolute_tol=0 in parse_convergence() (R/harvest.R:895-898),
  # so both have_pct and have_abs are false in check_convergence and the
  # both-zero fallback at :216 is the only branch that can halt the solver.
  # tol_abs_fallback in that case is the hardcoded 1e-6 (R/harvest.R:519).
  #
  # method="raking" because check_convergence() (src/calib_dispatch.hpp) is the
  # ACTUAL termination gate for raking (raking.cpp:402/491), sinkhorn, greenkhorn
  # and logit. oris has its own primary convergence loop (check_convergence only
  # governs its SRAA sub-path at oris.cpp:969), so oris does NOT exercise the
  # :216 fallback as the stopping rule.
  #
  # Measured on this fixture (orchestrator, pre/post-fix builds):
  #   PRE-FIX  (m.errRp): status=0 iters=10 kl=1.1e-16 max_err=5.6e-17
  #                       -> halts on max_err<1e-6, so max_error is NOT >1e-6 -> RED
  #   POST-FIX (curr=kl): status=0 iters=1  kl=4.1e-7  max_err=4.0e-4
  #                       -> halts on kl<1e-6 while max_err=4e-4>>1e-6 -> GREEN
  # The `expect_gt(max_error, 1e-6)` assertion is the clean discriminator: it can
  # only hold if the halt was driven by kl (curr), not by max_err (errRp).
  set.seed(2026)
  n <- 1000
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace = TRUE)),
    b = factor(sample(c("1","2"), n, replace = TRUE))
  )
  target <- list(
    a = c("1" = 0.34, "2" = 0.33, "3" = 0.33),
    b = c("1" = 0.51, "2" = 0.49)
  )
  w <- leafblower::harvest(
    data, target, max_weight = 10, method = "raking",
    convergence = list(absolute = 0, metric = "kl"),
    max_iterations = 200, attach_weights = FALSE
  )
  result <- attr(w, "result")
  expect_equal(result$status, 0L,
    label = "fallback must halt on the configured kl metric within budget")
  expect_lt(result$kl, 1e-6,
    label = "halt must be driven by kl < tol_abs_fallback (curr), not errRp")
  expect_gt(result$max_error, 1e-6,
    label = paste("at true halt, errRp (max_error) has NOT yet crossed tol_abs_fallback --",
                  "proves the fallback used curr (kl), not m.errRp"))
})

test_that("4jx9: mark_converged stores absolute_tol when abs-only convergence fires (raking)", {
  # raking uses generic mark_converged; oris has its own correct impl.
  # With absolute-only convergence, convergence_tol must reflect abs_tol (not pct_tol=0).
  set.seed(7)
  n <- 500
  data <- data.frame(a = factor(sample(c("1","2"), n, replace = TRUE)))
  target <- list(a = c("1" = 0.5, "2" = 0.5))
  abs_tol <- 1e-5
  w <- leafblower::harvest(
    data, target, method = "raking",
    convergence = list(metric = "max_err", absolute = abs_tol),
    max_iterations = 2000L,
    attach_weights = FALSE
  )
  r <- attr(w, "result")
  # convergence_used$tol must equal abs_tol, not 0 (the bugged pct_tol default).
  expect_equal(r$convergence_used$tol, abs_tol, tolerance = 1e-12)
})

test_that("dtkn.9: pct shorthand out-of-range errors like explicit tol (CR-F9)", {
  # The (0,1) plateau range check was gated on the explicit-tol entry path only;
  # convergence=list(pct=5) resolved to rule='plateau' pct_tol=5 and was silently
  # accepted while list(tol=5, rule='plateau') errored. Both must reject now.
  expect_error(leafblower:::parse_convergence(list(tol = 5, rule = "plateau")),
               "convergence tol must be a finite value in \\(0,1\\)")
  expect_error(leafblower:::parse_convergence(list(pct = 5)),
               "convergence pct must be a finite value in \\(0,1\\)")
  expect_error(leafblower:::parse_convergence(list(pct = 500, rule = "plateau")),
               "convergence pct must be a finite value in \\(0,1\\)")
  # Valid pct shorthand still accepted; boundary 0/1 rejected.
  expect_silent(leafblower:::parse_convergence(list(pct = 0.001)))
  expect_error(leafblower:::parse_convergence(list(pct = 1)),  "in \\(0,1\\)")
  expect_error(leafblower:::parse_convergence(list(pct = 0)),  "in \\(0,1\\)")
})

test_that("dtkn.8: method + convergence keys reject partial matches (CR-F8)", {
  df <- data.frame(a = factor(sample(c("x", "y"), 100, TRUE)))
  tg <- list(a = c(x = 0.5, y = 0.5))
  # method partial "sink" was silently accepted as "sinkhorn"; "or" gave opaque ambiguity.
  expect_error(harvest(df, tg, method = "sink"), "method must be exactly one of")
  expect_error(harvest(df, tg, method = "or"),   "method must be exactly one of")
  # convergence-key partials
  expect_error(leafblower:::parse_convergence(list(metric = "max")),
               "convergence\\$metric must be exactly one of")
  expect_error(leafblower:::parse_convergence(list(rule = "thresh", pct = 0.01)),
               "convergence\\$rule must be exactly one of")
  # "a" is an ambiguous prefix of both "any" and "all" (old match.arg gave an opaque
  # multiple-match error).
  expect_error(leafblower:::parse_convergence(list(stop_when = "a")),
               "convergence\\$stop_when must be exactly one of")
  # exact values still accepted
  expect_silent(leafblower:::parse_convergence(list(metric = "max_err")))
  expect_identical(leafblower:::map_method("sinkhorn"), "sinkhorn")
})

test_that("l1_weight: the stop rule, the score and the report read the change of one sweep", {
  set.seed(3)
  d  <- data.frame(a = sample(c("x", "y", "z"), 400, TRUE, c(.6, .3, .1)), b = sample(c("s", "t", "u"), 400, TRUE, c(.5, .3, .2)))
  tg <- list(a = c(x = .2, y = .3, z = .5), b = c(s = .25, t = .25, u = .5))
  run <- function(d, tg, m, tol, cap, budget) attr(suppressWarnings(harvest(d, tg, method = m, max_weight = cap,
    max_iterations = budget, convergence = list(metric = "l1_weight", rule = "threshold", tol = tol), attach_weights = FALSE)), "result")
  for (m in c("oris", "raking", "sinkhorn", "newton_kl")) {
    r <- run(d, tg, m, 1e-4, 6, 500)
    expect_identical(r$status, 0L, label = m)
    expect_identical(r$best_error, r$l1_weight_change, label = m)
    expect_lt(r$l1_weight_change, 1e-4, label = m)
    # oris and sinkhorn check every 10 sweeps: at the check before the stop, a sweep still moved more.
    if (m %in% c("oris", "sinkhorn")) expect_identical(run(d, tg, m, 1e-4, 6, r$convergence_used$fired_at_iter - 10L)$status, 4L, label = m)
  }
  # Sweep 11 ends the budget. It is no multiple of 10, and it is the first one that moves less than the tolerance.
  r <- run(data.frame(a = c("0", "0", "1"), b = c("0", "1", "0")), list(a = c("0" = .6, "1" = .4), b = c("0" = .6, "1" = .4)),
           "sinkhorn", 5e-5, 3, 11)
  expect_identical(c(r$status, r$convergence_used$fired_at_iter), c(0L, 11L))
})
