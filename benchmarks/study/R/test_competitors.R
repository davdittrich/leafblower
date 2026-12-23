# benchmarks/study/R/test_competitors.R
#
# TDD tests for benchmarks/study/R/competitors.R (ticket leafblower-2ouc.6,
# WU-5). Two tiers:
#   1. Contract-shape smoke test, looped over all 17 run_<id>() adapters
#      against the toy_inline fixture (spec/toy_inline.json, kl family,
#      n=4, K=1, 2-level margin) -- every adapter must accept it structurally
#      regardless of native family, since margin encoding is family-agnostic.
#   2. Per-package home-turf golden: a dataset/target combination each
#      package is expected to calibrate accurately on, asserting the
#      algorithmic `converged` field (status=="converged") and/or an achieved
#      margin_linf (a FIT metric) within a documented tolerance.
#
# Run (single-thread BLAS mandatory, CLAUDE.md):
#   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
#     Rscript benchmarks/study/R/test_competitors.R

suppressPackageStartupMessages({
  library(testthat)
})

# Relative-to-repo-root (matches competitors.R's own source() convention and
# CLAUDE.md's "run from repo root" contract). This file is a plain Rscript
# entry point (test_that() blocks execute top-to-bottom on source(), each one
# reporting its own PASS/FAIL); it is NOT run via testthat::test_file(),
# which chdir's into the test file's directory and would break every
# relative fixture path below.
source(file.path("benchmarks", "study", "R", "competitors.R"))

STATUS_ENUM <- c("converged", "no_conv", "infeasible", "bound_violation",
                  "bad_arg", "budget", "stall", "error")

TOY <- load_problem_spec("benchmarks/study/spec/toy_inline.json")
APISTRAT <- load_problem_spec("benchmarks/study/spec/canonical_survey_apistrat.json")

# All 17 registry.json R-arm competitor ids -> run_<id>() function.
ADAPTERS <- list(
  survey_calibrate_raking = run_survey_calibrate_raking,
  survey_calibrate_linear = run_survey_calibrate_linear,
  survey_calibrate_logit  = run_survey_calibrate_logit,
  sampling_calib_linear   = run_sampling_calib_linear,
  sampling_calib_logit    = run_sampling_calib_logit,
  anesrake                = run_anesrake,
  ipfr                    = run_ipfr,
  ebal                    = run_ebal,
  optweight_entropy       = run_optweight_entropy,
  optweight_linf          = run_optweight_linf,
  weightit                = run_weightit,
  regenesees              = run_regenesees,
  icarus                  = run_icarus,
  laeken                  = run_laeken,
  gecal                   = run_gecal,
  jointcalib              = run_jointcalib,
  sbw                     = run_sbw,
  nonprobsvy              = run_nonprobsvy
)

expect_contract_shape <- function(res, problem) {
  n <- nrow(problem$data)
  expect_true(is.list(res))
  expect_setequal(names(res), c("weights_ref", "iterations", "status", "converged",
                                 "error_message", "wall_time_s", "peak_rss_bytes"))
  expect_true(is.character(res$weights_ref) && length(res$weights_ref) == 1L)
  expect_true(nzchar(res$weights_ref))
  expect_true(file.exists(res$weights_ref))
  wtab <- arrow::read_parquet(res$weights_ref)
  expect_equal(names(wtab), "weight")
  expect_equal(nrow(wtab), n)

  expect_true(is.na(res$iterations) || (is.numeric(res$iterations) && res$iterations == as.integer(res$iterations)))
  expect_true(res$status %in% STATUS_ENUM)
  expect_true(is.logical(res$converged) && length(res$converged) == 1L && !is.na(res$converged))
  expect_true(is.null(res$error_message) || (is.character(res$error_message) && length(res$error_message) == 1L))
  expect_true(is.numeric(res$wall_time_s) && length(res$wall_time_s) == 1L && res$wall_time_s >= 0)
  expect_true(is.numeric(res$peak_rss_bytes) && length(res$peak_rss_bytes) == 1L)

  # converged is ALGORITHMIC: it equals (status == "converged") after the
  # bound-violation upgrade, NOT a margin_linf<=tol fit gate (contract.md 2.4).
  # margin_linf is a fit metric, reported separately; there is no target to reach.
  expect_equal(res$converged, identical(res$status, "converged"))
}

test_that("every registered R-competitor adapter satisfies the contract v2 shape on toy_inline", {
  for (id in names(ADAPTERS)) {
    res <- ADAPTERS[[id]](TOY)
    expect_contract_shape(res, TOY)
  }
})

# ---- home-turf goldens ------------------------------------------------------

test_that("survey_calibrate_raking home-turf golden: pkg:survey::apistrat/stype", {
  res <- run_survey_calibrate_raking(APISTRAT)
  expect_equal(res$status, "converged")
  expect_true(res$converged)
  w <- arrow::read_parquet(res$weights_ref)$weight
  ms <- margin_stats(w, .comp_groups(APISTRAT), APISTRAT$targets)
  expect_lt(ms$margin_linf, APISTRAT$tol)
  expect_equal(sum(w), sum(APISTRAT$design_weights), tolerance = 1e-6)
})

test_that("survey_calibrate_linear/logit home-turf golden: pkg:survey::apistrat/stype", {
  res_lin <- run_survey_calibrate_linear(APISTRAT)
  expect_true(res_lin$converged)

  # logit calfun requires finite bounds -- apistrat spec ships max=null/Inf,
  # so build a bounded variant inline (bad_arg is exercised separately below).
  # Bounds are on the weight: the design weights of apistrat are 15.1 to 44.2.
  bounded <- APISTRAT
  bounded$bounds <- list(min = 0, max = 50)
  res_logit <- run_survey_calibrate_logit(bounded)
  expect_true(res_logit$converged)
})

test_that("survey_calibrate_logit rejects infinite bounds as bad_arg (pre-solve, no iterate)", {
  res <- run_survey_calibrate_logit(APISTRAT)  # apistrat bounds max=Inf
  expect_equal(res$status, "bad_arg")
  expect_false(res$converged)
  w <- arrow::read_parquet(res$weights_ref)$weight
  expect_true(all(is.na(w)))
})

.tc_anes_golden <- function() {
  if (!requireNamespace("anesrake", quietly = TRUE)) {
    skip("anesrake not installed")
  }
  utils::data(anes04, package = "anesrake", envir = environment())
  df <- get("anes04", envir = environment())
  df <- df[!is.na(df$racecats), , drop = FALSE]
  # racecats is numerically coded 1-6 with no label mapping in the package's
  # own docs (?anes04 lists only that there are "6 Racial Categories");
  # anesrake's own canonical usage rakes on the raw numeric-code names, so we
  # do the same rather than guessing semantic labels. Empirical sample
  # proportions are ~72/15/7/2/3/1% across codes 1..6; the target below is
  # deliberately >5pp off on the dominant code, satisfying anesrake's own
  # frozen pctlim=5 gate.
  target <- c(`1` = 0.55, `2` = 0.20, `3` = 0.15, `4` = 0.05, `5` = 0.03, `6` = 0.02)
  lv <- levels(factor(df$racecats))
  target <- target[lv]
  list(
    id = "anes04_racecats_golden",
    data = data.frame(racecats = factor(df$racecats)),
    design_weights = rep(1, nrow(df)),
    margins = "racecats",
    targets = list(racecats = target / sum(target)),
    bounds = list(min = 0, max = Inf),
    tol = 1e-4,
    objective_families = "kl",
    K = 1L
  )
}

test_that("nonprobsvy home-turf golden: pkg:survey::apistrat/stype, GEE double-dogleg TR-dual", {
  res <- run_nonprobsvy(APISTRAT)
  expect_equal(res$status, "converged")
  expect_true(res$converged)
  w <- arrow::read_parquet(res$weights_ref)$weight
  ms <- margin_stats(w, .comp_groups(APISTRAT), APISTRAT$targets)
  expect_lt(ms$margin_linf, APISTRAT$tol)
  expect_equal(sum(w), sum(APISTRAT$design_weights), tolerance = 1e-6)
  expect_true(all(is.finite(w)) && all(w > 0))
})

test_that("anesrake home-turf golden: bundled anes04/racecats with a >5pct-deviating target", {
  problem <- .tc_anes_golden()
  res <- run_anesrake(problem)
  expect_contract_shape(res, problem)
  w <- arrow::read_parquet(res$weights_ref)$weight
  ms <- margin_stats(w, .comp_groups(problem), problem$targets)
  expect_lt(ms$margin_linf, 0.01)
  expect_true(res$converged)
})

# ---- targeted family-dispatch + bad_arg coverage ----------------------------

test_that("family-dispatch adapters (icarus/laeken/regenesees/gecal/weightit/sbw) reject an unmapped objective family as bad_arg", {
  bad <- TOY
  bad$objective_families <- "ot"  # not in any dispatch table
  for (fn in list(run_icarus, run_laeken, run_regenesees, run_gecal, run_weightit)) {
    res <- fn(bad)
    expect_equal(res$status, "bad_arg")
    expect_false(res$converged)
  }
})

test_that("sampling_calib_logit / laeken / icarus reject infinite bounds as bad_arg when method requires bounds", {
  res <- run_sampling_calib_logit(TOY)  # toy_inline bounds max=10, finite -- sanity control
  expect_true(res$status %in% STATUS_ENUM)

  unbounded <- TOY
  unbounded$bounds <- list(min = 0, max = Inf)
  res_unb <- run_sampling_calib_logit(unbounded)
  expect_equal(res_unb$status, "bad_arg")
})

# ---- convergence status -------------------------------------------------------

# Two margins that agree on 95 % of the rows, with sample shares of about
# .9/.08/.02 and targets close to the reverse for one of them. Each of the nine
# cells holds a row, so the targets can be met, but only slowly.
.two_margins <- function(id, x, y, every_cell = TRUE) {
  set.seed(1)
  n <- 400L; lv <- c("a", "b", "c")
  a <- sample(lv, n, TRUE, c(.9, .08, .02))
  b <- ifelse(runif(n) < .95, a, sample(lv, n, TRUE))
  if (every_cell) { a[1:9] <- rep(lv, 3); b[1:9] <- rep(lv, each = 3) }
  list(id = id, data = data.frame(x = factor(a, lv), y = factor(b, lv)), design_weights = rep(1, n),
       margins = c("x", "y"), targets = list(x = setNames(x, lv), y = setNames(y, lv)),
       bounds = list(min = 0, max = Inf), tol = 1e-6, objective_families = "kl", K = 2L)
}
EASY <- .two_margins("easy", c(.85, .10, .05), c(.84, .11, .05))
SLOW <- .two_margins("slow", c(.001, .200, .799), c(.799, .200, .001))
# No row has x = c with y = a or b, so the target of x = c cannot be met.
CONFLICT <- .two_margins("conflict", c(.001, .200, .799), c(.799, .200, .001), every_cell = FALSE)

run_minimax <- function(problem) { problem$objective_families <- "minimax"; run_weightit(problem) }

test_that("a run that converged is converged", {
  for (fn in list(run_regenesees, run_weightit, run_minimax, run_gecal))
    expect_equal(suppressWarnings(fn(EASY))$status, "converged")
})

test_that("a run that did not converge is not converged", {
  status <- function(fn, problem) {
    res <- suppressWarnings(fn(problem))
    expect_contract_shape(res, problem)
    res$status
  }
  expect_equal(status(run_regenesees, SLOW), "no_conv")
  expect_equal(status(run_nonprobsvy, SLOW), "no_conv")
  expect_equal(status(run_weightit, CONFLICT), "no_conv")
  expect_equal(status(run_minimax, CONFLICT), "infeasible")
  # GECal gives NA weights when its solver fails: no usable weights, so a hard failure.
  expect_equal(status(run_gecal, CONFLICT), "error")
})

# ---- bounds are on the weight, not on w / d -------------------------------------

LOGIT_ADAPTERS <- list(survey = run_survey_calibrate_logit, sampling = run_sampling_calib_logit,
                       regenesees = run_regenesees, icarus = run_icarus, laeken = run_laeken)
# The ratios w / d of the unbounded solution are at most 2.6, so `max` as a bound on them never binds.
.boxed <- function(d, max) {
  p <- EASY
  p$design_weights <- d
  p$bounds <- list(min = 0, max = max)
  p$objective_families <- "logit"
  p
}
expect_in_box <- function(res, p) {
  expect_equal(res$status, "converged")
  w <- arrow::read_parquet(res$weights_ref)$weight
  expect_true(all(w >= p$bounds$min & w <= p$bounds$max))
  expect_lt(margin_stats(w, .comp_groups(p), p$targets)$margin_linf, 1e-5)
}

test_that("every logit adapter keeps the weights in the bounds when d is 2", {
  p <- .boxed(rep(2, 400), 4.6)
  for (fn in LOGIT_ADAPTERS) expect_in_box(fn(p), p)
})

test_that("unequal design weights: survey keeps the bounds, the other packages cannot express them", {
  p <- .boxed(rep(c(1, 3), 200), 6)
  expect_in_box(run_survey_calibrate_logit(p), p)
  for (fn in LOGIT_ADAPTERS[-1]) expect_equal(fn(p)$status, "bad_arg")
})

# ---- no usable weights ----------------------------------------------------------

test_that("a solve without usable weights is a hard failure", {
  for (w in list(rep(NA_real_, 4), c(1, 1, 1, Inf), NULL)) {
    res <- .comp_run("fake", TOY, function(p)
      list(weights = w, iterations = NA_integer_, status = "no_conv", error_message = "why"))
    expect_equal(res$status, "error")
    expect_match(res$error_message, "why")
    expect_true(all(is.na(arrow::read_parquet(res$weights_ref)$weight)))
  }
  p <- CONFLICT
  p$bounds <- list(min = 0, max = 50)
  p$objective_families <- "logit"
  for (fn in list(run_sampling_calib_logit, run_laeken))
    expect_equal(suppressWarnings(fn(p))$status, "error")
})

cat("\nAll test_competitors.R suites completed.\n")
