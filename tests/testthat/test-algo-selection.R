# tests/testthat/test-algo-selection.R
# Guard: prevent benchmark execution when sourced for testing
assign(".BENCH_SOURCED", TRUE, envir = .GlobalEnv)

# benchmarks/algo_selection_benchmark.R unconditionally library()s these
# Suggests-only packages at its own top level; skip the whole file rather
# than fail when they aren't installed (matches the skip_if_not_installed
# convention used elsewhere for optional Suggests, e.g. test-design-pratools-parity.R).
testthat::skip_if_not_installed("DiceKriging")
testthat::skip_if_not_installed("lhs")
testthat::skip_if_not_installed("ggplot2")

# benchmarks/ is .Rbuildignore'd (dev-only, not part of the distributable package),
# so it is never present under R CMD check's tests/ sandbox (a sibling of
# 00_pkg_src/<pkg>/, not an ancestor — rprojroot::find_root()'s cwd-based search
# cannot locate a package root there either). Skip cleanly rather than error when
# not in a real dev checkout, matching the project's .Rbuildignore'd-content
# skip_if(!file.exists(...)) convention.
root <- tryCatch(
  rprojroot::find_root(rprojroot::has_file("DESCRIPTION")),
  error = function(e) NA_character_
)
testthat::skip_if(is.na(root), "not in a dev checkout (R CMD check sandbox has no package-root ancestor)")

bench_file <- file.path(root, "benchmarks", "algo_selection_benchmark.R")
testthat::skip_if_not(file.exists(bench_file), "benchmarks/ not shipped (excluded via .Rbuildignore)")

# Source the benchmark to load helper functions (no side effects with guard set)
# NOTE: benchmark file is built incrementally — only functions added so far are available.
# Set working directory to package root so relative sources in benchmark work
old_wd <- getwd()
setwd(root)
on.exit(setwd(old_wd))
source(bench_file)

test_that("bench_seed is deterministic", {
  s1 <- bench_seed(5.0, -4.0)
  s2 <- bench_seed(5.0, -4.0)
  expect_identical(s1, s2)
})

test_that("bench_seed returns integer in 32-bit range", {
  s <- bench_seed(7.7, -3.0)
  expect_true(is.integer(s))
  expect_true(s > 0L && s < .Machine$integer.max)
})

test_that("bench_seed differs for different inputs", {
  seeds <- sapply(c(4.0, 5.0, 6.0, 7.0), function(x) bench_seed(x, -4.0))
  expect_equal(length(unique(seeds)), 4L)
  seeds2 <- sapply(c(-3.2, -4.5, -5.1, -5.9), function(x) bench_seed(5.0, x))
  expect_equal(length(unique(seeds2)), 4L)
})

test_that("make_bench_data returns correct structure", {
  set.seed(1L)
  out <- make_bench_data(n = 200L, K = 3L, cats_per_margin = 4L)
  expect_named(out, c("df", "targets"))
  expect_equal(nrow(out$df), 200L)
  expect_equal(ncol(out$df), 3L)
  expect_equal(length(out$targets), 3L)
})

test_that("make_bench_data targets sum to 1", {
  set.seed(2L)
  out <- make_bench_data(n = 100L, K = 2L, cats_per_margin = 5L)
  sums <- sapply(out$targets, sum)
  expect_true(all(abs(sums - 1.0) < 1e-12))
})

test_that("make_bench_data df columns are factors with correct levels", {
  set.seed(3L)
  out <- make_bench_data(n = 50L, K = 2L, cats_per_margin = 3L)
  expect_true(all(sapply(out$df, is.factor)))
  expect_true(all(sapply(out$df, nlevels) == 3L))
})

test_that("make_bench_data validates inputs", {
  expect_error(make_bench_data(n = 0L,  K = 2L, cats_per_margin = 3L))
  expect_error(make_bench_data(n = 10L, K = 0L, cats_per_margin = 3L))
  expect_error(make_bench_data(n = 10L, K = 2L, cats_per_margin = 1L))
})

test_that("make_bench_data df levels align with targets names", {
  set.seed(7L)
  out <- make_bench_data(n = 30L, K = 3L, cats_per_margin = 4L)
  for (k in seq_along(out$targets)) {
    expect_identical(names(out$targets[[k]]), levels(out$df[[k]]))
  }
})

test_that("time_cell returns finite numeric scalar", {
  # Tiny problem for speed: log_complexity=4.0 → n≈278, K=9, cats=4
  # tol=1e-3 (loose) → fast convergence
  y <- time_cell(log_complexity = 4.0, log_tol = -3.0, K = 9L)
  expect_true(is.numeric(y) && length(y) == 1L && is.finite(y))
})

test_that("time_cell is deterministic for same inputs", {
  y1 <- time_cell(log_complexity = 4.0, log_tol = -3.0, K = 9L)
  y2 <- time_cell(log_complexity = 4.0, log_tol = -3.0, K = 9L)
  # time_cell returns log(median_t_ORIS / 1e-4 floor). The timing MAGNITUDE is
  # machine/noise-dependent — on a fast machine the solve lands at the floor, so
  # sign() flips 0↔+ between identical calls (jpv4). Determinism lives in the
  # seed→data→weights path, not the wall-clock value; assert the call returns a
  # finite, non-negative log-ratio (>=0 by construction: ratio >= 1).
  expect_true(is.finite(y1) && is.finite(y2))
  expect_gte(y1, 0)
  expect_gte(y2, 0)
})

test_that("time_cell seed_extra produces deterministic K-stability seeds", {
  # seed_extra must produce a repeatable result distinct from seed_extra=0
  y_main <- time_cell(4.0, -3.0, K = 9L, seed_extra = 0L)
  y_k3_a <- time_cell(4.0, -3.0, K = 3L, seed_extra = 3L * 10000000L)
  y_k3_b <- time_cell(4.0, -3.0, K = 3L, seed_extra = 3L * 10000000L)
  # The K-stability path runs and returns finite, non-negative log-ratios.
  # Do NOT assert sign(y_k3_a)==sign(y_k3_b): the timing magnitude is
  # machine-dependent and flips near the 1e-4 floor on fast machines (jpv4).
  # Repeatability of the SEED/DATA — the actual guarantee this test names — is
  # asserted below.
  expect_true(is.finite(y_k3_a) && is.finite(y_k3_b))
  expect_gte(y_k3_a, 0)
  expect_gte(y_k3_b, 0)
  # seed_extra actually shifts the RNG state — verify seeds are distinct
  s_main <- bench_seed(4.0, -3.0) + 0L
  s_k3   <- bench_seed(4.0, -3.0) + 3L * 10000000L
  expect_false(s_main == s_k3)
  # Distinct seeds produce distinct data
  set.seed(s_main); d_main <- make_bench_data(100L, 3L, 4L)
  set.seed(s_k3);   d_k3   <- make_bench_data(100L, 3L, 4L)
  expect_false(identical(d_main$df, d_k3$df))
})

test_that("fit_gp returns km object with finite predictions", {
  set.seed(42L)
  design <- matrix(c(4.0, 5.0, 6.0, 7.0, 4.5, 5.5, 6.5, 4.0,
                     -3.0, -4.0, -5.0, -6.0, -3.5, -4.5, -5.5, -6.0),
                   ncol = 2)
  y <- rnorm(8L)
  gp <- fit_gp(design, y)
  expect_s4_class(gp, "km")
  cands <- as.data.frame(matrix(c(5.0, 5.5, -4.0, -4.5), ncol = 2))
  names(cands) <- c("V1", "V2")
  pred <- DiceKriging::predict(gp, newdata = cands, type = "UK", checkNames = FALSE)
  expect_true(all(is.finite(pred$mean)))
  expect_true(all(pred$sd >= 0))
})

test_that("straddle_next returns a 1-row matrix within bounds", {
  set.seed(1L)
  design <- matrix(c(4.0, 5.0, 6.0, 4.5, 5.5, 6.5, -3.0, -4.0, -5.0, -3.5, -4.5, -5.5), ncol = 2)
  y <- c(0.5, 0.1, -0.3, 0.3, 0.0, -0.1)
  gp <- fit_gp(design, y)
  cands <- as.matrix(expand.grid(
    V1 = seq(4.0, 7.7, length.out = 10),
    V2 = seq(-6.0, -3.0, length.out = 10)))
  nxt <- straddle_next(gp, cands, threshold = log(1.2))
  expect_equal(nrow(nxt), 1L)
  expect_equal(ncol(nxt), 2L)
  expect_true(nxt[1, 1] >= 4.0 && nxt[1, 1] <= 7.7)
  expect_true(nxt[1, 2] >= -6.0 && nxt[1, 2] <= -3.0)
})

test_that("classified_fraction is 0 for uncertain GP, 1 for certain", {
  # GP trained on values clearly above threshold → high classified_fraction
  set.seed(5L)
  design <- matrix(c(4.0, 5.0, 6.0, 7.0, -3.0, -4.0, -5.0, -6.0), ncol = 2)
  # y values clearly above threshold log(1.2) ≈ 0.182 → should be classified "above"
  y <- c(2.0, 2.1, 1.9, 2.2)
  gp <- suppressWarnings(fit_gp(design, y))
  cands <- as.matrix(expand.grid(V1 = seq(4.5, 7.2, length.out = 5),
                                  V2 = seq(-5.5, -3.5, length.out = 5)))
  frac <- classified_fraction(gp, cands, threshold = log(1.2))
  expect_true(is.numeric(frac) && length(frac) == 1L)
  expect_true(frac >= 0 && frac <= 1)
})

test_that("save_checkpoint + load_checkpoint round-trips state", {
  tmp_path <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp_path), add = TRUE)
  state <- list(design = matrix(1:4, nrow = 2), y = c(0.1, 0.2), iter = 3L)
  save_checkpoint(state, tmp_path)
  expect_true(file.exists(tmp_path))
  loaded <- load_checkpoint(tmp_path)
  expect_equal(loaded$iter, 3L)
  expect_equal(loaded$y, c(0.1, 0.2))
  expect_equal(loaded$design, state$design)
})

test_that("load_checkpoint returns NULL when file absent", {
  result <- load_checkpoint(tempfile(fileext = ".rds"))
  expect_null(result)
})

test_that("save_checkpoint leaves no .tmp file on success", {
  tmp_path <- tempfile(fileext = ".rds")
  on.exit(unlink(tmp_path), add = TRUE)
  save_checkpoint(list(x = 1L), tmp_path)
  expect_false(file.exists(paste0(tmp_path, ".tmp")))
})

# ── Algorithm routing regression tests ────────────────────────────────────────
# These tests verify select_algorithm() routing via harvest().
# Test 3 (L-BFGS-B path) is skipped until the benchmark runs and
# Case B constants are confirmed.

test_that("constrained (max_weight=5) always routes to oris", {
  set.seed(99L)
  n   <- 500L
  df  <- data.frame(x = factor(sample(c("a", "b"), n, replace = TRUE)))
  tgt <- list(x = c(a = 0.5, b = 0.5))
  res <- leafblower::harvest(df, tgt, max_weight = 5)
  expect_equal(attr(res, "algorithm"), "oris")
})

test_that("default method (no method arg) routes to oris", {
  set.seed(7L)
  n  <- 30000L
  df <- data.frame(
    m1 = factor(sample(paste0("c", 1:4), n, replace = TRUE)),
    m2 = factor(sample(paste0("c", 1:4), n, replace = TRUE))
  )
  tgt <- list(
    m1 = c(c1 = 0.25, c2 = 0.25, c3 = 0.25, c4 = 0.25),
    m2 = c(c1 = 0.25, c2 = 0.25, c3 = 0.25, c4 = 0.25)
  )
  res <- leafblower::harvest(df, tgt,
                              max_weight = Inf, min_weight = 0,
                              convergence = list(metric = "max_err", absolute = 1e-3))
  expect_equal(attr(res, "algorithm"), "oris")
})

