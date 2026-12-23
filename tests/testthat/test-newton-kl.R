# tests/testthat/test-newton-kl.R
library(leafblower)

# T1: K=3 small problem converges cleanly
test_that("T1: newton_kl K=3 status=0 max_error < 1e-6", {
  set.seed(11L); n <- 1000L
  df <- data.frame(
    a = factor(sample(c("x","y","z"), n, TRUE, prob=c(0.5,0.3,0.2))),
    b = factor(sample(c("M","F"),     n, TRUE, prob=c(0.55,0.45))),
    c = factor(sample(c("Y","O","S"), n, TRUE, prob=c(0.4,0.35,0.25)))
  )
  tgt <- list(
    a = c(x=0.4, y=0.35, z=0.25),
    b = c(M=0.50, F=0.50),
    c = c(Y=0.45, O=0.40, S=0.15)
  )
  r <- harvest(df, tgt, method="newton_kl",
               convergence=list(metric = "max_err", absolute=1e-7), max_iterations=50L,
               attach_weights=FALSE)
  res <- attr(r, "result")
  expect_equal(res$status, 0L,
    label=sprintf("newton_kl K=3: status=%d max_err=%.2e", res$status, res$max_error))
  expect_lt(res$max_error, 1e-6,
    label=sprintf("newton_kl K=3: max_err=%.2e", res$max_error))
  # WH-d: lm_mu_final must surface in R result via r_bridge SEXP-pack
  expect_true("lm_mu_final" %in% names(res),
    label="WH-d: lm_mu_final must surface in R result")
  expect_true(is.finite(res$lm_mu_final),
    label="WH-d: lm_mu_final must be finite on converging fixture")
})

# T2: K=9 stepstone, no weights within the cap meet the targets (GH1-F12)
test_that("T2: newton_kl K=9 stepstone: the best capped fit, status 5", {
  skip_if_not_installed("arrow")
  skip_if_not_installed("jsonlite")
  # Resolve path from either testthat cwd (tests/testthat/) or repo root.
  data_path <- if (file.exists("benchmarks/stepstone_bench_data.parquet"))
                 "benchmarks/stepstone_bench_data.parquet"
               else if (file.exists("../../benchmarks/stepstone_bench_data.parquet"))
                 "../../benchmarks/stepstone_bench_data.parquet"
               else NA_character_
  tgt_path  <- if (file.exists("benchmarks/stepstone_bench_targets.json"))
                 "benchmarks/stepstone_bench_targets.json"
               else if (file.exists("../../benchmarks/stepstone_bench_targets.json"))
                 "../../benchmarks/stepstone_bench_targets.json"
               else NA_character_
  skip_if(is.na(data_path) || is.na(tgt_path),
          "stepstone bench data not available")
  df  <- arrow::read_parquet(data_path)
  df$uuid <- NULL
  tgt <- lapply(jsonlite::fromJSON(tgt_path),
                function(t) { t <- unlist(t); t / sum(t) })
  for (nm in names(tgt)) df[[nm]] <- factor(df[[nm]])

  r_n <- suppressWarnings(
    harvest(df, tgt, method="newton_kl", max_weight=5, min_weight=0,
            max_iterations=50L, attach_weights=FALSE, verbose=0L))
  # A lower bound in the solver proves that no fit within the cap has a margin KL more than 1% lower.
  expect_identical(attr(r_n, "result")$status, 5L)
  expect_lte(max(r_n), 5)
  expect_lt(gh1_mkl_solver(as.numeric(r_n), df, tgt), 5e-5)
})

# T5: newton_kl produces KL-form weights (not chi2/greg). Catches gradient or
# dual implementation bugs where newton_kl secretly converges to greg's chi2 fit.
test_that("T5: newton_kl produces KL-form weights distinct from greg's chi2", {
  set.seed(77L); n <- 3000L
  df <- data.frame(
    a = factor(sample(letters[1:5], n, TRUE)),
    b = factor(sample(LETTERS[1:3], n, TRUE)),
    c = factor(sample(c("M","F"),   n, TRUE)),
    d = factor(sample(c("Y","O"),   n, TRUE)),
    e = factor(sample(c("x","y"),   n, TRUE))
  )
  tgt <- list(
    a = setNames(c(0.4, 0.25, 0.15, 0.12, 0.08), letters[1:5]),
    b = setNames(c(0.5, 0.3, 0.2),               LETTERS[1:3]),
    c = c(M=0.45, F=0.55),
    d = c(Y=0.45, O=0.55),
    e = c(x=0.5,  y=0.5)
  )
  w_n <- harvest(df, tgt, method="newton_kl", max_weight=3, min_weight=0,
                 max_iterations=50L, attach_weights=FALSE, verbose=0L)
  w_g <- suppressWarnings(
    harvest(df, tgt, method="greg", max_weight=3, min_weight=0,
            max_iterations=50L, attach_weights=FALSE, verbose=0L))

  # KL weights ≠ chi2 weights (catches "newton_kl secretly produces greg's solution")
  rel_diff <- max(abs(w_n - w_g)) / mean(w_n)
  expect_gt(rel_diff, 0.01,
    label=sprintf("newton_kl and greg weights must differ measurably (rel_diff=%.4f)", rel_diff))

  # KL form requires strictly positive weights (chi2 can produce ≤0)
  expect_true(all(w_n > 0),
    label=sprintf("newton_kl weights must be > 0 (KL exp form); min=%.2e", min(w_n)))
})

# CXX.3 (leafblower-5fm8.3): a stiff but solvable skewed problem converges with finite damping.
test_that("CXX.3: newton_kl converges on stiff skewed targets", {
  set.seed(2024L); n <- 1500L
  df <- data.frame(
    a = factor(sample(letters[1:6], n, TRUE)),
    b = factor(sample(LETTERS[1:4], n, TRUE)),
    c = factor(sample(c("M","F"),   n, TRUE))
  )
  # Heavily skewed but feasible targets stress the quadratic model.
  tgt <- list(
    a = setNames(c(0.45, 0.25, 0.15, 0.08, 0.05, 0.02), letters[1:6]),
    b = setNames(c(0.5, 0.3, 0.15, 0.05),                LETTERS[1:4]),
    c = c(M=0.6, F=0.4)
  )
  r <- harvest(df, tgt, method="newton_kl",
               convergence=list(metric = "max_err", absolute=1e-7), max_iterations=80L,
               attach_weights=FALSE, verbose=0L)
  res <- attr(r, "result")
  expect_equal(res$status, 0L,
    label=sprintf("CXX.3: status=%d max_err=%.2e", res$status, res$max_error))
  expect_lt(res$max_error, 1e-6)
  expect_true(is.finite(res$lm_mu_final),
    label="CXX.3: lm_mu_final must stay finite")
})

# GH1-F65 (leafblower-5gyp.67): newton_kl printed at verbose 0.
test_that("F65: newton_kl prints nothing at verbose 0", {
  df <- data.frame(a = factor(c("a", "b", "b", "b")))
  expect_length(capture.output(suppressWarnings(
    w <- harvest(df, list(a = c(a = .5, b = .5)), method = "newton_kl",
                 design_weights = c(1e-20, 1, 1, 1), min_weight = 0, max_weight = 5,
                 verbose = 0L))), 0L)
})
