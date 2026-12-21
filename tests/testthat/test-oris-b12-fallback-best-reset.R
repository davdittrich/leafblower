## CR-B12: apply_linear_fallback resets best (BestIterTracker): the pre-fallback
## snapshot is degenerate linear-space. Observable guard: after a forced
## linear->log fallback the returned solution stays valid (finite errors, sum(w)=n);
## a restored degenerate iterate would break these.

test_that("forced linear->log fallback returns a valid solution", {
  skip_if_not_installed("arrow")
  skip_if_not_installed("withr")
  pq  <- testthat::test_path("fixtures/stepstone_small.parquet")
  rds <- testthat::test_path("fixtures/stepstone_small_targets.rds")
  skip_if_not(file.exists(pq))
  skip_if_not(file.exists(rds))
  ss  <- arrow::read_parquet(pq)
  tgt <- readRDS(rds)
  for (nm in names(tgt)) ss[[nm]] <- factor(ss[[nm]])
  n <- nrow(ss)
  # Force linear on a high-compression problem: linear overflows → apply_linear_fallback
  # → log path. A short budget then drives a BUDGET exit.
  withr::with_envvar(c(LBW_ORIS_FORCE_PATH = "linear"), {
    r <- suppressWarnings(
      harvest(ss, tgt, method = "oris", accelerate = FALSE, max_iterations = 40L)
    )
  })
  res <- attr(r, "result")

  expect_true(is.finite(res$max_error),
              label = "post-fallback: finite max_error (no degenerate revert)")
  expect_true(is.finite(res$best_error),
              label = "post-fallback: finite best_error")
  expect_gte(res$best_error, 0, label = "post-fallback: best_error non-negative")
  expect_equal(sum(r$weights), n, tolerance = 1e-6,
               label = "post-fallback: sum(weights) == n")
  # A stale degenerate best-iterate would leave a grossly mis-calibrated result;
  # the constrained error stays modest instead.
  expect_lt(res$max_error, 0.5,
            label = "post-fallback: constrained error stays sane")
})
