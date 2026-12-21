## Test 1 — forced log path ----------------------------

test_that("oris runs on the forced log path (LBW_ORIS_FORCE_PATH=log)", {
  skip_if_not_installed("withr")
  set.seed(2026L)
  n <- 20000L
  df  <- data.frame(
    a = factor(sample(4L, n, replace = TRUE)),
    b = factor(sample(5L, n, replace = TRUE))
  )
  tgt <- list(
    a = setNames(rep(0.25, 4L), as.character(1:4)),
    b = setNames(rep(0.2,  5L), as.character(1:5))
  )
  withr::with_envvar(c(LBW_ORIS_FORCE_PATH = "log"), {
    r <- suppressWarnings(
      harvest(df, tgt, method = "oris",
              max_iterations = 200L, accelerate = FALSE)
    )
  })
  res <- attr(r, "result")
  expect_true(is.finite(res$max_error),
              label = "log path: finite max_error")
  expect_equal(sum(r$weights), n, tolerance = 1e-6,
               label = "log path: sum(weights) == n")
})

## Test 2 — Log-path validity (stepstone_small) ---------------------

test_that("oris log path produces valid weights on stepstone_small", {
  skip_if_not_installed("arrow")
  skip_if_not_installed("withr")
  pq  <- testthat::test_path("fixtures/stepstone_small.parquet")
  rds <- testthat::test_path("fixtures/stepstone_small_targets.rds")
  skip_if_not(file.exists(pq))
  skip_if_not(file.exists(rds))
  ss  <- arrow::read_parquet(pq)
  tgt <- readRDS(rds)
  for (nm in names(tgt)) ss[[nm]] <- factor(ss[[nm]])
  withr::with_envvar(c(LBW_ORIS_FORCE_PATH = "log"), {
    r <- suppressWarnings(
      harvest(ss, tgt, method = "oris",
              max_iterations = 100L, accelerate = FALSE)
    )
  })
  res <- attr(r, "result")
  expect_true(is.finite(res$max_error),
              label = "stepstone log path: finite max_error")
  expect_equal(sum(r$weights), nrow(ss), tolerance = 1e-6,
               label = "stepstone log path: sum == n")
  expect_true(res$status %in% c(0L, 1L, 4L, 5L),
              label = sprintf("valid status %d", res$status))
})

## Test 3 — Linear-to-log fallback ------------------

test_that("oris linear-to-log fallback stays valid", {
  skip_if_not_installed("arrow")
  skip_if_not_installed("withr")
  pq  <- testthat::test_path("fixtures/stepstone_small.parquet")
  rds <- testthat::test_path("fixtures/stepstone_small_targets.rds")
  skip_if_not(file.exists(pq))
  skip_if_not(file.exists(rds))
  ss  <- arrow::read_parquet(pq)
  tgt <- readRDS(rds)
  for (nm in names(tgt)) ss[[nm]] <- factor(ss[[nm]])
  # Force linear on a high-compression problem: will overflow → fallback to log
  withr::with_envvar(c(LBW_ORIS_FORCE_PATH = "linear"), {
    r <- suppressWarnings(
      harvest(ss, tgt, method = "oris",
              max_iterations = 30L, accelerate = FALSE)
    )
  })
  res <- attr(r, "result")
  expect_true(is.finite(res$max_error),
              label = "fallback: finite max_error")
  expect_equal(sum(r$weights), nrow(ss), tolerance = 1e-6,
               label = "fallback: sum(weights) == n")
})
