# Under testthat 3e, expect_warning() only muffles the ONE warning matching
# its regexp; any other warning from the same call (here harvest()'s
# incidental sparse-category diagnostic) propagates -- edition 2 used to
# swallow all of them (D-11, phase 01-04). Muffle ONLY that named incidental
# pattern rather than every warning, so edition 3's stricter unmatched-warning
# signal still catches an unrelated regression in these calls.
.muffle_sparse_category_diag <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("sparse categories detected", conditionMessage(w), fixed = TRUE))
      invokeRestart("muffleWarning")
  })
}

test_that("auto_collapse handles rare categories without crashing (eb79.17)", {
  df <- data.frame(x = factor(c(rep("a", 100), rep("b", 95), rep("z", 5))))
  res <- harvest(df, list(x = c(a = .45, b = .45, z = .10)),
                 auto_collapse = TRUE, max_weight = 5)

  expect_equal(attr(res, "result")$status, 0L)   # 0 = RK_OK
  expect_true(all(is.finite(res$weights)))
  expect_equal(sum(res$weights), nrow(df), tolerance = 1e-6)
})

test_that("auto_collapse moves rare mass into __other__ correctly (eb79.17)", {
  df <- data.frame(x = factor(c(rep("a", 100), rep("b", 95), rep("z", 5))))
  res <- harvest(df, list(x = c(a = .45, b = .45, z = .10)),
                 auto_collapse = TRUE, max_weight = 5)

  margins <- tapply(res$weights, df$x, sum) / nrow(df)
  other_share <- margins[["z"]]
  ab_share <- margins[["a"]] + margins[["b"]]

  expect_equal(other_share, .10, tolerance = 1e-2)
  expect_equal(ab_share + other_share, 1, tolerance = 1e-6)
})

test_that("auto_collapse is a no-op and silent when there are no rare/OOV values (eb79.17)", {
  df <- data.frame(x = factor(c(rep("a", 50), rep("b", 50))))
  expect_no_warning(
    res <- harvest(df, list(x = c(a = .5, b = .5)),
                   auto_collapse = TRUE, max_weight = 5)
  )
  expect_equal(attr(res, "result")$status, 0L)   # 0 = RK_OK
})

test_that("collapse_vars alone triggers collapse without auto_collapse (dtkn.2)", {
  # CR-F2: explicit collapse_vars must take effect even though auto_collapse defaults FALSE.
  df <- data.frame(x = factor(c(rep("a", 100), rep("b", 90), rep("y", 5), rep("z", 5))))
  res <- .muffle_sparse_category_diag(
    harvest(df, list(x = c(a = .45, b = .45, y = .08, z = .02)), collapse_vars = "x", max_weight = 5))
  expect_identical(res$x, df$x)
  expect_equal(sum(res$weights[191:200]) / 200, .10, tolerance = 1e-6)
  expect_length(unique(res$weights[191:200]), 1L)  # y and z are one category: one common factor
})

test_that("collapse_vars naming no target margin warns loudly (dtkn.2)", {
  df <- data.frame(x = factor(c(rep("a", 100), rep("b", 95), rep("z", 5))))
  .muffle_sparse_category_diag(expect_warning(
    harvest(df, list(x = c(a = .45, b = .45, z = .10)),
            collapse_vars = "typo_var", max_weight = 5),
    "no target margin named"
  ))
})

test_that("the diagnostics accept the data that harvest(auto_collapse = TRUE) returns", {
  df  <- data.frame(g = c(rep("a", 100), rep("b", 95), rep("c", 6)))
  tgt <- list(g = c(a = .5, b = .4, c = .1))
  res <- .muffle_sparse_category_diag(harvest(df, tgt, auto_collapse = TRUE))
  expect_identical(res$g, df$g)
  expect_identical(diagnose_weights(res, tgt, res$weights)$level, c("a", "b", "c"))
  expect_equal(get_current_miss(res, tgt, res$weights), c(g = 0), tolerance = 1e-6)
})

test_that("the sparseness table lists a level below the target share or the row count", {
  # v is at both limits, y is below the share .01, z is below 30 rows.
  d <- data.frame(a = factor(rep(c("v", "w", "y", "z"), c(30, 500, 441, 29))))
  r <- .muffle_sparse_category_diag(
    harvest(d, list(a = c(v = .01, w = .6, y = .0099, z = .3801)), max_weight = 50, attach_weights = FALSE))
  expect_identical(attr(r, "result")$diagnostics$sparseness$sparse_categories,
                   list(a = list(list(level = "y", T_kj = .0099, n_kj = 441L),
                                 list(level = "z", T_kj = .3801, n_kj = 29L))))
})

test_that("the sparseness table leaves out missing rows, and an infeasible run still gives its warning", {
  d <- data.frame(a = rep(c("x", "y", NA), c(100, 20, 15)))
  r <- .muffle_sparse_category_diag(harvest(d, list(a = c(x = .5, y = .5)), attach_weights = FALSE))
  expect_identical(attr(r, "result")$diagnostics$sparseness$sparse_categories,
                   list(a = list(list(level = "y", T_kj = .5, n_kj = 20L))))
  expect_warning(expect_error(harvest(d, list(a = c(x = .5, y = .4, z = .1))), class = "leafblower_infeasible"),
                 "2 sparse categories detected")
})
