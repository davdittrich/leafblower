# GH1-F32 (leafblower-5gyp.34): a cell whose rows all have design weight 0 has zero
# reachable capacity in cell mode too (cell_box), and preentry check 3b is strict.

.f32_methods <- c("raking", "greenkhorn", "sinkhorn", "chebyshev", "logit", "newton_kl",
                  "greg", "oris")

# Z1: 2x2, one row per cell, the row of cell (y, q) has design weight 0.
.z1 <- function() {
  list(df = data.frame(a = factor(c("x", "x", "y", "y")), b = factor(c("p", "q", "p", "q"))),
       tg = list(a = c(x = .5, y = .5), b = c(p = .5, q = .5)),
       d = c(1, 1, 1, 0))
}

.z1_run <- function(m, mode, lo, hi = 1.2) {
  f <- .z1()
  suppressWarnings(harvest(f$df, f$tg, method = m, bounds_mode = mode, design_weights = f$d,
                           max_weight = hi, min_weight = lo, attach_weights = FALSE))
}

test_that("Z1 stops at entry with the capacity error, both modes, every method", {
  for (mode in c("cell", "unit")) for (m in .f32_methods)
    expect_error(.z1_run(m, mode, 0), "sum to n=4, but max_weight=.* allows a sum of at most 3\\.6$", label = paste(m, mode))
})

test_that("zero-support cell with min_weight above 0 stops at check 3b, both modes", {
  for (mode in c("cell", "unit")) for (m in .f32_methods)
    expect_error(.z1_run(m, mode, 0.2), "min_weight=0.2 is above 0, but rows with the design weight 0", label = paste(m, mode))
})

test_that("check 3b is strict: min_weight 1e-12 on a zero-support cell is infeasible", {
  for (mode in c("cell", "unit")) for (m in .f32_methods)
    expect_error(.z1_run(m, mode, 1e-12, hi = 2), "min_weight=1e-12 is above 0, but rows with the design weight 0",
                 label = paste(m, mode))
})

test_that("zero-support cell with enough capacity elsewhere stays solvable (cell mode)", {
  df <- data.frame(a = factor(c("x", "x", "y", "y", "z")), b = factor(c("p", "q", "p", "q", "p")))
  tg <- list(a = c(x = .5, y = .5, z = 0), b = c(p = .6, q = .4))
  d <- c(1, 1, 1, 1, 0)
  for (m in .f32_methods) {
    w <- suppressWarnings(harvest(df, tg, method = m, bounds_mode = "cell", design_weights = d,
                                  max_weight = 2, min_weight = 0, attach_weights = FALSE))
    expect_identical(attr(w, "result")$status, 0L, label = m)
    expect_equal(sum(w), 5, tolerance = 1e-6, label = m)
    expect_equal(as.numeric(w)[5], 0, label = m)
    expect_lte(max(w), 2 + 1e-9, label = m)
  }
})
