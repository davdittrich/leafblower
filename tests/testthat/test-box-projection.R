# GH #1 F1: every output-bounds projection is the exact KL box projection
# w_i = clamp(g * v_i, lo_i, hi_i) with sum w = S (one shared kernel,
# kl_box_project in calib_dispatch.hpp). The earlier greedy water-fill pinned
# an upper and a lower violator in one pass and dropped the cell mass.

# Property oracle: mass and bounds asserted separately; free entries share one
# ratio g = w/v; at hi: hi/v <= g; at lo: lo/v >= g (v > 0).
expect_kl_box <- function(w, v, cell_mass, lo, hi, tol = 1e-9) {
  expect_equal(sum(w), cell_mass, tolerance = tol)
  expect_true(all(w >= lo * (1 - tol) & w <= hi * (1 + tol)))
  at_hi <- w >= hi * (1 - tol); at_lo <- w <= lo * (1 + tol)
  free  <- !at_hi & !at_lo
  g <- if (any(free)) w[free] / v[free] else NA_real_
  if (any(free)) expect_lt(diff(range(g)) / max(g), tol)
  if (any(free) && any(at_hi)) expect_true(all(hi / v[at_hi] <= max(g) * (1 + tol)))
  if (any(free) && any(at_lo)) expect_true(all(lo / v[at_lo] >= min(g) * (1 - tol)))
}

test_that("unit finalize: exact fill when one unit is above hi and one below lo", {
  # Targets equal the design shares, so the solver keeps its start and finalize
  # acts on v = d. Cell masses (2.865, 1.135) lie inside the cell bounds.
  df <- data.frame(x = factor(c("A", "A", "B", "B")))
  d  <- c(10, .1, 2, 2)
  tg <- list(x = c(A = 10.1 / 14.1, B = 4 / 14.1))
  exact <- c(2, 4 * 10.1 / 14.1 - 2, 4 * 2 / 14.1, 4 * 2 / 14.1)
  for (m in c("oris", "raking")) {
    res <- suppressWarnings(
      harvest(df, tg, method = m, design_weights = d,
              min_weight = .5, max_weight = 2, bounds_mode = "unit"))
    expect_equal(res$weights, exact, tolerance = 1e-10, label = m)
    expect_kl_box(res$weights[1:2], d[1:2], 4 * 10.1 / 14.1, .5, 2)
    expect_kl_box(res$weights[3:4], d[3:4], 4 * 4 / 14.1, .5, 2)
  }
})

test_that("raking: a feasible bounded 2-margin table reaches both margins", {
  # Found by script (random 2x2 tables, heavy-tailed d, targets from a feasible
  # w0): the old water_fill_cat left the margins off by .24 (status 5).
  df <- data.frame(a = factor(c("a2", "a1", "a1", "a2")),
                   b = factor(c("b2", "b2", "b1", "b1")))
  d  <- c(70.898406438952, 2.16578600205185, 24.6767355897757, 0.714592572406947)
  w0 <- c(1.00746138624195, 0.989282100032713, 1.00027687019543, 1.00297964352991)
  lo <- 0.72373038237; hi <- 1.51728572056
  w0 <- w0 / sum(w0) * 4
  ta <- tapply(w0, df$a, sum) / 4; tb <- tapply(w0, df$b, sum) / 4
  res <- suppressWarnings(
    harvest(df, list(a = ta, b = tb), method = "raking", design_weights = d,
            min_weight = lo, max_weight = hi, max_iterations = 3000L))
  w <- res$weights
  expect_equal(attr(res, "result")$status, 0L)
  expect_equal(as.numeric(tapply(w, df$a, sum) / sum(w)), as.numeric(ta), tolerance = 1e-8)
  expect_equal(as.numeric(tapply(w, df$b, sum) / sum(w)), as.numeric(tb), tolerance = 1e-8)
})

test_that("tiny unit next to a large one: finite exact fill, no overflow", {
  # Cell A: v = (2, 2e-320) after the solver (design (1, 1e-320), cell mass 2).
  # hi = 1.5 pins the large unit; the free unit then holds S - hi = .5. The plain
  # quotient excess / free_sum = .5 / 2e-320 overflows to Inf and gave (1.5, 1.5).
  df <- data.frame(x = factor(c("A", "A", "B", "B")))
  tg <- list(x = c(A = .5, B = .5))
  for (m in c("oris", "raking")) {
    res <- suppressWarnings(
      harvest(df, tg, method = m, design_weights = c(1, 1e-320, 1, 1),
              min_weight = 0, max_weight = 1.5, bounds_mode = "unit"))
    expect_true(all(is.finite(res$weights)), label = m)
    # oris raises the light row step by step and stops within its default tolerance.
    expect_equal(res$weights, c(1.5, .5, 1, 1), tolerance = if (m == "oris") 1e-6 else 1e-10, label = m)
  }
})

test_that("oris exit: exact box projection keeps every cell mass within its cap", {
  # 600 units, two margins, 9 cells, max_weight = 2. The iterate leaves some
  # cell masses above U_cell = 2 * n_cell. The old exit (clamp, 3 clamped rescales,
  # one unclamped final scale) pushed a cell up to 21.6% over U_cell; the exact
  # projection onto sum X = n within [0, U_cell] keeps every mass <= U_cell.
  set.seed(1); n <- 600L
  df <- data.frame(a = sample(letters[1:3], n, TRUE, prob = c(.6, .3, .1)),
                   b = sample(letters[1:3], n, TRUE, prob = c(.2, .3, .5)))
  tg <- list(a = c(a = .3, b = .3, c = .4), b = c(a = .5, b = .3, c = .2))
  res <- suppressWarnings(
    harvest(df, tg, method = "oris", max_weight = 2, min_weight = 0,
            max_iterations = 300L, attach_weights = FALSE))
  w <- as.numeric(res); cell <- interaction(df$a, df$b, drop = TRUE)
  mass <- tapply(w, cell, sum); ncell <- tapply(w, cell, length)
  expect_lte(max(mass / (2 * ncell)), 1 + 1e-10)
  expect_equal(sum(w), n, tolerance = 1e-10)
})

test_that("a mass at the smallest double stays inside its bounds", {
  sym <- getNativeSymbolInfo("C_kl_box_project_probe", getLoadedDLLs()[["leafblower"]])
  expect_identical(as.numeric(.Call(sym, c(1, 2^-1074), c(0, 0), c(1, 0), .25)), c(.25, 0))
  expect_identical(as.numeric(.Call(sym, c(1, 2^-1074), c(0, 0), c(1, 1), .25)), c(.25, 2^-1074))
})

test_that("the multiplier is the valid one nearest to 1 when every entry lands on a bound (GH1-F122)", {
  # Every multiplier from 3 / 6 to 3 / 4 gives these weights.
  sym <- getNativeSymbolInfo("C_kl_box_project_probe", getLoadedDLLs()[["leafblower"]])
  w <- .Call(sym, c(16, 4, 17, 6), c(3, 3, 3, 0), c(5, 5, 5, 3), 16)
  expect_equal(as.numeric(w), c(5, 3, 5, 3))
  expect_equal(attr(w, "mult"), .75)
})
