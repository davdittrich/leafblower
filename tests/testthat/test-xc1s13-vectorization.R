# ──────────────────────────────────────────────────────────────────────────────
# xc1s.13(f)/(g): permanent invariants for the single-pass rewrites of
# weighted_pct (rowsum), diagnose_weights, and get_current_miss. Guards the
# NA/empty-level/NA-bin edge cases that byte-identity depends on.
# ──────────────────────────────────────────────────────────────────────────────

test_that("weighted_pct: empty level→0, NA excluded, in-vocab sums to 1 (xc1s.13f)", {
  x <- factor(c("a", "a", "b", NA, "a"), levels = c("a", "b", "z"))  # 'z' empty, one NA
  w <- c(1, 2, 3, 4, 5)
  p <- weighted_pct(x, w)
  expect_named(p, c("a", "b", "z"))
  expect_equal(unname(p[["z"]]), 0)          # empty level → 0
  # non-NA weight total = 1+2+3+5 = 11; a = 1+2+5 = 8; b = 3
  expect_equal(unname(p[["a"]]), 8 / 11)
  expect_equal(unname(p[["b"]]), 3 / 11)
  expect_equal(sum(p), 1)                    # NA row excluded from denominator
})

test_that("weighted_pct: zero total weight → all-zero (xc1s.13f)", {
  x <- factor(c("a", "b"), levels = c("a", "b"))
  expect_equal(unname(weighted_pct(x, c(0, 0))), c(0, 0))
})

test_that("diagnose_weights: empty target level → 0 proportion (xc1s.13g)", {
  df <- data.frame(b = factor(c("m", "n", "m"), levels = c("m", "n", "q")), stringsAsFactors = FALSE)
  tg <- list(b = c(m = .5, n = .3, q = .2))          # 'q' never observed
  d  <- diagnose_weights(df, tg, runif(3))
  qr <- d[d$variable == "b" & d$level == "q", ]
  expect_equal(qr$prop_original, 0)
  expect_equal(qr$prop_weighted, 0)
})

test_that("get_current_miss: weighted max miss, a level \"NA\" is an ordinary level (xc1s.13g)", {
  df <- data.frame(a = c("x", "x", NA, "NA", "y"), stringsAsFactors = FALSE)
  # Shares of the four rows with a value: x = 1/2, y = 1/4, "NA" = 1/4.
  expect_equal(get_current_miss(df, list(a = c(x = .5, y = .25, "NA" = .25)), rep(1, 5)), c(a = 0))
  expect_equal(get_current_miss(df, list(a = c(x = .9, y = .05, "NA" = .05)), rep(1, 5)), c(a = .4))
})
