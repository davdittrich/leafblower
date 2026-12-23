# GH1-F59, F28, F44 (leafblower-5gyp.61, .30, .46): deff_H equals its exact rational value
# within 1e-12 * deff_K. python/leafblower/test_design_effect_exact.py computes the constants
# with fractions.Fraction.

TINY <- 2^-1074
HALF <- 2^1023
BIG  <- .Machine$double.xmax

# codes: 0-based level per row and margin.
deff_h <- function(w, y, codes, levels = apply(codes, 2, max) + 1) {
  codes <- as.matrix(codes)
  data <- as.data.frame(lapply(seq_len(ncol(codes)), function(k) as.character(codes[, k])))
  names(data) <- paste0("m", seq_len(ncol(codes)))
  target <- lapply(levels, function(l) setNames(rep(1 / l, l), seq_len(l) - 1))
  names(target) <- names(data)
  design_effect(w, y, data, target)
}
expect_deff_h <- function(w, y, codes, exact, levels = apply(as.matrix(codes), 2, max) + 1) {
  expect_lte(abs(deff_h(w, y, as.matrix(codes), levels) - exact), 1e-12 * design_effect(w))
}
rows300 <- function() {
  set.seed(3)
  list(w = runif(300, .5, 2), y = round(rnorm(300) * 2^20) / 2^20,
       codes = cbind(sample(0:2, 300, TRUE), sample(0:3, 300, TRUE)))
}

test_that("deff_H is exact for outcomes and weights near the double range limits", {
  pairs <- c(0, 0, 1, 1)
  expect_deff_h(c(1, 4, 1, 4), rep(2^1022, 4), pairs, 1.36)
  expect_deff_h(rep(1, 4), c(1, -1, 3, 0) * 2^664, pairs, 26 / 35)
  expect_deff_h(c(TINY, HALF, HALF), c(-HALF, HALF, HALF), c(0, 0, 1), 1.5)
  expect_deff_h(c(1.5, 1.5, TINY), c(2^1000, 2^1000, 0), c(0, 1, 1), 1.5)
  expect_deff_h(c(1, 2, 3, 1), c(1, 3, 9, 0) * TINY, pairs, 0.8017277707543194)
  expect_deff_h(c(1, 1, 1, 1, 1e-9, 1e-9), c(0, 1, 2, 3, 1e6, 1.1e6), c(0, 0, 0, 0, 1, 1),
                0.00677202828722974)
  expect_deff_h(c(TINY, 3 * TINY, 1.7, 1.7), c(1, 5, 0, 0), c(1, 1, 0, 0), 6 / 19)
  expect_deff_h(c(2^-55, BIG, BIG), c(BIG, 1, 2), c(0, 0, 1), 1.5)
  expect_deff_h(c(TINY, HALF, HALF), c(-HALF, HALF, HALF), cbind(c(0, 0, 1), c(0, 0, 1)), 1.5)
})

test_that("a light cell that the margins fit exactly leaves deff_H = 0", {
  for (e in c(-51, -60, -200))
    expect_deff_h(c(2, 1, 2^e), c(0, 0, 2^25), cbind(c(0, 1, 1), c(0, 1, 0)), 0)
})

test_that("many small terms are not lost beside large ones", {
  y <- c(0, 1, -1, rep(c(2^-27, -2^-27), 2^17), 1, -1)
  codes <- c(rep(0, 2^18 + 3), 1, 2)
  expect_deff_h(rep(1, length(y)), y, codes, 0.500000000001819)
  expect_deff_h(rep(1, length(y)), y, cbind(codes, codes), 0.500000000001819)
})

test_that("the sum of the weights keeps the light rows", {
  n <- 2^18  # each light row is below the rounding of its lane; together they move the result by 2^-38
  expect_equal(design_effect(c(rep(1, 8), rep(2^-54, n))), (n + 8) / 8 * (1 - 2^-38), tolerance = 1e-14)
})

test_that("light rows in nested margins are fitted without shrinkage", {
  i <- 0:7; y <- c(0, 1, 2, 3, 1, 2, 3, 5)
  expect_deff_h(c(rep(1, 8), 1e-8), c(y, 1e5), cbind(c(i %% 2, 0), c(i %% 2, 1)), 0.13235775394523747)
  expect_deff_h(c(rep(1, 8), 1e-17), c(y, 1e9), cbind(c(i %% 2, 0), c(rep(1, 8), 0)), 0.5755813962590589)
})

test_that("a light direction behind a dependent heavy cell is found", {
  expect_deff_h(c(1, 2, 3, 4, 2^-130, 2^-130, 2^-131), c(1, 0, 2, 5, 2^65, 2^66, -2^65),
                cbind(c(0, 0, 1, 1, 2, 2, 2), c(0, 1, 0, 1, 0, 1, 0)), 0.4918421052631579)
  expect_deff_h(c(HALF, HALF, 3 * TINY, 5 * TINY, TINY, 2 * TINY, 7 * TINY),
                c(0, 0, 2^1022, -2^1021, 2^1020, 1.7 * 2^1021, -2^1022),
                cbind(c(0, 0, 1, 1, 2, 2, 1), c(0, 0, 1, 2, 1, 2, 1)), 2.379210486206371)
})

test_that("margins have no category limit", {
  i <- 0:4199
  expect_deff_h(rep(1, 4200), i^2 %% 11, i %% 2100, 0.3124498071691999)
  i <- 0:1299
  expect_deff_h(1 + i %% 3, i^2 %% 11, cbind((i %/% 2) %% 600, ((i + 1) %/% 2) %% 600),
                0.0555421591945405, levels = c(1024, 1025))
})

test_that("rows without weight do not reach deff_H", {
  expect_deff_h(c(0, 0, 1, 2, 1), c(BIG, -BIG, 1, 2, 5), c(0, 0, 1, 1, 2), 0.1388888888888889)
})

test_that("deff_H does not depend on the unit of the outcome (F28)", {
  f <- rows300(); h <- deff_h(f$w, f$y, f$codes)
  for (k in c(1e-8, 1e8, 2^-1000, 2^400, 2^1000))
    expect_equal(deff_h(f$w, k * f$y, f$codes), h, tolerance = 1e-12)
  expect_identical(deff_h(f$w, rep(7.3, 300), f$codes), design_effect(f$w))
})

test_that("deff_H does not depend on the location of the outcome (F44)", {
  f <- rows300(); h <- deff_h(f$w, f$y, f$codes)
  expect_identical(deff_h(f$w, 2^26 + f$y, f$codes), h)
  y <- 1e8 + rnorm(300)            # y - 1e8 is exact
  expect_identical(deff_h(f$w, y, f$codes), deff_h(f$w, y - 1e8, f$codes))
})

test_that("deff_H never exceeds deff_K, without a tolerance", {
  set.seed(1)
  above <- 0
  for (j in 1:200) {
    a <- sample(0:2, 12, TRUE); b <- sample(0:2, 12, TRUE); w <- runif(12, .5, 2)
    y <- residuals(lm(rnorm(12) ~ factor(a, 0:2) + factor(b, 0:2), weights = w))
    above <- above + (deff_h(w, y, cbind(a, b), c(3, 3)) > design_effect(w))
  }
  expect_identical(above, 0)
})
