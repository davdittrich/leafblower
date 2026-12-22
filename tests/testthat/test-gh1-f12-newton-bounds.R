# GH1-F12 (leafblower-a4fc): newton_kl solves inside the bounds and ends in the shared exit.
.f12 <- function(d, tg, ..., lo = 0, hi = 5, dw = NULL, conv = list()) {
  w <- suppressWarnings(harvest(d, tg, method = "newton_kl", min_weight = lo, max_weight = hi,
                                design_weights = dw, convergence = conv, attach_weights = FALSE, ...))
  r <- attr(w, "result")
  list(w = as.numeric(w), r = r, status = r$status)
}
.f12_abs <- function(tol) list(metric = "max_err", absolute = tol)

test_that("T1: unit mode keeps the cap when at most 5% of the rows would pass it", {
  x <- .f12(data.frame(g = c("x", rep("y", 19))), list(g = c(x = 2.941176 / 20, y = 1 - 2.941176 / 20)),
            hi = 2, bounds_mode = "unit")
  expect_lte(max(x$w), 2)
  .expect_total_n(x$w, 20)
  expect_identical(x$status, 5L)
})

test_that("T3: out of reach in the cap: the best capped fit with status 5, not the design weights", {
  d <- withr::with_seed(42, data.frame(x = sample(c("A", "B"), 2000, TRUE)))
  x <- .f12(d, list(x = c(A = .95, B = .05)), hi = 1.3)
  expect_lte(max(x$w), 1.3)
  expect_identical(x$status, 5L)
  expect_lt(x$r$max_error, .30)
})

test_that("T4: a positive min_weight is a bound of the solve", {
  for (hi in c(5, Inf)) {
    x <- .f12(data.frame(a = c("x", "z")), list(a = c(x = 1, z = 0)), lo = .2, hi = hi)
    expect_equal(x$w, c(1.8, .2), tolerance = 1e-6)
    expect_identical(x$status, 5L)
  }
})

test_that("T5: unit mode returns a design-weight-0 row at min_weight", {
  x <- .f12(data.frame(a = c("x", "x", "y", "y")), list(a = c(x = .5, y = .5)), lo = .2, hi = 3,
            dw = c(1, 0, 1, 1), bounds_mode = "unit")
  expect_equal(x$w, c(1.8, .2, 1, 1), tolerance = 1e-6)
  expect_identical(x$status, 0L)
})

test_that("T6: a problem with one category per margin still obeys the cap", {
  x <- .f12(data.frame(a = rep("x", 4)), list(a = c(x = 1)), hi = 1.5, dw = 1:4, bounds_mode = "unit")
  expect_equal(x$w, c(1.25 / 3, 2.5 / 3, 1.25, 1.5), tolerance = 1e-12)
  expect_identical(x$status, 0L)
})

test_that("T7: a tiny design weight does not hide its category", {
  for (dp in c(1e-6, 1e-7, 1e-12)) for (lv in list(c("p", "q", "r"), c("q", "p", "r"))) {
    d <- data.frame(a = factor(rep(c("p", "q", "r"), c(1, 600, 399)), levels = lv))
    x <- .f12(d, list(a = c(p = .001, q = .6, r = .399)[lv]), dw = c(dp, rep(1, 999)), conv = .f12_abs(1e-9))
    expect_identical(x$status, 0L)
    expect_equal(x$w[1], 1, tolerance = 1e-5)
  }
})

test_that("T8: a larger budget never returns a worse capped fit", {
  p <- withr::with_seed(19, {
    d <- data.frame(a = sample(letters[1:3], 60, TRUE), b = sample(letters[1:3], 60, TRUE))
    tg <- lapply(d, function(f) { z <- rexp(3) + .02; setNames(z / sum(z), letters[1:3]) })
    list(d = d, tg = tg)
  })
  x <- lapply(c(1, 3, 50, 500), function(b)
    .f12(p$d, p$tg, hi = 1.3, max_iterations = b, conv = .br_thr("marginal_kl", 1e-10)))
  p$d[] <- lapply(p$d, factor)
  kl <- sapply(x, function(z) gh1_mkl_solver(z$w, p$d, p$tg))
  expect_true(all(sapply(x, function(z) max(z$w)) <= 1.3))
  expect_identical(sapply(x, `[[`, "status"), c(4L, 4L, 5L, 5L))
  expect_lt(kl[3], .56)
  expect_true(all(diff(kl) <= gh1_slack(60, 2)))
})

test_that("S5, F0: design weights of 1e-20 and 1e-300 keep a solvable problem solvable", {
  x <- .f12(data.frame(a = c("a1", "a1", "a2", "a2"), b = c("b1", "b2", "b1", "b2")),
            list(a = c(a1 = .6, a2 = .4), b = c(b1 = .5, b2 = .5)), hi = 1.3, dw = c(1e-20, 4 / 3, 4 / 3, 4 / 3))
  expect_identical(x$status, 0L)
  expect_equal(x$w, c(1.1, 1.3, .9, .7), tolerance = 1e-4)
  d <- data.frame(a = rep(c("x", "y"), each = 200), b = rep(c("p", "q"), 200))
  x <- .f12(d, list(a = c(x = .5, y = .5), b = c(p = .5, q = .5)), dw = rep(c(1, 1e-300), each = 200))
  expect_identical(x$status, 0L)
})

test_that("a row whose design share underflows keeps its capacity in unit mode", {
  # Rows 1 and 2 share a cell. Row 1 / row 2 underflows, but the cell needs row 1 to hold 2.5.
  x <- .f12(data.frame(a = c("x", "x", "y", "y")), list(a = c(x = .625, y = .375)), hi = 1.5,
            dw = c(2^-1074, 3, 1, 0), bounds_mode = "unit")
  .expect_total_n(x$w, 4)
  expect_lte(max(x$w), 1.5)
  expect_equal(x$w, c(1, 1.5, 1.5, 0), tolerance = 1e-6)
})

test_that("F46: rows in no category do not count in the reported error", {
  x <- .f12(data.frame(a = c("x", NA)), list(a = c(x = 1)))
  .expect_resid(x$r$max_error, 0)
  expect_identical(x$status, 0L)
})

test_that("rows in no category: the fit equals the fit with an own category at their fitted share", {
  d <- withr::with_seed(3, data.frame(a = sample(c("x", "y", NA), 200, TRUE), b = sample(c("s", "t", NA), 200, TRUE)))
  tg <- list(a = c(x = .8, y = .2), b = c(s = .3, t = .7))
  x <- .f12(d, tg, conv = .f12_abs(1e-10))
  own <- mapply(function(t, v) { s <- sum(x$w[is.na(v)]) / 200; c(t * (1 - s), none = s) }, tg, d, SIMPLIFY = FALSE)
  d[is.na(d)] <- "none"
  y <- .f12(d, own, conv = .f12_abs(1e-10))
  expect_identical(c(x$status, y$status), c(0L, 0L))
  expect_equal(x$w, y$w, tolerance = 1e-7)
})

test_that("F26: a target of 1e-12 or smaller is met at an absolute tolerance of 1e-9 and 1e-12", {
  d <- data.frame(a = rep(c("x", "y", "z"), c(150, 90, 60)), b = rep(c("s", "t"), 150))
  for (z in c(0, 1e-15, 1e-12)) for (tol in c(1e-9, 1e-12)) {
    x <- .f12(d, list(a = c(x = .6 - z, y = .4, z = z), b = c(s = .5, t = .5)), conv = .f12_abs(tol))
    expect_identical(x$status, 0L)
    expect_lt(x$r$max_error, tol)
  }
})

test_that("F36: the line search still sees a decrease far below one ulp of the dual value", {
  for (s in 1:40) {
    p <- withr::with_seed(s, {
      d <- data.frame(a = sample(letters[1:4], 60, TRUE), b = sample(letters[1:4], 60, TRUE),
                      c = sample(letters[1:4], 60, TRUE))
      list(d = d, wt = exp(rnorm(60)))
    })
    tg <- lapply(p$d, function(f) { t <- tapply(p$wt, f, sum); setNames(as.numeric(t / sum(t)), names(t)) })
    expect_identical(.f12(p$d, tg, hi = 1e3, conv = .f12_abs(1e-12))$status, 0L, label = paste("seed", s))
  }
})

test_that("F41: a stop without progress is status 5, not a numerical failure", {
  p <- withr::with_seed(822, {
    d <- as.data.frame(lapply(c(a = 1, b = 2, c = 3), function(i)
      droplevels(factor(sample(4, 60, TRUE, prob = rexp(4) + .05)))))
    list(d = d, tg = lapply(d, function(f) { z <- rexp(nlevels(f)); setNames(z / sum(z), levels(f)) }))
  })
  expect_identical(.f12(p$d, p$tg, hi = Inf)$status, 5L)
})

test_that("l1_weight is newton_kl's own weight change, also when the start already fits", {
  d <- data.frame(a = rep(c("x", "y"), 50))
  for (t in c(.5, .7)) {
    x <- .f12(d, list(a = c(x = t, y = 1 - t)), conv = list(metric = "l1_weight", rule = "threshold", tol = 1e-6))
    expect_identical(x$status, 0L)
    expect_identical(x$r$convergence_used$metric, "l1_weight")
    expect_lt(x$r$best_error, 1e-6)
  }
})
