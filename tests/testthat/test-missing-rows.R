# GH1-F8 (leafblower-l73k): a target is a share of the weight of the rows with a value in its margin.
# The rows with a missing value keep a free share.

.na_methods <- c("oris", "raking", "sinkhorn", "greenkhorn", "newton_kl", "logit",
                 "chebyshev", "greg")
.na_fit <- function(d, tg, method, ..., tol = 1e-8, conv = list(metric = "max_err", absolute = tol),
                    max_iterations = 5000L) {
  w <- suppressWarnings(harvest(d, tg, method = method, max_iterations = max_iterations,
                                attach_weights = FALSE, convergence = conv, ...))
  list(w = as.numeric(w), r = attr(w, "result"), status = attr(w, "result")$status)
}
.f8a <- function() withr::with_seed(1, { n <- 400
  d <- data.frame(a = sample(c("a1", "a2", "a3"), n, TRUE, c(.5, .3, .2)),
                  b = sample(c("b1", "b2"), n, TRUE, c(.6, .4)))
  d$a[sample(n, 40)] <- NA
  list(d = d, tg = list(a = c(a1 = .3, a2 = .3, a3 = .4), b = c(b1 = .45, b2 = .55)),
       dw = withr::with_seed(2, runif(n, .5, 2))) })
# Weight on the missing rows of the closest weights, from CVXR with CLARABEL.
.f8_mass <- function(method, kl, greg, logit) switch(method, greg = greg, logit = logit, kl)

test_that("the weights of the rows with a missing value are the closest ones", {
  f <- .f8a(); miss <- is.na(f$d$a)
  for (m in .na_methods) for (mode in c("cell", "unit")) {
    x <- .na_fit(f$d, f$tg, m, bounds_mode = mode)
    expect_identical(x$status, 0L, label = paste(m, mode))
    expect_lte(abs(sum(x$w[miss]) - .f8_mass(m, 48.135318, 55.131653, 50.776518)), 1e-5, label = paste(m, mode))
    x <- .na_fit(f$d, f$tg, m, bounds_mode = mode, design_weights = f$dw)
    expect_identical(x$status, 0L, label = paste(m, mode, "design weights"))
    # The logit link has the bounds in it: in unit mode those of the rows, not of the cell means.
    expect_lte(abs(sum(x$w[miss]) - .f8_mass(m, 47.467651, 54.868421, if (mode == "cell") 50.067073 else 50.420430)), 1e-5,
               label = paste(m, mode, "design weights"))
  }
})

test_that("a cap that binds next to a row with a missing value is met", {
  for (m in .na_methods) {
    x <- .na_fit(data.frame(a = c("a", "b", NA)), list(a = c(a = .7, b = .3)), m, max_weight = 1.3,
                 design_weights = c(1.3, 1.2, .5))
    expect_identical(x$status, 0L, label = m)
    expect_lte(max(x$w), 1.3 * (1 + 1e-12), label = m)
    if (!m %in% c("logit", "chebyshev"))
      expect_equal(x$w, c(1.3, 3.9 / 7, 8 / 7), tolerance = 1e-6, label = m)
  }
})

test_that("rows with a missing value and a design weight of 1e4 keep their share", {
  f <- .f8a(); miss <- is.na(f$d$a)
  for (m in setdiff(.na_methods, c("logit", "greg"))) {
    x <- .na_fit(f$d, f$tg, m, max_weight = Inf, design_weights = ifelse(miss, 1e4, 1))
    expect_identical(x$status, 0L, label = m)
    expect_lte(abs(sum(x$w[miss]) - 399.702010), 1e-5, label = m)
  }
})

test_that("a margin with missing rows needs no complete margin next to it", {
  for (m in .na_methods) {
    x <- .na_fit(data.frame(a = c("x", "y", NA)), list(a = c(x = .5, y = .5)), m)
    expect_identical(x$status, 0L, label = m)
    expect_equal(x$w, c(1, 1, 1), tolerance = 1e-8, label = m)
  }
})

test_that("targets with a sum of 1 + 9e-7 are met as shares", {
  f <- .f8a(); d <- f$d; d$a[is.na(d$a)] <- "a1"
  tg <- f$tg; tg$a[["a1"]] <- .3000009
  one <- lapply(tg, function(t) t / sum(t))
  for (m in .na_methods) expect_identical(.na_fit(d, tg, m)$status, 0L, label = m)
  expect_equal(.na_fit(d, tg, "auto")$w, .na_fit(d, one, "auto")$w, tolerance = 1e-12)
})

test_that("kl of newton_kl is the KL of the returned shares", {
  f <- .f8a(); f$d[] <- lapply(f$d, factor)
  x <- .na_fit(f$d, f$tg, "newton_kl", max_iterations = 1L)
  expect_gt(x$r$margin_kl, 0)
  expect_lte(abs(x$r$margin_kl - gh1_mkl_solver(x$w, f$d, f$tg)), 1e-14)
})

test_that("the order of the margins does not change the status, nor the closest weights", {
  g <- .f8a(); f <- withr::with_seed(3, { n <- 200
    d <- data.frame(a = sample(c("p", "q"), n, TRUE), b = sample(c("s", "t", "u"), n, TRUE),
                    c = sample(c("x", "y"), n, TRUE))
    d$b[sample(n, 20)] <- NA
    list(d = d, tg = list(a = c(p = .55, q = .45), b = c(s = .3, t = .3, u = .4), c = c(x = .5, y = .5))) })
  for (m in .na_methods) {
    runs <- list(lapply(list(c("a", "b", "c"), c("b", "a", "c"), c("a", "c", "b")),
                        function(o) .na_fit(f$d, f$tg[o], m)),
                 lapply(list(c("a", "b"), c("b", "a")), function(o) .na_fit(g$d, g$tg[o], m)))
    for (r in runs) for (x in r[-1]) {
      expect_identical(x$status, r[[1]]$status, label = m)
      if (!m %in% c("raking", "chebyshev")) expect_equal(x$w, r[[1]]$w, tolerance = 1e-5, label = m)
    }
  }
})

test_that("a margin whose rows with a value have almost no weight is met only when its shares fit", {
  # The only weights that meet x put all weight on the missing row of a, up to the tolerance.
  d <- data.frame(a = c("a", "b", NA), x = c("x", "x", "y"))
  tg <- list(a = c(a = .3, b = .7), x = c(x = 0, y = 1))
  miss <- list(max_err = gh1_mxe, marginal_kl = gh1_mkl_solver)
  for (m in .na_methods) for (metric in c(names(miss), "chi2")) {
    x <- .na_fit(d, tg, m, max_weight = 3, max_iterations = 500L, conv = list(metric = metric, absolute = 1e-6))
    if (metric != "chi2")
      # NaN (no weight on the rows with a value) is not met.
      expect_identical(x$status == 0L, isTRUE(miss[[metric]](x$w, d, tg) <= 1e-6), label = paste(m, metric))
    else if (sum(x$w[1:2]) == 0)  # chi2 scales a margin by the weight of its rows with a value
      expect_gt(x$status, 0L, label = paste(m, metric))
  }
})

test_that("2,048 levels and a missing row are accepted by every method", {
  lv <- sprintf("l%04d", 1:2048)
  t <- withr::with_seed(1, runif(2048, 1, 1.5)); t <- setNames(t / sum(t), lv)
  for (m in .na_methods) expect_identical(.na_fit(data.frame(a = c(lv, lv, NA)), list(a = t), m)$status, 0L, label = m)
})

test_that("extreme masses and an empty range do not leave the exact step", {
  d <- data.frame(a = c("a", "b", NA)); tg <- list(a = c(a = .5, b = .5))
  for (m in c("raking", "sinkhorn")) {
    x <- .na_fit(d, tg, m, max_weight = 3, design_weights = c(1e-310, 2e-310, 3))
    expect_identical(x$status, 0L, label = m)
    expect_equal(x$w[1:2] / 1e-310, c(sqrt(2), sqrt(2)), tolerance = 1e-10, label = m)
    x <- .na_fit(d, tg, m, max_weight = 3, design_weights = c(1, 2, 1e-310))
    expect_equal(x$w[3] / 1e-310, 1.5 / sqrt(2), tolerance = 1e-10, label = m)
  }
  # The floor of row c needs weight .5 where the target is 0: no weights meet the targets.
  d <- data.frame(a = c("a", "b", "c", NA)); tg <- list(a = c(a = .5, b = .5, c = 0))
  for (m in .na_methods) {
    x <- .na_fit(d, tg, m, min_weight = .5, max_weight = 2)
    expect_gt(x$status, 0L, label = m)
    expect_lte(x$r$max_error, .5 / 3.5 + .05, label = m)
    .expect_total_n(x$w, 4, m)
  }
})

# Random problem with a known solution: 1 to 4 margins, 5 to 60% missing.
.na_problem <- function(seed) withr::with_seed(seed, {
  K <- sample(4, 1); n <- sample(c(30, 100, 400), 1); v <- letters[1:K]
  lo <- sample(c(0, .2), 1); hi <- sample(c(1.4, 2, 4, Inf), 1)
  d <- as.data.frame(setNames(lapply(v, function(k) sample(letters[seq_len(sample(2:4, 1))], n, TRUE)), v))
  for (k in v) if (runif(1) < .8) d[[k]][sample(n, ceiling(runif(1, .05, .6) * n))] <- NA
  if (runif(1) < .3) for (k in v) d[[k]][1:2] <- NA
  w <- lo + (min(hi, 5) - lo) * runif(n, .05, .95)
  w <- if (sum(w) > n) lo + (w - lo) * (n - lo * n) / (sum(w) - lo * n) else {
    top <- min(hi, 5); top - (top - w) * (top * n - n) / (top * n - sum(w)) }
  tg <- lapply(d, function(x) { t <- tapply(w, x, sum); setNames(as.numeric(t) / sum(t), names(t)) })
  list(d = d, tg = tg, lo = lo, hi = hi, dw = exp(rnorm(n, 0, sample(c(0, .5, 2), 1))))
})

test_that("every method meets 40 random targets that have a solution, and reports the shares", {
  for (i in 1:40) {
    p <- .na_problem(i); d <- p$d; d[] <- lapply(d, factor)
    for (m in .na_methods) for (mode in c("cell", "unit")) {
      lab <- paste(m, mode, "seed", i)
      # logit needs a finite cap.
      x <- .na_fit(p$d, p$tg, m, min_weight = p$lo, max_weight = if (m == "logit") min(p$hi, 1e3) else p$hi,
                   design_weights = p$dw, bounds_mode = mode, tol = 1e-7, max_iterations = 20000L)
      expect_identical(x$status, 0L, label = lab)
      expect_lte(abs(x$r$max_error - gh1_mxe(x$w, d, p$tg)), 1e-12, label = lab)
      if (mode == "unit") {  # in cell mode the bounds hold for the cell totals
        expect_gte(min(x$w), p$lo * (1 - 1e-12), label = lab)
        expect_lte(max(x$w), p$hi * (1 + 1e-12), label = lab)
      }
      .expect_total_n(x$w, nrow(d), lab)
    }
  }
})

test_that("add_na_proportion pins the missing share at the design-weighted sample share", {
  f <- .f8a(); miss <- is.na(f$d$a); s <- sum(f$dw[miss]) / sum(f$dw)
  expect_equal(s, .0965845305, tolerance = 1e-8)
  # Targets with a sum of 1 + 9e-7 are divided first, so the category with the pinned share fits exactly.
  tg <- f$tg; tg$a[["a1"]] <- .3000009
  for (m in .na_methods) for (t in list(f$tg, tg)) {
    x <- .na_fit(f$d, t, m, design_weights = f$dw, add_na_proportion = TRUE)
    expect_identical(x$status, 0L, label = m)
    expect_equal(sum(x$w[miss]) / 400, s, tolerance = 1e-7, label = m)
    expect_equal(sum(x$w[which(f$d$a == "a3")]) / 400, t$a[["a3"]] / sum(t$a) * (1 - s), tolerance = 1e-7, label = m)
  }
  # The category is the same as one added by hand.
  own <- f$d; own$a[miss] <- "none"
  y <- .na_fit(own, list(a = c(f$tg$a * (1 - s), none = s), b = f$tg$b), "oris", design_weights = f$dw)
  expect_equal(.na_fit(f$d, f$tg, "oris", design_weights = f$dw, add_na_proportion = TRUE)$w, y$w, tolerance = 1e-7)
  # Both shares of a pinned margin keep their digits when one of them is tiny.
  x <- .na_fit(data.frame(a = c("a", "b", NA)), list(a = c(a = .5, b = .5)), "raking", design_weights = c(1e-18, 1e-18, 1),
               add_na_proportion = TRUE)
  expect_equal(x$w[1:2], c(3e-18, 3e-18), tolerance = 1e-10)
})

test_that("a level with the name \"NA\" is not a missing value", {
  f <- .f8a(); f$d$b[withr::with_seed(4, sample(400, 60))] <- rep(c("NA", NA), 30)
  tg <- list(a = f$tg$a, b = c(b1 = .4, b2 = .5, `NA` = .1))
  for (pin in c(FALSE, TRUE)) {
    x <- .na_fit(f$d, tg, "oris", design_weights = f$dw, add_na_proportion = pin)
    expect_identical(x$status, 0L)
    dg <- diagnose_weights(f$d, tg, x$w)
    expect_lte(max(abs(dg$error_weighted)), 1e-7)
    expect_equal(dg$prop_original[dg$level == "NA"], 30 / 370)
    expect_lte(max(get_current_miss(f$d, tg, x$w)), 1e-7)
  }
  # auto_collapse merges it like any other rare level, and keeps the missing rows missing.
  tg$b[] <- c(.4, .595, .005)
  x <- .na_fit(f$d, tg, "oris", auto_collapse = TRUE)
  expect_equal(sum(x$w[which(f$d$b == "NA")]) / sum(x$w[!is.na(f$d$b)]), .005, tolerance = 1e-6)
})

test_that("a value without a target is an error in every function that reads targets", {
  f <- .f8a(); f$d$a[1:20] <- "a9"
  for (d in list(f$d, transform(f$d, a = factor(a)))) {
    msg <- "variable 'a': 20 row(s) have a value without a target: 'a9'"
    expect_error(harvest(d, f$tg), msg, fixed = TRUE)
    expect_error(harvest(d, f$tg, auto_collapse = TRUE), msg, fixed = TRUE)
    expect_error(diagnose_weights(d, f$tg, rep(1, 400)), msg, fixed = TRUE)
    expect_error(get_current_miss(d, f$tg, rep(1, 400)), msg, fixed = TRUE)
  }
  # A level without rows is no error, and NA as a factor level is a missing value.
  ok <- .f8a(); ok$d$a <- addNA(factor(ok$d$a, levels = c("a1", "a2", "a3", "a9")))
  expect_identical(.na_fit(ok$d, ok$tg, "oris")$status, 0L)
  expect_equal(.na_fit(ok$d, ok$tg, "oris")$w, .na_fit(.f8a()$d, ok$tg, "oris")$w)
})

test_that("the reports read a target as a share of the non-missing weight", {
  f <- .f8a(); ok <- !is.na(f$d$a); tg <- f$tg; tg$a[["a1"]] <- .3000009
  dg <- diagnose_weights(f$d, tg, f$dw)
  share <- tapply(f$dw, f$d$a, sum) / sum(f$dw[ok]); t <- tg$a / sum(tg$a)
  expect_equal(dg$prop_weighted[1:3], as.vector(share))
  expect_equal(dg$target[1:3], as.vector(t))
  expect_equal(get_current_miss(f$d, tg, f$dw)[["a"]], max(abs(share - t)))
  expect_error(diagnose_weights(f$d, list(a = c(a1 = .3, a2 = .3, a3 = .3)), f$dw), "does not sum to 1")
})

test_that("margin_kl is the score of the returned weights, for a pinned margin too", {
  f <- .f8a(); miss <- is.na(f$d$a); s <- sum(f$dw[miss]) / sum(f$dw)
  for (m in .na_methods) {
    r <- suppressWarnings(harvest(f$d, f$tg, method = m, design_weights = f$dw, add_na_proportion = TRUE,
      max_weight = 1.6, max_iterations = 50L, convergence = list(metric = "marginal_kl", absolute = 1e-9),
      attach_weights = FALSE))
    own <- f$d; own$a[miss] <- "none"; own[] <- lapply(own, factor)
    kl <- gh1_mkl_solver(as.numeric(r), own, list(a = c(f$tg$a * (1 - s), none = s), b = f$tg$b))
    expect_lte(abs(attr(r, "result")$margin_kl - kl), 1e-13, label = m)
    expect_lte(abs(attr(r, "result")$margin_kl - attr(r, "result")$best_error), 1e-13, label = m)
  }
})

# GH1-F95: the light rows need 1e12 to 1e310 times their design weight.
test_that("logit meets the targets of light rows next to a heavy missing row", {
  d <- data.frame(a = c("a", "b", NA)); tg <- list(a = c(a = .5, b = .5))
  for (e in c(1e-12, 1e-310)) {
    x <- .na_fit(d, tg, "logit", max_weight = if (e < 1e-300) 3 else 10, design_weights = c(e, 2 * e, 3))
    expect_identical(x$status, 0L, label = paste(e))
    expect_true(all(x$w[1:2] > 0), label = paste(e))
    expect_equal(x$w[1], x$w[2], tolerance = 1e-7, label = paste(e))
    expect_equal(sum(x$w), 3, tolerance = 1e-12, label = paste(e))
  }
})

# GH1-F96: the light rows need up to 1e314 times their design weight.
test_that("newton_kl meets the targets next to light rows", {
  half <- c(a = .5, b = .5); d <- data.frame(a = factor(c("a", "b", NA), levels = c("a", "b", "z")))
  for (e in c(1e-40, 1e-100, 1e-300, 1e-310)) {  # the whole margin is light
    x <- .na_fit(d, list(a = c(half, z = 0)), "newton_kl", max_weight = 10, design_weights = c(e, 2 * e, 3))
    expect_identical(x$status, 0L, label = paste(e))
    expect_equal(x$w[1:2] / e, c(sqrt(2), sqrt(2)), tolerance = 1e-7, label = paste(e))
    expect_lte(x$r$iterations, 10L, label = paste(e))
  }
  # The damping of the empty category z is below the smallest double.
  x <- .na_fit(d, list(a = c(half, z = 0)), "newton_kl", max_weight = 10, design_weights = c(1e-314, 2e-314, 3))
  expect_identical(x$status, 0L)
  # One light category: row b falls by one unit of its log weight per step.
  for (e in c(1e-100, 1e-300)) {
    x <- .na_fit(d, list(a = c(half, z = 0)), "newton_kl", max_weight = 10, design_weights = c(e, 1, 1))
    expect_identical(x$status, 0L, label = paste("one", e))
    expect_equal(x$w[1:2] / x$w[3] / sqrt(e), c(1, 1), tolerance = 1e-6, label = paste("one", e))
  }
  # The missing rows hold the whole total at their cap: only the light rows are free.
  x <- .na_fit(data.frame(a = c(NA, "b", NA, "a")), list(a = c(a = .2, b = .8)), "newton_kl", max_weight = 2,
               design_weights = c(2, 1e-200, 3, 3e-200))
  expect_identical(x$status, 0L)
  expect_equal(x$w[2] / x$w[4], 4, tolerance = 1e-6)
  # The last steps move only light rows: the rounding of the heavy rows does not end the run.
  x <- .na_fit(data.frame(a = c(NA, "a", "a", "b", "c", "a", NA)), list(a = c(a = .1, b = .5, c = .4)), "newton_kl",
               max_weight = 10, design_weights = c(1, 2, 1, 2e-300, 1, 1e-300, 2e-300), bounds_mode = "unit")
  expect_identical(x$status, 0L)
  expect_lte(x$r$max_error, 1e-8)
  # Every row with a value starts at min_weight, so only the damping gives a step. The weights are
  # multiples of the smallest double; one of these is .0132 of the margin.
  x <- .na_fit(data.frame(a = c("a", "b", NA)), list(a = c(a = .75, b = .25)), "newton_kl", max_weight = 10,
               min_weight = 1e-322, design_weights = c(1e-323, 1e-323, 3))
  expect_lte(x$r$max_error, .02)
  expect_equal(sum(x$w), 3, tolerance = 1e-12)
})

test_that("no method takes all weight from the rows with a value in a margin", {
  shares <- function(w, d, tg) max(vapply(names(tg), function(v) {
    s <- tapply(w, factor(d[[v]], names(tg[[v]])), sum, default = 0); max(abs(s / sum(s) - tg[[v]])) }, 0))
  d1 <- data.frame(a = c("0", "1", "1", NA), b = c("0", "1", "0", NA))
  t1 <- list(a = c("0" = .9, "1" = .1), b = c("0" = .1, "1" = .9))
  # The only rows with a value in a belong to a category of b with target 0.
  d2 <- data.frame(a = c("0", "1", NA, NA, NA, NA), b = c("0", "0", "1", "1", "1", "1"),
                   c = c("0", "0", "0", "1", "1", "1"))
  t2 <- list(a = c("0" = .3, "1" = .7), b = c("0" = 0, "1" = 1), c = c("0" = .5, "1" = .5))
  for (m in .na_methods) for (metric in c("chi2", "max_err")) {
    x <- .na_fit(d1, t1, m, max_weight = 4, design_weights = c(.1, 2, 2, 1), max_iterations = 300L,
                 conv = list(metric = metric, absolute = 1e-8))
    expect_gt(sum(x$w[1:3]), 0, label = paste(m, metric))
    expect_equal(x$r$max_error, shares(x$w, d1, t1), tolerance = 1e-9, label = paste(m, metric))
    expect_equal(x$r$best_error, x$r[[if (metric == "chi2") "chi2" else "max_error"]], tolerance = 1e-9, label = paste(m, metric))
    x <- .na_fit(d2, t2, m, max_weight = 2, max_iterations = 300L, conv = list(metric = metric, absolute = 1e-8))
    expect_gt(sum(x$w[1:2]), 0, label = paste(m, metric, "target 0"))
    expect_true(is.finite(x$r$best_error), label = paste(m, metric, "target 0"))
  }
})
