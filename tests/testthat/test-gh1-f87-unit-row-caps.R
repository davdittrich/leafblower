# GH1-F87 and GH1-F92: bounds_mode "unit" gives the closest weights under the ROW caps, and the
# reported design distance is that of the returned rows.

.f87_ex <- list(d = data.frame(a = c("x", "x", "x", "y", "y"), b = c("p", "p", "q", "p", "q")),
                tg = list(a = c(x = .7, y = .3), b = c(p = .6, q = .4)),
                dw = c(.2, 1.8, 1, 1, 1), lo = 0, hi = 1.5)
.f87_run <- function(p, method, mode = "unit", metric = "max_err", abs = 1e-10, it = 20000L) {
  h <- suppressWarnings(harvest(p$d, p$tg, method = method, design_weights = p$dw, min_weight = p$lo,
    max_weight = p$hi, bounds_mode = mode, max_iterations = it, attach_weights = FALSE,
    convergence = list(metric = metric, absolute = abs)))
  r <- attr(h, "result")
  list(w = as.numeric(h), status = r$status, dist = r$convergence_used$solver_objective)
}
# Random problems whose design weights differ inside the cells. reach: the targets come from weights
# within the row caps. zero: 10% of the rows have design weight 0, with min_weight .2.
.f87_problem <- function(seed, reach = TRUE, zero = FALSE) {
  set.seed(seed)
  n <- 120
  d <- as.data.frame(lapply(sample(2:4, 3, TRUE), function(j) as.character(sample(j, n, TRUE, prob = rexp(j) + .3))))
  names(d) <- c("a", "b", "c")
  dw <- exp(rnorm(n, 0, .6))
  if (zero) dw[sample(which(duplicated(d)), n / 10)] <- 0  # every cell keeps a row with weight
  dw <- dw * n / sum(dw)
  lo <- if (zero || seed %% 3 == 0) .2 else 0
  x <- dw * exp(rnorm(n, 0, .2) + .5 * as.numeric(d$a) - .3 * as.numeric(d$b))
  hi <- max(1.3, quantile(x * n / sum(x), .9, names = FALSE))
  cap <- function(g) ifelse(dw > 0, pmin(pmax(g * x, lo), hi), lo)
  u <- cap(uniroot(function(g) sum(cap(g)) - n, c(1e-9, 1e9), tol = 1e-13)$root)
  tg <- lapply(d, function(f) { t <- tapply(u, f, sum); setNames(as.numeric(t / sum(t)), names(t)) })
  if (!reach) tg <- lapply(tg, function(t) setNames(rev(sort(t))^3 / sum(t^3), names(t)))
  list(d = d, tg = tg, dw = dw, lo = lo, hi = hi)
}
# Rows with design weight 0 stay at min_weight in every solution and count with their weight only.
.f87_kl <- function(w, d) (sum(ifelse(w > 0 & d > 0, w * log(w / d), 0)) + sum(w[d == 0])) / length(w)
.f87_chi2 <- function(w, d) sum(ifelse(d > 0, (w - d)^2 / d, 0))
.f87_kl_methods <- c("oris", "sinkhorn", "greenkhorn", "raking", "newton_kl")

test_that("the reported distance is that of the returned rows, in both bounds modes", {
  problems <- c(list(.f87_ex), lapply(1:7, .f87_problem), lapply(8:14, .f87_problem, reach = FALSE),
                lapply(15:20, .f87_problem, zero = TRUE))
  for (i in seq_along(problems)) for (mode in c("unit", "cell")) for (m in c(.f87_kl_methods, "greg")) {
    p <- problems[[i]]
    r <- .f87_run(p, m, mode, abs = 1e-8, it = 200L)
    want <- if (m == "greg") .f87_chi2(r$w, p$dw) else .f87_kl(r$w, p$dw)
    expect_equal(r$dist, want, tolerance = 1e-12, label = paste(m, mode, i))
    expect_gte(r$dist, 0, label = paste(m, mode, i))
  }
})

test_that("raking reports a distance above 0 when its best sweep misses the total", {
  set.seed(1)
  d <- data.frame(a = sample(3, 60, TRUE), b = sample(3, 60, TRUE))
  w <- exp(rnorm(60, 0, .6))
  t3 <- c("1" = .8, "2" = .1, "3" = .1)
  p <- list(d = d, tg = list(a = t3, b = t3), dw = w * 60 / sum(w), lo = 0, hi = 1.5)
  r <- .f87_run(p, "raking", "cell")
  expect_equal(r$dist, .f87_kl(r$w, p$dw), tolerance = 1e-12)
})

test_that("unit mode gives the closest weights under the row caps", {
  want <- list(raking = c(.6301993, 1.5, 1.3698007, .8698007, .6301993), greg = c(.5, 1.5, 1.5, 1, .5),
               logit = c(.6814942, 1.4972335, 1.3212723, .8212723, .6787277))
  for (m in c(.f87_kl_methods, "greg", "logit")) {
    r <- .f87_run(.f87_ex, m)
    expect_identical(r$status, 0L, label = m)
    expect_lte(max(abs(r$w - if (m %in% names(want)) want[[m]] else c(.5327609, 1.5, 1.4672391, .9672391, .5327609))), 1e-6, label = m)
  }
})

test_that("the KL methods agree with newton_kl, which solves on the rows", {
  for (zero in c(FALSE, TRUE)) for (i in 1:20) {
    p <- .f87_problem(i, zero = zero)
    want <- .f87_run(p, "newton_kl")$w
    for (m in c("oris", "sinkhorn", "greenkhorn")) {
      r <- .f87_run(p, m)
      lab <- paste(m, zero, i)
      expect_identical(r$status, 0L, label = lab)
      expect_lte(max(abs(r$w - want)), 1e-6, label = lab)
      expect_lte(max(r$w), p$hi, label = lab)
      expect_gte(min(r$w), p$lo, label = lab)
    }
  }
})

test_that("accelerated greenkhorn keeps the row caps in its test of a trial", {
  for (i in 1:20) {
    p <- .f87_problem(i)
    h <- suppressWarnings(harvest(p$d, p$tg, method = "greenkhorn", accelerate = TRUE, design_weights = p$dw, min_weight = p$lo,
                 max_weight = p$hi, bounds_mode = "unit", attach_weights = FALSE,
                 convergence = list(metric = "max_err", absolute = 1e-10)))
    expect_lte(max(abs(as.numeric(h) - .f87_run(p, "newton_kl")$w)), 1e-6, label = i)
  }
})

# The slacks of the logit link at the start: at least 1% of the design weight, then to the sum hi - lo.
.f87_edge <- function(p) {
  a <- pmax(p$dw - p$lo, .01 * p$dw)
  b <- pmax(p$hi - p$dw, .01 * p$dw)
  list(a = (p$hi - p$lo) * a / (a + b), b = (p$hi - p$lo) * b / (a + b))
}

# x is the closest point when, on its free rows, the slope of the distance is a sum of one value per
# category, and a row on a bound would go beyond it with that value.
.f87_optimal <- function(p, w, slope) {
  A <- do.call(cbind, lapply(p$d, function(f) outer(f, unique(f), "==") * 1))
  free <- w > p$lo + 1e-9 & w < p$hi - 1e-9
  s <- qr.fitted(qr(A[free, , drop = FALSE]), slope[free])
  coef <- qr.coef(qr(A[free, , drop = FALSE]), slope[free])
  coef[is.na(coef)] <- 0
  at <- drop(A %*% coef)
  inside <- apply(A[, colSums(A[free, , drop = FALSE]) == 0, drop = FALSE], 1, sum) == 0  # its values are known
  up <- inside & w >= p$hi - 1e-9
  low <- inside & w <= p$lo + 1e-9 & p$dw > 0
  c(free = max(abs(s - slope[free])), up = max(0, slope[up] - at[up]), low = max(0, at[low] - slope[low]))
}
test_that("greg and logit are at the closest point: a check without a solver", {
  for (i in 1:20) {
    p <- .f87_problem(i)
    w <- .f87_run(p, "greg")$w
    expect_lte(max(.f87_optimal(p, w, w / p$dw - 1)), 1e-6, label = paste("greg", i))
    e <- .f87_edge(p)
    w <- .f87_run(p, "logit")$w
    z <- log((w - p$lo) / e$a) - log((p$hi - w) / e$b)
    expect_lte(.f87_optimal(p, w, z)[["free"]], 1e-6, label = paste("logit", i))
  }
})
test_that("logit reports the distance of the returned rows", {
  kl <- function(x, y) sum(ifelse(x > 0, x * log(x / y), 0) - x + y)
  for (i in 0:10) {
    p <- if (i == 0) .f87_ex else .f87_problem(i, reach = i <= 5)
    e <- .f87_edge(p)
    r <- .f87_run(p, "logit", it = 200L)
    expect_equal(r$dist, kl(r$w - p$lo, e$a) + kl(p$hi - r$w, e$b), tolerance = 1e-10, label = i)
  }
})

test_that("logit returns the design weights when they already win", {
  # Rows outside the caps in the design: the start of the link is then another point than the design.
  p <- .f87_ex
  p$dw <- c(.25, 1.75, 1, 1, 1)
  p$hi <- 1.75
  p$tg <- list(a = c(x = .6, y = .4), b = c(p = .6, q = .4))
  h <- suppressWarnings(harvest(p$d, p$tg, method = "logit", design_weights = p$dw, max_weight = p$hi,
                                bounds_mode = "unit", attach_weights = FALSE))
  expect_equal(as.numeric(h), p$dw, tolerance = 1e-12)
})

test_that("a light row and a target of 0 keep the caps and the targets", {
  d <- data.frame(a = c("x", "x", "x", "y", "y", "z"))
  p <- list(d = d, tg = list(a = c(x = .65, y = .35, z = 0)), dw = c(3, 1e-15, 1, 1, .5, .5), lo = 0, hi = 1.5)
  for (m in c(.f87_kl_methods, "greg", "logit")) {
    r <- .f87_run(p, m)
    expect_identical(r$status, 0L, label = m)
    expect_lte(max(r$w), 1.5, label = m)
    expect_equal(r$w[6], 0, label = m)
    if (m != "logit") expect_equal(r$w, c(1.5, .9, 1.5, 1.4, .7, 0), tolerance = 1e-8, label = m)
  }
})

test_that("a row with design weight 0 stays at min_weight in every method", {
  d <- data.frame(a = c("x", "x", "y", "y", "y"))
  x <- .29563929272807699
  p <- list(d = d, tg = list(a = c(x = x, y = 1 - x)), dw = c(1, 0, 3.8, .2, 0), lo = .25, hi = 2.5)
  want <- c(5 * x - .25, .25, 2.5, 5 * (1 - x) - 2.75, .25)
  for (m in c(.f87_kl_methods, "greg", "logit")) {
    r <- .f87_run(p, m)
    expect_identical(r$status, 0L, label = m)
    expect_equal(r$w, want, tolerance = 1e-8, label = m)
  }
})

test_that("the reported distance counts a very light row on its floor", {
  p <- list(d = data.frame(a = c("x", "x", "y")), tg = list(a = c(x = 2 / 3, y = 1 / 3)), dw = c(2, 1e-23, 1),
            lo = 1e-21, hi = 5)
  # The light row alone moves: w log(w / d) - w + d.
  want <- (1e-21 * log(100) - 1e-21 + 1e-23) / 3
  for (m in .f87_kl_methods) expect_equal(.f87_run(p, m)$dist / want, 1, tolerance = 1e-8, label = m)
})
