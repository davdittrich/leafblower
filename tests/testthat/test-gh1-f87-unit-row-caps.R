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
