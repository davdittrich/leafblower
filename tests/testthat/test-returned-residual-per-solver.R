# GH #1 S2c: every solver reports max_error from the weights it returns, by its
# own documented residual definition, and a status-0 exit meets tol_abs on them.
#   logit:     count residual / n  (|target * n - achieved| / n)
#   newton_kl: proportions over the returned mass of the non-NA rows
#   others:    proportion residual |achieved / sum(w) - target|
# Independent base-R re-derivation, no package metric code.

.methods <- c("raking", "greenkhorn", "sinkhorn", "chebyshev", "logit", "newton_kl",
              "greg", "oris", "oris_soft")

.returned_resid <- function(w, df, tg, method) {
  n <- length(w); W <- sum(w)
  max(vapply(names(tg), function(v) {
    obs <- tapply(w, df[[v]], sum)[names(tg[[v]])]
    obs[is.na(obs)] <- 0
    if (method == "logit") max(abs(tg[[v]] * n - obs)) / n else max(abs(obs / W - tg[[v]]))
  }, 0))
}

.skewed <- function() {
  set.seed(7); n <- 60L
  list(df = data.frame(a = factor(sample(c("p", "q", "r"), n, TRUE, c(.6, .3, .1))),
                       b = factor(sample(c("s", "t"), n, TRUE, c(.8, .2)))),
       d = rlnorm(n, 0, 1),
       tg = list(a = c(p = .3, q = .4, r = .3), b = c(s = .5, t = .5)))
}

test_that("reported max_error equals the returned weights' residual, every method x mode", {
  f <- .skewed()
  n_checked <- 0L
  # cap 4: every method runs; cap 2: the caps bind (logit stops with an INFEAS error).
  for (cap in c(4, 2)) for (mode in c("cell", "unit")) for (m in .methods) {
    w <- tryCatch(suppressWarnings(harvest(f$df, f$tg, method = m, bounds_mode = mode,
                    design_weights = f$d, max_weight = cap, min_weight = 0,
                    max_iterations = 500L, attach_weights = FALSE)),
                  error = function(e) NULL)
    lab <- sprintf("%s %s cap %g", m, mode, cap)
    if (is.null(w)) { expect_true(m == "logit" && cap == 2, label = paste("error only for logit cap 2:", lab)); next }
    r <- attr(w, "result")
    expect_equal(r$max_error, .returned_resid(as.numeric(w), f$df, f$tg, m),
                 tolerance = 1e-10, label = lab)
    # Owner decision 2026-12-21: no solver leaves status 0 above tol_abs on the default
    # max_error metric, in either mode.
    expect_true(r$status != 0L || r$max_error <= 1e-6, label = paste("status", lab))
    n_checked <- n_checked + 1L
  }
  expect_identical(n_checked, 34L)  # 2 caps x 2 modes x 9 methods = 36 runs, minus logit at cap 2
})

test_that("xxyy probe: start (2,0,1,1), unit cap 1.5 reports the returned error 1/14", {
  df <- data.frame(g = factor(c("x", "x", "y", "y")))
  tg <- list(g = c(x = .5, y = .5))
  for (m in c("raking", "greenkhorn", "sinkhorn", "chebyshev", "greg")) {
    w <- suppressWarnings(harvest(df, tg, method = m, bounds_mode = "unit",
           design_weights = c(2, 0, 1, 1), max_weight = 1.5, min_weight = 0,
           attach_weights = FALSE))
    r <- attr(w, "result")
    # x = (2, 0): the unit cap leaves x at 1.5 of 4, so the margin misses by 1/14.
    expect_equal(r$max_error, 1 / 14, tolerance = 1e-7, label = m)  # chebyshev is an IPM iterate
    expect_equal(r$max_error, .returned_resid(as.numeric(w), df, tg, m), tolerance = 1e-10)
    # Owner decision 2026-12-21: status 0 only when the selected metric on the returned
    # weights meets its tolerance. 1/14 misses it, so every solver reports STALL.
    expect_identical(r$status, 5L, label = paste(m, "status"))
  }
})
