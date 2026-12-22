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
    .expect_resid(r$max_error, .returned_resid(as.numeric(w), f$df, f$tg, m), lab)
    # Owner decision 2026-12-21: no solver leaves status 0 above tol_abs on the default
    # max_error metric, in either mode.
    expect_true(r$status != 0L || r$max_error <= 1e-6, label = paste("status", lab))
    n_checked <- n_checked + 1L
  }
  expect_identical(n_checked, 34L)  # 2 caps x 2 modes x 9 methods = 36 runs, minus logit at cap 2
})

test_that("xxyy probe: start (2,0,1,1), unit cap 1.5 reports the returned error", {
  df <- data.frame(g = factor(c("x", "x", "y", "y")))
  tg <- list(g = c(x = .5, y = .5))
  for (m in c("raking", "greenkhorn", "sinkhorn", "chebyshev", "greg")) {
    w <- suppressWarnings(harvest(df, tg, method = m, bounds_mode = "unit",
           design_weights = c(2, 0, 1, 1), max_weight = 1.5, min_weight = 0,
           attach_weights = FALSE))
    r <- attr(w, "result")
    # GH1-F15: the zero row sits at 0, so x holds 1.5 of the 2 it needs and the problem is
    # infeasible in the box. Each solver reports its own best (no common value).
    .expect_resid(r$max_error, .returned_resid(as.numeric(w), df, tg, m), m)
    expect_true(r$status %in% c(5L, 1L), label = paste(m, "status"))
    expect_lte(max(w), 1.5 + 1e-9, label = m)
    expect_equal(as.numeric(w)[2], 0, label = m)
  }
})

# ---------------------------------------------------------------------------
# GH1-F15 (leafblower-1yck): the unit-mode cell box counts only rows with design
# weight above 0 at max_weight. A design-weight-0 row sits at min_weight (the exit
# cannot lift it), so the solver must fit cell masses the returned weights can reach.
# ---------------------------------------------------------------------------

# Fixture 1e: zero design weight on rows 2, 6, 12, 19.
.fix1e <- function() {
  list(
    df = data.frame(
      a = factor(c("z","x","y","y","x","y","x","y","z","y","y","x","x","x","z","x","x","y","z","y")),
      b = factor(c("q","p","p","q","q","p","p","q","q","p","p","q","p","p","p","p","p","p","p","q"))),
    d = c(0.288712, 0, 1.17607, 1.92791, 0.203197, 0, 0.679617, 5.09518, 0.58001, 1.69925,
          6.2803, 0, 1.34987, 0.737812, 2.23477, 0.65633, 0.797933, 2.74422, 0, 0.569233),
    tg = list(a = c(x = 0.30906219, y = 0.44109519, z = 0.24984262),
              b = c(p = 0.6762515, q = 0.3237485)))
}

.run1e <- function(m, lo = 0, mode = "unit", f = .fix1e(), ...) {
  w <- suppressWarnings(harvest(f$df, f$tg, method = m, bounds_mode = mode,
         design_weights = f$d, max_weight = 3, min_weight = lo, max_iterations = 500L,
         convergence = list(absolute = 1e-8), attach_weights = FALSE, ...))
  list(w = as.numeric(w), r = attr(w, "result"), f = f)
}

.expect_1e_met <- function(o, m, zero_at, sum_tol = 1e-9) {
  d <- o$f$d
  expect_identical(o$r$status, 0L, label = paste(m, "status"))
  expect_lt(o$r$max_error, 1e-6, label = paste(m, "max_error"))
  expect_lt(.returned_resid(o$w, o$f$df, o$f$tg, m), 1e-6, label = paste(m, "returned residual"))
  expect_lte(max(o$w), 3 + 1e-9, label = paste(m, "cap"))
  expect_equal(o$w[d == 0], rep(zero_at, sum(d == 0)), tolerance = 1e-9, label = paste(m, "zero rows"))
  expect_equal(sum(o$w), 20, tolerance = sum_tol, label = paste(m, "sum"))
}

.hq <- function(...) suppressWarnings(harvest(...))

.met_methods <- c("raking", "sinkhorn", "oris", "oris_soft", "chebyshev", "logit")

test_that("1e unit mode: the cell box counts supported rows, six methods meet the targets", {
  for (m in .met_methods) .expect_1e_met(.run1e(m), m, zero_at = 0)
})

test_that("1e unit mode: greenkhorn and greg keep the exit invariants", {
  for (m in c("greenkhorn", "greg")) {
    o <- .run1e(m)
    expect_lte(max(o$w), 3 + 1e-9, label = m)
    expect_equal(o$w[o$f$d == 0], rep(0, 4), label = m)
    .expect_resid(o$r$max_error, .returned_resid(o$w, o$f$df, o$f$tg, m), m)
  }
  expect_equal(sum(.run1e("greg")$w), 20, tolerance = 1e-9)
})

test_that("1e unit mode, min_weight 0.2: zero rows end at the floor, six methods meet the targets", {
  for (m in .met_methods) {
    o <- .run1e(m, lo = 0.2)
    .expect_1e_met(o, m, zero_at = 0.2)
    expect_gte(min(o$w), 0.2 - 1e-9, label = paste(m, "floor"))
  }
  o <- .run1e("greenkhorn", lo = 0.2)
  expect_lte(max(o$w), 3 + 1e-9)
  .expect_resid(o$r$max_error, .returned_resid(o$w, o$f$df, o$f$tg, "greenkhorn"), "greenkhorn")
})

test_that("newton_kl is the documented exception: it returns design-weight-0 rows at 0", {
  o <- .run1e("newton_kl", lo = 0.2)
  expect_equal(o$w[o$f$d == 0], rep(0, 4))
})

test_that("a cell of design-weight-0 rows is a point box in both modes, all nine methods", {
  df <- data.frame(a = factor(rep(c("x", "y"), each = 10)),
                   b = factor(rep(rep(c("p", "q"), each = 5), 2)))
  d <- c(0.7, 1.3, 0.9, 1.8, 0.6, 1.1, 1.6, 1.2, 0.8, 1.4, 0.5, 1.9, 1.0, 0.75, 1.25, rep(0, 5))
  tg <- list(a = c(x = .5, y = .5), b = c(p = .5, q = .5))
  for (mode in c("cell", "unit")) for (m in .methods) {
    w <- as.numeric(suppressWarnings(harvest(df, tg, method = m, bounds_mode = mode,
           design_weights = d, max_weight = 4, min_weight = 0, max_iterations = 500L,
           attach_weights = FALSE)))
    lab <- paste(m, mode)
    expect_false(anyNA(w), label = lab)
    expect_equal(sum(w), 20, tolerance = 1e-9, label = lab)
    expect_equal(w[d == 0], rep(0, 5), label = lab)
  }
})

# --- capacity verdicts (owner decision Q1) ---------------------------------

test_that("unit capacity below n stops at entry for all nine methods; cell mode still runs", {
  df <- data.frame(g = factor(c("x", "x", "y", "y")))
  tg <- list(g = c(x = .5, y = .5))
  d <- c(1, 0, 1, 0)
  for (m in .methods) {
    expect_error(.hq(df, tg, method = m, bounds_mode = "unit", design_weights = d,
                         max_weight = 1.5, min_weight = 0, attach_weights = FALSE),
                 "sum\\(U_c\\)=3 < n=4", label = m)
    w <- suppressWarnings(harvest(df, tg, method = m, bounds_mode = "cell", design_weights = d,
                                  max_weight = 1.5, min_weight = 0, attach_weights = FALSE))
    expect_identical(attr(w, "result")$status, if (m == "newton_kl") 1L else 0L, label = m)
    expect_equal(as.numeric(w), c(2, 0, 2, 0), label = m)
  }
})

test_that("newton_kl and every other method reject d = (2, 0, 1 x 18) at cap 1.02 in unit mode", {
  df <- data.frame(g = factor(rep("x", 20)))
  tg <- list(g = c(x = 1))
  d <- c(2, 0, rep(1, 18))
  for (m in c(.methods, "auto")) {
    expect_error(.hq(df, tg, method = m, bounds_mode = "unit", design_weights = d,
                         max_weight = 1.02, min_weight = 0, attach_weights = FALSE),
                 "sum\\(U_c\\)=19.38", label = m)
    w <- .hq(df, tg, method = m, bounds_mode = "cell", design_weights = d,
                 max_weight = 1.02, min_weight = 0, attach_weights = FALSE)
    expect_identical(attr(w, "result")$status, 0L, label = m)
  }
})

test_that("xxyy unit cap 1.5: logit stops with its margin certificate, ORIS reports its best", {
  df <- data.frame(g = factor(c("x", "x", "y", "y")))
  tg <- list(g = c(x = .5, y = .5))
  d <- c(2, 0, 1, 1)
  expect_error(.hq(df, tg, method = "logit", bounds_mode = "unit", design_weights = d,
                       max_weight = 1.5, min_weight = 0, attach_weights = FALSE), "infeasible")
  for (m in c("oris", "oris_soft")) {
    w <- suppressWarnings(harvest(df, tg, method = m, bounds_mode = "unit", design_weights = d,
           max_weight = 1.5, min_weight = 0, attach_weights = FALSE))
    r <- attr(w, "result")
    expect_true(r$status == 6L, label = paste(m, "status"))
    expect_lte(max(w), 1.5 + 1e-9, label = m)
    expect_equal(as.numeric(w)[2], 0, label = m)
    .expect_resid(r$max_error, .returned_resid(as.numeric(w), df, tg, m), m)
  }
})

# --- homotopy: each level refills the box through the owner -----------------

test_that("1e unit mode: ORIS homotopy (start 2) meets the targets at 3 and 5 levels", {
  for (m in c("oris", "oris_soft")) for (lv in c(3L, 5L)) {
    o <- .run1e(m, homotopy_levels = lv, homotopy_start_factor = 2)
    # ORIS leaves sum(w) within its 1e-8 convergence band of n (measured: -2.6e-8 at 3 levels)
    .expect_1e_met(o, m, zero_at = 0, sum_tol = 1e-7)
    expect_identical(as.integer(o$r$homotopy_levels_used), lv, label = paste(m, lv))
  }
})

test_that("raw max_weight = Inf reaches preentry as Inf, not as the 1e300 sentinel", {
  df <- data.frame(g = factor(c("x", "x", "y", "y")))
  for (m in c("raking", "oris")) for (mode in c("cell", "unit"))
    expect_error(suppressWarnings(harvest(df, list(g = c(x = .5, y = .5)), method = m,
                   bounds_mode = mode, design_weights = rep(1, 4), max_weight = Inf,
                   min_weight = 1e301, max_iterations = 500L, attach_weights = FALSE)),
                 "sum\\(L_c\\)", label = paste(m, mode))
})

# ---------------------------------------------------------------------------
# GH1-F13 (leafblower-hbjr): the status-0 gate on the returned weights reads the
# solver's real last weight change for metric l1_weight, never a default 0. A solver
# that does not track that change judges the metric as max_err and reports max_err.
# ---------------------------------------------------------------------------

.f13 <- function(m, conv, cap = 5, it = 500L, f = .skewed(), ...) {
  w <- suppressWarnings(harvest(f$df, f$tg, method = m, bounds_mode = "cell",
         design_weights = f$d, max_weight = cap, min_weight = 0, max_iterations = it,
         convergence = conv, attach_weights = FALSE, ...))
  attr(w, "result")
}
.f13_pct <- list(pct = 1e-3)
.f13_l1  <- list(metric = "l1_weight", rule = "threshold", tol = 1e-6)

test_that("F13 gate: status 0 needs the last weight change under the tolerance", {
  for (m in c("oris", "oris_soft")) {
    # GH #1 T4b: after 10 sweeps the smallest change of one sweep is above the tolerance,
    # after 500 it is below, on the final level too.
    r <- .f13(m, .f13_pct, 2, 10L)
    expect_identical(r$status, 4L, label = m)
    expect_gt(r$l1_weight_change, 1e-6, label = m)
    r3 <- .f13(m, .f13_pct, 2, homotopy_levels = 3L)
    expect_identical(as.integer(r3$homotopy_levels_used), 3L, label = m)
    expect_identical(r3$status, 0L, label = paste(m, "3 levels"))
    expect_lt(r3$l1_weight_change, 1e-6, label = paste(m, "3 levels"))
  }
  expect_identical(.f13("greg", .f13_l1)$status, 5L)
  r <- .f13("auto", .f13_pct, 2, 10L)
  expect_identical(r$status, 4L)
  expect_identical(r$algorithm_used, "oris")
})

test_that("F13 gate guards: a real l1 below the tolerance stays status 0", {
  r <- .f13("sinkhorn", .f13_pct, 2)
  expect_identical(r$status, 0L); expect_lt(r$l1_weight_change, 1e-6)
  for (m in c("raking", "oris", "newton_kl")) expect_identical(.f13(m, .f13_l1)$status, 0L, label = m)
  expect_identical(.f13("raking", .f13_l1, 2)$status, 5L)
  for (m in c("oris", "sinkhorn")) expect_identical(.f13(m, .f13_l1, 2)$status, 0L, label = m)
  r <- .f13("auto", .f13_l1)
  expect_identical(r$status, 0L); expect_identical(r$algorithm_used, "oris")
})

test_that("F13 metadata: a solver without a weight-change tracker reports max_err", {
  for (m in c("greg", "newton_kl", "logit", "chebyshev", "greenkhorn"))
    expect_identical(.f13(m, .f13_l1)$convergence_used$metric, "max_err", label = m)
  r <- .f13("logit", .f13_l1, 6, 2L)  # not converged
  expect_identical(r$status, 4L)
  expect_identical(r$convergence_used$metric, "max_err")
  r <- .f13("auto", .f13_l1, 5, 8L)  # AUTO retry through newton_kl
  expect_identical(r$algorithm_used, "newton_kl"); expect_identical(r$status, 0L)
  expect_identical(r$convergence_used$metric, "max_err")
  expect_lt(r$max_error, 1e-6)
})

test_that("F13 chebyshev warm start keeps the requested metric", {
  # The warm start (ORIS) runs on l1_weight, the IPM on max_err, so the weights differ
  # from a run that asks for max_err throughout. Compare weights, not best_iter: the
  # IPM's best_iter moves with the compiler's -O level.
  f <- .skewed()
  wts <- function(metric) as.numeric(suppressWarnings(harvest(f$df, f$tg, method = "chebyshev",
    bounds_mode = "cell", design_weights = f$d, max_weight = 3, min_weight = 0,
    max_iterations = 500L, convergence = list(metric = metric, rule = "plateau", pct = 1e-3),
    attach_weights = FALSE)))
  expect_gt(max(abs(wts("l1_weight") - wts("max_err"))), 0.1)
})

test_that("F13 flat raking scores and keeps its best iterate on the real change", {
  # one check iteration (iter == inner_max_iter): the change is the best error
  r <- .f13("raking", list(metric = "l1_weight", rule = "threshold", tol = 1e-12), 5, 1L, accelerate = FALSE)
  expect_identical(r$status, 4L)
  expect_equal(r$best_error, r$l1_weight_change, tolerance = 1e-12)
  # best at a non-final check
  r <- .f13("raking", .f13_l1, 5, 500L, accelerate = FALSE)
  expect_identical(r$status, 0L)
  expect_equal(r$best_error, r$l1_weight_change, tolerance = 1e-12)
  expect_identical(r$best_iter, r$iterations)
  # accelerated raking guards (already correct)
  r <- .f13("raking", list(metric = "l1_weight", rule = "threshold", tol = 1e-12), 5, 1L, accelerate = TRUE)
  expect_equal(r$best_error, r$l1_weight_change, tolerance = 1e-12)
  r <- .f13("raking", .f13_l1, 5, 500L, accelerate = TRUE)
  expect_identical(r$status, 0L); expect_identical(r$best_iter, r$iterations)
  expect_equal(r$best_error, r$l1_weight_change, tolerance = 1e-12)
})

test_that("F13 logit honors the configured tolerance as well as tol_abs", {
  r <- .f13("logit", list(rule = "threshold", pct = 1e-6, absolute = 1e-3, stop_when = "all"), 6)
  expect_identical(r$status, 0L); expect_lt(r$max_error, 1e-6)
  r <- .f13("logit", list(rule = "threshold", absolute = 1e-3), 6)   # guard: within its 1e-3
  expect_identical(r$status, 0L); expect_lt(r$max_error, 1e-3)
  r <- .f13("logit", list(metric = "l1_weight", rule = "threshold", tol = 1e-9), 5)  # guard
  expect_identical(r$status, 0L); expect_lt(r$max_error, 1e-9)
})

test_that("F13 invariant: status 0 implies the metric's tolerance on the returned weights", {
  tracked <- c("raking", "sinkhorn", "oris", "oris_soft")
  untracked <- c("greg", "newton_kl", "chebyshev", "greenkhorn", "logit")
  for (cap in c(2, 5)) for (cv in list(.f13_pct, .f13_l1)) for (m in c(tracked, untracked)) for (acc in c(FALSE, TRUE)) {
    if (m != "raking" && acc) next
    r <- tryCatch(if (m == "raking") .f13(m, cv, cap, accelerate = acc) else .f13(m, cv, cap),
                  error = function(e) NULL)
    if (is.null(r)) { expect_identical(m, "logit"); next }   # logit stops with an error at cap 2
    if (r$status != 0L) next
    lab <- sprintf("%s cap %g acc %s", m, cap, acc)
    if (m %in% tracked) expect_lt(r$l1_weight_change, 1e-6, label = lab)
    else expect_lt(r$max_error, 1e-6, label = lab)
  }
})

# --- accelerated raking judges, counts, adapts and publishes only the iterate it keeps ---

.f13_8 <- function(t = c(3/35, 3/7, 2/5)) {
  b <- function(s) factor(strsplit(s, "")[[1]])
  list(df = data.frame(a = b("01100000"), b = b("01100101"), c = b("01000101")),
       d = c(1, 2, 128, 128, 64, 16, 8, 512),
       tg = list(a = c("0" = 1 - t[1], "1" = t[1]), b = c("0" = 1 - t[2], "1" = t[2]),
                 c = c("0" = 1 - t[3], "1" = t[3])), f = NULL)
}
.f13_8run <- function(conv, it = 80L, ...) {
  f <- .f13_8()
  w <- suppressWarnings(harvest(f$df, f$tg, method = "raking", accelerate = TRUE,
         design_weights = f$d, min_weight = 0, max_weight = 100, bounds_mode = "cell",
         max_iterations = it, convergence = conv, attach_weights = FALSE, ...))
  list(w = as.numeric(w), r = attr(w, "result"), f = f)
}
# Independent: cell masses over the distinct (a, b, c) patterns; L1 change per observation.
.cell_l1 <- function(w1, w0, f) {
  key <- do.call(paste, c(lapply(f$df, as.character), sep = "|"))
  sum(abs(tapply(w1, key, sum) - tapply(w0, key, sum))) / length(w1)
}
.mean_resid <- function(w, f) {
  mean(vapply(names(f$tg), function(v) {
    sh <- tapply(w, f$df[[v]], sum)[names(f$tg[[v]])] / sum(w)
    max(abs(sh - f$tg[[v]]))
  }, 0))
}
.t1c <- list(metric = "l1_weight", rule = "improvement", pct = 0.165, absolute = 0.0034, stop_when = "all")
.t2c <- .f13_l1

test_that("F13 SRAA T1/T2: a reverted step is dropped, not judged", {
  w12 <- .f13_8run(.t2c, 12L)$w
  for (cv in list(.t1c, .t2c)) {
    o <- .f13_8run(cv)
    expect_identical(o$r$status, 5L)
    expect_identical(o$r$iterations, 13L)
    expect_equal(o$r$l1_weight_change, 0.0017744451, tolerance = 1e-6)
    expect_equal(o$r$l1_weight_change, .cell_l1(o$w, w12, o$f), tolerance = 1e-6)
  }
})

test_that("F13 SRAA Tterm: a budget exit right after a revert publishes the restored iterate", {
  o12 <- .f13_8run(.t2c, 12L); w11 <- .f13_8run(.t2c, 11L)$w
  expect_identical(o12$r$status, 4L); expect_identical(o12$r$iterations, 12L)
  expect_equal(o12$r$l1_weight_change, .cell_l1(o12$w, w11, o12$f), tolerance = 1e-6)
  expect_equal(o12$r$l1_weight_change, 0.009281860848, tolerance = 1e-6)
})

test_that("F13 SRAA T3: best_error pairs with the kept weights after an AA rejection", {
  o <- .f13_8run(list(metric = "mean_err", rule = "plateau", tol = 1e-3), 200L)
  r <- o$r
  expect_identical(r$status, 0L)
  expect_lt(r$best_iter, r$iterations)
  expect_lt(.mean_resid(o$w, o$f), 1e-12)
  expect_lt(abs(r$best_error - .mean_resid(r$best_weights, o$f)), 1e-12)
})

test_that("F13 SRAA: adaptive SOR adapts from the kept sweeps only", {
  o <- .f13_8run(.t1c, sor = list(auto = TRUE))      # Tsor_rej
  expect_identical(o$r$status, 5L); expect_identical(o$r$iterations, 13L)
  expect_equal(o$r$l1_weight_change, 0.002163383735, tolerance = 1e-6)
  o <- .f13_8run(.t2c, sor = list(auto = TRUE))      # Tsor_rev
  expect_identical(o$r$status, 5L); expect_identical(o$r$iterations, 71L)
  expect_identical(o$r$best_iter, 64L)
  expect_equal(o$r$l1_weight_change, 0.001669160874, tolerance = 1e-6)
})

test_that("F13 SRAA guards: nothing discarded, nothing changes", {
  o <- .f13_8run(list(metric = "max_err", rule = "threshold", tol = 1e-9))
  expect_identical(o$r$status, 5L); expect_identical(o$r$iterations, 8L)
  expect_identical(o$r$best_iter, 1L)
  expect_equal(o$r$best_error, 0.038102793, tolerance = 1e-6)
  r <- .f13("raking", .f13_l1, 5, 500L, accelerate = TRUE)
  expect_identical(r$iterations, 12L)
  expect_equal(r$best_error, 4.9562e-08, tolerance = 1e-4)
  r <- .f13("raking", list(metric = "l1_weight", rule = "threshold", tol = 1e-12), 5, 1L, accelerate = TRUE)
  expect_equal(r$best_error, 0.7075, tolerance = 1e-4)
})

# --- GH1-F27: the shared absolute bound (helper-gh1-fixtures.R) ---
test_that(".expect_resid is blind to 1 ulp and sensitive to a 1e-6 error", {
  expect_success(.expect_resid(3.371215e-07 + 5.551e-17, 3.371215e-07))   # newton_kl, rel 1.6e-10
  expect_failure(.expect_resid(3.4e-7 + 1e-6, 3.4e-7))
  expect_success(.expect_resid(0, 9e-12))   # inside the bound
  expect_failure(.expect_resid(0, 2e-11))   # outside the bound
})
