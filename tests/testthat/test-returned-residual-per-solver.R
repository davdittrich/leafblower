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
    expect_equal(r$max_error, .returned_resid(as.numeric(w), df, tg, m), tolerance = 1e-10)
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
    expect_equal(o$r$max_error, .returned_resid(o$w, o$f$df, o$f$tg, m), tolerance = 1e-10, label = m)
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
  expect_equal(o$r$max_error, .returned_resid(o$w, o$f$df, o$f$tg, "greenkhorn"), tolerance = 1e-10)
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
    expect_true(r$status %in% c(5L, 1L), label = paste(m, "status"))
    expect_lte(max(w), 1.5 + 1e-9, label = m)
    expect_equal(as.numeric(w)[2], 0, label = m)
    expect_equal(r$max_error, .returned_resid(as.numeric(w), df, tg, m), tolerance = 1e-10, label = m)
  }
})

# --- homotopy: each level refills the box through the owner -----------------

test_that("1e unit mode: ORIS homotopy (start 2, end 1) meets the targets at 3 and 5 levels", {
  for (m in c("oris", "oris_soft")) for (lv in c(3L, 5L)) {
    o <- .run1e(m, homotopy_levels = lv, homotopy_start_factor = 2, homotopy_end_factor = 1)
    # ORIS leaves sum(w) within its 1e-8 convergence band of n (measured: -2.6e-8 at 3 levels)
    .expect_1e_met(o, m, zero_at = 0, sum_tol = 1e-7)
    expect_identical(as.integer(o$r$homotopy_levels_used), lv, label = paste(m, lv))
  }
})

# --- bit-identity guard (7.3): references from an unchanged af49888 build ----
# The case list and the runner live here; data-raw/unit-box-guard.R evals these
# top-level definitions (not the test_that blocks) to make the reference.

.guard_cases <- function() {
  cases <- list()
  add <- function(name, df, tg, d, cap, lo, modes, methods = .methods)
    for (mode in modes)
      cases[[sprintf("%s|cap%g|%s", name, cap, mode)]] <<-
        list(df = df, tg = tg, d = d, cap = cap, lo = lo, mode = mode, methods = methods)
  both <- c("cell", "unit")
  f <- .skewed()
  for (cap in c(4, 2)) add("s2c", f$df, f$tg, f$d, cap, 0, both)
  set.seed(5); n <- 400
  d1 <- data.frame(a = factor(sample(c("1", "2", "3"), n, replace = TRUE)),
                   b = factor(sample(c("1", "2"), n, replace = TRUE)))
  add("d1", d1, list(a = c("1" = 0.4, "2" = 0.4, "3" = 0.2), b = c("1" = 0.6, "2" = 0.4)),
      NULL, 5, 0.2, both)
  set.seed(42)
  pf <- data.frame(a = factor(sample(c("x", "y", "z"), 300, replace = TRUE)),
                   b = factor(sample(c("p", "q"), 300, replace = TRUE)))
  for (cap in c(1.5, 5))
    add("parity", pf, list(a = c(x = .3, y = .3, z = .4), b = c(p = .5, q = .5)),
        1 + (seq_len(300) %% 3), cap, 0, both)
  e <- .fix1e(); dpos <- e$d; dpos[dpos == 0] <- 1
  for (cap in c(3, 2.2)) {
    add("1e-pos", e$df, e$tg, dpos, cap, 0, both)
    add("1e-mixed", e$df, e$tg, e$d, cap, 0, "cell")
  }
  add("raw-inf", data.frame(g = factor(c("x", "x", "y", "y"))), list(g = c(x = .5, y = .5)),
      rep(1, 4), Inf, 1e301, both, c("raking", "oris"))
  cases
}

.guard_run <- function(cs, m) tryCatch({
  w <- suppressWarnings(harvest(cs$df, cs$tg, method = m, bounds_mode = cs$mode,
         design_weights = cs$d, max_weight = cs$cap, min_weight = cs$lo,
         max_iterations = 500L, attach_weights = FALSE))
  r <- attr(w, "result")
  list(kind = "ok", weights = as.numeric(w), status = r$status, iterations = r$iterations)
}, error = function(e) list(kind = "error", message = conditionMessage(e)))

test_that("unit-box guard: cell mode and all-positive input are identical() to af49888", {
  ref <- readRDS(testthat::test_path("fixtures", "unit_box_guard_af49888.rds"))
  cases <- .guard_cases()
  expect_identical(names(ref), names(cases))
  for (nm in names(cases)) for (m in cases[[nm]]$methods)
    expect_identical(.guard_run(cases[[nm]], m), ref[[nm]][[m]], label = paste(nm, m))
  # the raw max_weight = Inf reaches preentry as Inf, not as the 1e300 sentinel
  for (nm in grep("^raw-inf", names(cases), value = TRUE))
    expect_match(ref[[nm]][["raking"]]$message, "sum\\(L_c\\)", label = nm)
})
