# GH1-F6 (leafblower-xlef): every exit expands the solved cell masses to rows through one exact
# owner (lbw::expand_obs), so tiny and subnormal design weights give finite weights that carry the
# solved masses, and a run that returns a non-finite weight fails with status 1.
# Answers are exact: they follow from the targets, the bounds and proportionality to the design.

U0 <- 2^-1074
F6_METHODS <- c("oris", "raking", "sinkhorn", "greg", "newton_kl", "greenkhorn",
                "chebyshev", "logit", "auto")
F6_FINALIZING <- c("oris", "raking", "sinkhorn", "chebyshev", "greenkhorn", "greg", "logit")

f6_two <- function(a, b, d, tg, ...)
  list(df = data.frame(a = factor(a), b = factor(b)), d = d, tg = tg, args = list(...))
f6_one <- function(a, d, tg, ...) list(df = data.frame(a = factor(a)), d = d, tg = tg, args = list(...))
.a400 <- rep(c("x", "y"), each = 200); .b400 <- rep(c("p", "q"), times = 200)
.half2 <- list(a = c(x = .5, y = .5), b = c(p = .5, q = .5))

f6_fx <- list(
  F  = f6_two(.a400, .b400, rep(c(1, 1e-320), each = 200), .half2, min_weight = .1, max_weight = 5),
  F0 = f6_two(.a400, .b400, rep(c(1, 1e-320), each = 200), .half2, min_weight = 0, max_weight = 5),
  G  = f6_two(.a400, .b400, rep(c(1, 1e-13), each = 200), .half2, min_weight = 0, max_weight = 5),
  N  = f6_one(rep(c("x", "y"), c(10, 1)), c(rep(1.1, 9), U0, 1.1), list(a = c(x = .5, y = .5)),
              min_weight = 0, max_weight = 100),
  Q  = f6_one(factor(c("p", "q", NA, NA), levels = c("p", "q")), c(1e-310, 1e-310, 2, 2),
              list(a = c(p = .5, q = .5))),
  U  = f6_one(c("x", "x", "y", "y"), c(3.75, U0, .125, .125), list(a = c(x = .375, y = .625)),
              min_weight = 0, max_weight = 1.25, bounds_mode = "unit"),
  U2 = f6_one(c("x", "x", "y", "y"), c(U0, 3.98, .01, .01), list(a = c(x = .46875, y = .53125)),
              min_weight = 0, max_weight = 1.125, bounds_mode = "unit"),
  CL = f6_one(c("x", "x", "y", "y", "y"), c(1.5, .5, 1, 1, 1), list(a = c(x = .56, y = .44)),
              min_weight = 0, max_weight = 1.5, bounds_mode = "unit"),
  M  = f6_one(c("x", "y", "z", "z"), c(U0, U0, 2, 2), list(a = c(x = .25, y = .25, z = .5)),
              min_weight = 0, max_weight = 5),
  E  = f6_one(c("x", "y", "y", "y"), c(U0, 1, 1, 1), list(a = c(x = .25, y = .75)),
              min_weight = 0, max_weight = 5),
  GR = f6_one(c("x", "x", "y", "y"), c(U0, 0, 2, 2), list(a = c(x = .5, y = .5)),
              min_weight = .1, max_weight = 5),
  N5 = f6_one(rep(c("x", "y"), each = 10), c(0, 0, rep(1, 18)), list(a = c(x = .5, y = .5)),
              min_weight = .5, max_weight = 5),
  Z  = f6_two(.a400, .b400, NULL, list(a = c(x = 0, y = 1), b = c(p = .3, q = .7)),
              min_weight = .1, max_weight = 5, max_iterations = 300),
  T  = f6_one(c("x", "y"), NULL, list(a = c(x = 1e-310, y = 1)), min_weight = 0, max_weight = 1.5),
  # a zero-target cell whose start mass lies is tiny
  ZB = f6_one(c("x", "y"), c(2^-60, 2), list(a = c(x = 0, y = 1)), min_weight = 0, max_weight = 3),
  R28 = local({
    lv <- sprintf("c%02d", 0:63); t <- c(2^-1028, rep(2^-20, 62)); t <- c(t, 1 - sum(t))
    f6_one(factor(lv, levels = lv), NULL, list(a = stats::setNames(t, lv)), min_weight = 0, max_weight = 1.5)
  }),
  # F10's S5 at design mass 1e-310
  S5 = f6_two(c("a1", "a1", "a2", "a2"), c("b1", "b2", "b1", "b2"), c(1e-310, 4/3, 4/3, 4/3),
              list(a = c(a1 = .6, a2 = .4), b = c(b1 = .5, b2 = .5)), min_weight = 0, max_weight = 1.3,
              max_iterations = 5000, convergence = list(metric = "max_err", rule = "threshold", absolute = 1e-9))
)
f6_fx$Z0 <- f6_fx$Z; f6_fx$Z0$args$min_weight <- 0
f6_big <- function(n_y, tx) { # one or two margins on 60000 x rows and n_y y rows (no design)
  a <- rep(c("x", "y"), c(60000, n_y)); tol <- list(metric = "max_err", rule = "threshold", tol = 1e-12)
  if (tx < 1e-100) return(f6_one(a, NULL, list(a = c(x = tx, y = 1 - tx)), method = "oris",
                                 min_weight = .95, max_weight = 5, convergence = tol))
  b <- c(rep(c("p", "q"), 30000), rep("q", n_y))
  f6_two(a, b, NULL, list(a = c(x = tx, y = 1 - tx), b = c(p = .4, q = .6)), method = "oris",
         min_weight = .95, max_weight = 5, convergence = tol)
}

f6_run <- function(fx, method, ...) {
  args <- utils::modifyList(fx$args, list(...))
  args <- utils::modifyList(list(data = fx$df, target = fx$tg, method = method, attach_weights = FALSE), args)
  if (!is.null(fx$d)) args$design_weights <- fx$d
  w <- suppressWarnings(do.call(harvest, args))
  c(list(w = as.numeric(w)), attr(w, "result"))
}

F6_BM <- c("cell", "unit")
nonfin <- function(x) sum(!is.finite(x))

test_that("no method returns a non-finite weight or best weight on tiny and subnormal design cells", {
  for (f in c("F", "F0", "M", "E", "GR")) for (m in F6_METHODS) for (bm in F6_BM) {
    r <- f6_run(f6_fx[[f]], m, bounds_mode = bm)
    expect_identical(nonfin(r$w), 0L, label = paste(f, m, bm, "non-finite weights"))
    expect_identical(nonfin(r$best_weights), 0L, label = paste(f, m, bm, "non-finite best_weights"))
  }
})

test_that("oris keeps mass on a subnormal cell with a positive floor (F)", {
  y <- .a400 == "y"
  for (m in c("oris", "auto")) for (bm in F6_BM) {
    r <- f6_run(f6_fx$F, m, bounds_mode = bm)
    expect_true(all(is.finite(r$w)) && all(r$w[y] > 0), label = paste(m, bm))
  }
  m <- "oris"
  for (bm in F6_BM) {
    r <- f6_run(f6_fx$F, m, bounds_mode = bm, convergence = list(metric = "max_err", rule = "threshold", absolute = .6))
    expect_true(r$status != 0L || all(is.finite(r$w)), label = paste(m, bm, "status 0 with finite weights"))
  }
})

test_that("a design cell below 1e-10 carries its solved mass (G)", {
  for (m in c("raking", "sinkhorn", "chebyshev")) {
    r <- f6_run(f6_fx$G, m)
    expect_identical(r$status, 0L, label = m)
    expect_lte(r$max_error, 1e-8, label = m)
    expect_lte(max(abs(r$w - 1)), 1e-8, label = m)
  }
})

test_that("greenkhorn reports the residual of the weights it returns (F)", {
  expect_lte(f6_run(f6_fx$F, "greenkhorn")$max_error, 1e-12)
})

test_that("a supported row of design weight 2^-1074 is not lost (N)", {
  for (m in F6_METHODS) expect_identical(f6_run(f6_fx$N, m)$w[10], U0, label = m)
})

test_that("raking's KL objective counts the mass of subnormal cells (F)", {
  fx <- f6_fx$F
  r <- f6_run(fx, "raking")
  g <- interaction(.a400, .b400)
  X <- tapply(r$best_weights, g, sum); D <- tapply(fx$d * 400 / sum(fx$d), g, sum)
  expect_equal(r$convergence_used$solver_objective, sum(X * (log(X) - log(D))) / 400, tolerance = 1e-10)
})

test_that("no category loses its mass on a capped fit (L, V)", {
  runs <- list(L = list(f6_big(20000, .99), 300), L10 = list(f6_big(10000, .99), 300),
               V = list(f6_big(20000, 4e-155), 50))
  for (i in names(runs)) {
    fx <- runs[[i]][[1]]
    w <- f6_run(fx, "oris", max_iterations = runs[[i]][[2]])$w
    for (v in names(fx$df)) expect_gt(min(tapply(w, fx$df[[v]], sum)), 0, label = paste(i, v))
  }
})

test_that("a capped cell of design mass 1e-310 leaves finite oris weights (S5)", {
  # The status and the target fit of S5 belong to GH1-F10 (leafblower-aa17).
  r <- f6_run(f6_fx$S5, "oris")
  expect_identical(nonfin(r$w), 0L)
  expect_equal(sum(r$w), 4, tolerance = 1e-12)
})

test_that("newton_kl lifts a subnormal non-NA total to its target (Q)", {
  r <- f6_run(f6_fx$Q, "newton_kl")
  expect_identical(r$status, 0L)
  expect_lt(r$max_error, 1e-6)
})

test_that("a binding unit cell fills from the design weights onto its scaled mass (U, U2)", {
  want <- list(U = c(1.25, .25), U2 = c(.75, 1.125, 1.0625, 1.0625))
  for (f in names(want)) for (m in F6_FINALIZING) {
    r <- f6_run(f6_fx[[f]], m); lab <- paste(f, m)
    expect_identical(r$status, 0L, label = lab)
    expect_lte(r$max_error, if (f == "U") 1e-6 else 1e-5, label = lab)
    expect_lte(max(abs(r$w[seq_along(want[[f]])] - want[[f]])), 1e-5, label = lab)
  }
})

test_that("n_bounds_clamped counts rows moved to a bound, against the expanded weights", {
  r <- f6_run(f6_fx$CL, "raking")
  expect_lte(max(abs(r$w - c(1.5, 1.3, rep(2.2 / 3, 3)))), 1e-12)
  expect_identical(as.integer(r$n_bounds_clamped), 1L)
})

test_that("cells of design mass 2^-1074 reach their targets (M, E)", {
  for (bm in F6_BM) {
    for (m in c("raking")) {
      r <- f6_run(f6_fx$M, m, bounds_mode = bm)
      expect_identical(r$status, 0L, label = paste("M", m, bm))
      expect_lte(max(abs(r$w - 1)), 1e-12, label = paste("M", m, bm))
    }
    for (m in c("raking", "chebyshev")) {
      r <- f6_run(f6_fx$E, m, bounds_mode = bm, convergence = list(metric = "max_err", absolute = 1e-9))
      expect_identical(r$status, 0L, label = paste("E", m, bm))
      expect_lte(max(abs(r$w - 1)), 1e-8, label = paste("E", m, bm))
    }
  }
})

test_that("oris holds a zero-target category at the lower bound (Z, Z0, ZB)", {
  x <- .a400 == "x"; p <- .b400 == "p"
  m <- "oris"
  r <- f6_run(f6_fx$Z, m)
  expect_lte(max(abs(r$w[x] - .1)), 1e-12, label = "Z")
  expect_lte(abs(sum(r$w[p]) / sum(r$w) - .3), 1e-3, label = "Z b share")
  r <- f6_run(f6_fx$Z0, m)
  expect_identical(r$w[x], rep(0, 200), label = "Z0")
  expect_identical(r$status, 0L, label = "Z0")
  r <- f6_run(f6_fx$ZB, m)
  expect_identical(r$w[1], 0, label = "ZB")
})

test_that("oris fits targets with a subnormal share within the cap (T)", {
  r <- f6_run(f6_fx$T, "oris", convergence = list(metric = "max_err"))
  expect_lte(abs(r$max_error - .25), 1e-12)
  expect_lte(max(abs(r$w - c(.5, 1.5))), 1e-12)
})

test_that("oris keeps a cell mass below exp(-700) exact (R28)", {
  # GH1-F72. No cap binds on the first two cells, so their weights keep the ratio of their targets.
  w <- f6_run(f6_fx$R28, "oris", convergence = list(metric = "max_err"))$w
  expect_lte(abs(w[1] / 2^-1008 / w[2] - 1), 1e-11)
  expect_equal(w[1] / 3.674961e-304, 1, tolerance = 1e-6)
})

test_that("oris fits exactly with a zero-target category and min_weight 0 (D2p)", {
  fx <- c(gh1_d2p(), list(args = list(min_weight = 0, max_weight = 50)))
  m <- "oris"
  # max_err: a max_error of 1e-11 changes marginal_kl by about 1e-22, which cannot rank sweeps.
  r <- f6_run(fx, m, convergence = list(metric = "max_err"))
  expect_identical(r$status, 0L)
  expect_lte(r$max_error, 1e-15)
})

test_that("newton_kl does not count rows of design weight 0 as bound violations (N5)", {
  for (bm in F6_BM) {
    r <- f6_run(f6_fx$N5, "newton_kl", bounds_mode = bm)
    expect_identical(r$status, 0L, label = bm)
    expect_lte(r$max_error, 1e-6, label = bm)
  }
})

test_that("greg meets its targets with a cell of a tiny and a zero design row (GR)", {
  expect_lte(max(abs(f6_run(f6_fx$GR, "greg")$w - c(2, 0, 1, 1))), 1e-8)
})

test_that("chebyshev returns no negative or NaN weight when its iterate drifts past a bound", {
  # When the caps are too low for the targets, a cell mass of the iterate can end near -1e-14.
  # Which input shows it depends on the last bits, so the test reads many random ones.
  bad <- 0L; runs <- 0L
  for (seed in 1:400) {
    set.seed(seed)
    p <- round(prop.table(rexp(3)), 2); p[3] <- 1 - p[1] - p[2]; q <- round(runif(1), 2)
    if (any(p < 0)) next
    a <- factor(c(1:3, sample(3, 5, TRUE)), levels = 1:3); b <- factor(c(1:2, sample(2, 6, TRUE)), levels = 1:2)
    fx <- f6_two(a, b, NULL, list(a = stats::setNames(p, 1:3), b = c("1" = q, "2" = 1 - q)),
                 min_weight = 0, max_weight = 2)
    for (bm in F6_BM) {
      w <- f6_run(fx, "chebyshev", bounds_mode = bm)$w
      runs <- runs + 1L; bad <- bad + !(all(is.finite(w)) && all(w >= 0))
    }
  }
  expect_gt(runs, 400L)
  expect_identical(bad, 0L)
})

test_that("harvest() warns with the core's text when weights are not finite", {
  ns <- asNamespace("leafblower")
  stmt <- quote(calib_result <- raw$result)
  k <- which(vapply(as.list(body(ns$harvest)), identical, NA, stmt))
  expect_length(k, 1L)
  stub <- function(msg) {
    suppressMessages(trace("harvest", where = ns, at = k + 1L, print = FALSE,
      tracer = bquote({ calib_result$status <- 1L; calib_result$message <- .(msg) })))
    on.exit(suppressMessages(untrace("harvest", where = ns)))
    ns$harvest(f6_fx$F$df, .half2, method = "raking")
  }
  expect_warning(
    stub(paste("non-finite weights: 0 of 400 returned weights and 3 of 400 best_weights are NaN or Inf;",
               "they are not valid calibration weights")),
    "leafblower: non-finite weights: 0 of 400 returned weights and 3 of 400 best_weights", fixed = TRUE)
})

# The first row has the design weight 2^-1074 and a missing value. Without it no weights meet the targets.
f6_fx$NAS <- list(df = data.frame(a = c("1", "0", "0", "0", "1", "0", "0"), b = c(NA, "2", "2", "2", "1", "1", "0"),
                                  c = c("1", "0", "1", "0", "0", "0", "1")),
                  d = c(U0, c(1, 2, 2, .01, 2, 1) * 7 / 8.01),
                  tg = list(a = c("0" = 0, "1" = 1), b = c("0" = 0, "1" = 1, "2" = 0), c = c("0" = .8199, "1" = .1801)),
                  args = list(max_weight = 7, max_iterations = 300))
f6_fx$NAR <- list(df = data.frame(a = c(NA, "2", "1", "0", "0", "1", "2"), b = c("1", "0", "1", "0", "0", "1", "0"),
                                  c = c("2", "0", "0", "2", "0", "1", "1")),
                  d = c(U0, 1.1667, 2.3333, .5833, 1.1667, 1.1667, .5833),
                  tg = list(a = c("0" = .2593, "1" = .3059, "2" = .4348), b = c("0" = .6724, "1" = .3276),
                            c = c("0" = .6732, "1" = .2591, "2" = .0677)),
                  args = list(max_weight = 5, max_iterations = 300))

test_that("a mass that rounds to 0 in a step grows again, in a margin with missing rows (NAS, NAR)", {
  for (bm in F6_BM) for (f in c("NAS", "NAR")) {
    r <- f6_run(f6_fx[[f]], c(NAS = "sinkhorn", NAR = "raking")[[f]], bounds_mode = bm)
    expect_identical(r$status, 0L, label = paste(f, bm))
    expect_gt(r$w[1], .1, label = paste(f, bm))
  }
})
