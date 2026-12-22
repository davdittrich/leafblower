# GH1-F20 (leafblower-5gyp.22): every solver returns weights whose total is n in both bounds
# modes, or stops with status 2. Mirror: python/leafblower/test_returned_total.py.

.f20_methods <- c("raking", "greenkhorn", "sinkhorn", "chebyshev", "logit", "newton_kl",
                  "greg", "oris", "oris_soft")
.f20_modes <- c("cell", "unit")

.f20_run <- function(df, tg, m, mode, ..., max_weight = 1.5) suppressWarnings(
  harvest(df, tg, method = m, bounds_mode = mode, max_weight = max_weight, attach_weights = FALSE, ...))
.f20_status <- function(w) attr(w, "result")$status

# One margin a with rows x, z (, z) and no fit: the target of z is 0.
.f20_a <- function(...) data.frame(a = factor(c(...), levels = c("x", "z")))

test_that("T1: a feasible unit-mode 2x2 table with unequal design keeps total n, all nine methods", {
  df <- data.frame(A = factor(c("a1", "a1", "a2", "a2")), B = factor(c("b1", "b2", "b1", "b2")))
  tg <- list(A = c(a1 = .625, a2 = .375), B = c(b1 = .625, b2 = .375))
  for (m in .f20_methods)
    .expect_total_n(.f20_run(df, tg, m, "unit", design_weights = c(2.5, .375, .375, .75)), 4, m)
})

test_that("T2: a zero-target cell beside full cells takes the rest of n; no run claims success", {
  tg <- list(m1 = c(zero = 0, one = 1), m2 = c(zero = 0, one = 1))
  df <- list(b = data.frame(m1 = c("zero", "one", "one", NA), m2 = c("one", "zero", "one", NA)),
             b1 = data.frame(m1 = c("zero", "one", "one", "one"), m2 = c("one", "zero", "one", "one")))
  for (f in names(df)) for (mode in .f20_modes) for (m in .f20_methods) {
    lab <- paste(f, m, mode)
    w <- tryCatch(.f20_run(df[[f]], tg, m, mode), error = function(e) NULL)
    if (is.null(w)) next
    .expect_total_n(w, 4, lab)
    expect_false(.f20_status(w) == 0L, label = lab)
  }
})

test_that("T3: zero-target rows share what the capped row cannot hold", {
  for (mode in .f20_modes) for (m in c("oris", "oris_soft", "raking", "sinkhorn", "greenkhorn")) {
    w <- .f20_run(.f20_a("x", "z", "z"), list(a = c(x = 1, z = 0)), m, mode, max_weight = 2)
    lab <- paste(m, mode)
    # x at its cap 2; the remaining 1 goes to the two z rows by design weight.
    expect_equal(as.numeric(w), c(2, .5, .5), tolerance = 1e-12, label = lab)
    # oris and oris_soft: 6 = the best candidate misses the tolerance; the others stall.
    expect_identical(.f20_status(w), if (m %in% c("oris", "oris_soft")) 6L else 5L, label = lab)
  }
})

test_that("T4 (GH1-F24): a zero-target row sits at min_weight, not below it", {
  for (mode in .f20_modes) for (m in c("oris", "raking")) {
    w <- .f20_run(.f20_a("x", "z"), list(a = c(x = 1, z = 0)), m, mode, max_weight = Inf, min_weight = .2)
    expect_equal(as.numeric(w), c(1.8, .2), tolerance = 1e-12, label = paste(m, mode))
    expect_false(.f20_status(w) == 0L, label = paste(m, mode))
  }
})

test_that("T5: a cap below the target share keeps total n in unit mode", {
  for (m in c("raking", "oris", "greenkhorn", "chebyshev"))
    .expect_total_n(.f20_run(.f20_a("x", "z", "z"), list(a = c(x = .9, z = .1)), m, "unit",
                             max_weight = 2), 3, m)
})

test_that("T6: a capacity 3e-7 below n stops at entry, both modes, all nine methods", {
  df <- data.frame(a = factor(c("x", "y", "y")))
  for (mode in .f20_modes) for (m in .f20_methods)
    expect_error(.f20_run(df, list(a = c(x = 1 / 3, y = 2 / 3)), m, mode, max_weight = .9999999),
                 "sum\\(U_c\\)=2\\.9999997 < n=3", label = paste(m, mode))
})

test_that("infeasible random tables keep total n and the bounds in unit mode", {
  # Seed 19 at the base: raking 52.9 and oris 41.3 instead of 60.
  for (seed in c(19, 1:12)) {
    f <- withr::with_seed(seed, {
      df <- data.frame(a = factor(sample(letters[1:3], 60, TRUE)), b = factor(sample(letters[1:3], 60, TRUE)))
      z <- lapply(1:2, function(k) { z <- rexp(3) + .02; setNames(z / sum(z), letters[1:3]) })
      list(df = df, tg = setNames(z, c("a", "b")))
    })
    for (m in c("raking", "oris", "oris_soft", "greenkhorn", "sinkhorn", "greg")) {
      w <- .f20_run(f$df, f$tg, m, "unit", max_weight = 1.3, min_weight = 0,
                    convergence = list(metric = "marginal_kl", rule = "threshold", tol = 1e-10))
      .expect_total_n(w, 60, paste(m, seed))
      expect_lte(max(w), 1.3, label = paste(m, seed))
      # ORIS scores the exit that it returns: best_error is the metric of the returned weights.
      if (startsWith(m, "oris"))
        .expect_resid(attr(w, "result")$best_error, gh1_mkl_solver(as.numeric(w), f$df, f$tg), paste(m, seed))
    }
  }
})

test_that("a one-row-per-cell table without a fit keeps total 20 in unit mode", {
  j <- 0:19
  df <- data.frame(a = factor(j %% 5), b = factor(j %/% 5))
  tg <- list(a = setNames(c(.6, .1, .1, .1, .1), 0:4), b = setNames(rep(.25, 4), 0:3))
  for (m in setdiff(.f20_methods, "logit")) {  # logit stops: it proves that the margin is out of reach
    w <- .f20_run(df, tg, m, "unit", max_weight = 2, min_weight = 0)
    .expect_total_n(w, 20, m)
    expect_lte(max(w), 2 * (1 + 1e-9), label = m)
  }
})

test_that("a design weight far below the others keeps total n on a feasible unit table", {
  df <- data.frame(g = factor(c("x", "x", "y", "y")))
  for (m in .f20_methods) {
    w <- .f20_run(df, list(g = c(x = .375, y = .625)), m, "unit",
                  design_weights = c(3.75, 2^-1074, .125, .125), max_weight = 1.25)
    .expect_total_n(w, 4, m)
  }
})

test_that("a margin with one category returns total n", {
  .expect_total_n(.f20_run(data.frame(g = factor(rep("x", 4))), list(g = c(x = 1)), "newton_kl", "cell",
                           design_weights = rep(2, 4)), 4, "newton_kl")
})

test_that("T9: the validator rejects a returned or best-iterate total off n", {
  probe <- function(w, status_in, best_w = numeric(0), alg = 0L)
    .Call(getNativeSymbolInfo("C_lbw_metric_probe", "leafblower")$address, alg,
          list(c(0L, 0L, 1L, 1L), c(0L, 1L, 0L, 1L)), list(c(.5, .5), c(.5, .5)), w, 4,
          status_in, 1.5, best_w)
  bad <- rep(.9, 4); one <- rep(1, 4)
  expect_probe <- function(r, status, retry, message) {
    lab <- deparse(substitute(r))
    expect_identical(r$status, status, label = lab)
    expect_identical(r$auto_retry, retry, label = lab)
    if (nzchar(message)) expect_match(r$message, message, label = lab) else expect_identical(r$message, "", label = lab)
  }
  ret <- "returned weights sum to 3\\.6000000000000001, not n = 4"
  expect_probe(probe(bad, 5L), 2L, FALSE, ret)
  # AUTO retries on 1, 4 and 6, read before the total check changes the status.
  for (s in c(4L, 6L)) expect_probe(probe(bad, s), 2L, TRUE, ret)
  expect_probe(probe(c(1, 1, 1, 1 + 2^-50), 0L), 0L, FALSE, "")
  expect_probe(probe(c(1, 1, 1, 1 - 2.5e-14), 0L), 2L, FALSE, "returned weights sum to 3\\.99999999999997")
  expect_probe(probe(one, 1L, best_w = numeric(4)), 1L, TRUE, "")  # all zero: the "no best" sentinel
  expect_probe(probe(one, 0L, best_w = c(1, -1, 0, 0)), 2L, FALSE, "best-iterate weights sum to 0, not n = 4")
  expect_probe(probe(one, 0L, best_w = bad, alg = 9L), 2L, FALSE, ret)  # greenkhorn returns best_w
  expect_probe(probe(one, 0L, best_w = bad), 2L, FALSE, "best-iterate weights sum to 3\\.6000000000000001")
  expect_probe(probe(c(1, 1, 1, NaN), 0L), 1L, TRUE, "^non-finite weights:")
  expect_probe(probe(c(1e308, 1e308, 0, 0), 0L), 2L, FALSE, "sum to inf")
})

test_that("an overflow winner whose mass is too small to scale stops with its total", {
  # The base returned four weights of 1e-304 with status 1.
  withr::local_envvar(LBW_ORIS_FORCE_PATH = "log")
  df <- data.frame(a = factor(c("x", "x", "y", "y")), b = factor(c("p", "q", "p", "q")))
  expect_error(
    .f20_run(df, list(a = c(x = .7, y = .3), b = c(p = .4, q = .6)), "oris", "cell", max_weight = Inf,
             min_weight = 0, max_iterations = 50L, design_weights = 1:4, sor = list(omega = 4),
             convergence = list(metric = "max_err", rule = "threshold", tol = 1e-12)),
    "the returned weights sum to 3\\.9.*e-304, not n = 4")
})
