# GH1-F14 (leafblower-6g36): max_iterations alone caps every solver, and a run that spends it
# without meeting the tolerance returns status 4. Mirror:
# python/leafblower/test_budget_status_per_solver.py.

.f14_methods <- c("raking", "greenkhorn", "sinkhorn", "chebyshev", "logit", "newton_kl",
                  "greg", "oris", "oris_soft")

# Infeasible: category t of b occurs only with p.
.f14_P <- function() {
  i <- 0:59
  list(df = data.frame(a = factor(ifelse(i %% 10 < 6, "p", ifelse(i %% 10 < 9, "q", "r"))),
                       b = factor(ifelse(i %% 5 == 0, "t", "s"))),
       tg = list(a = c(p = .3, q = .4, r = .3), b = c(s = .5, t = .5)),
       d = 0.5 + ((7 * i) %% 11) / 4)
}
.f14_G <- function() list(
  df = data.frame(a = factor(rep(c("1", "2"), each = 50)), b = factor(rep(c("x", "y"), each = 50))),
  tg = list(a = c("1" = .5, "2" = .5), b = c(x = .8, y = .2)))
.f14_R20 <- function() {
  j <- 0:19
  list(df = data.frame(a = factor(j %% 5), b = factor(j %/% 5)),
       tg = list(a = setNames(c(.6, .1, .1, .1, .1), 0:4), b = setNames(rep(.25, 4), 0:3)))
}
.f14_F2 <- function() {
  i <- 0:59
  list(df = data.frame(a = factor(i %% 3), b = factor(i %% 4)),
       tg = list(a = setNames(c(.2, .3, .5), 0:2), b = setNames(c(.1, .2, .3, .4), 0:3)))
}
.f14_run <- function(f, method, B, ..., max_weight = 4,
                     convergence = list(absolute = 1e-12)) {
  w <- suppressWarnings(harvest(f$df, f$tg, method = method, max_iterations = B,
    max_weight = max_weight, min_weight = 0, design_weights = f[["d"]],
    convergence = convergence, attach_weights = FALSE, ...))
  attr(w, "result")
}
.f14_resid <- function(f, w) max(vapply(names(f$tg), function(m)
  max(abs(tapply(w, f$df[[m]], sum)[names(f$tg[[m]])] / sum(w) - f$tg[[m]])), 0))

test_that("T1: one allowed step is one step and status 4 in all nine methods", {
  f <- .f14_P()
  for (mode in c("cell", "unit")) for (m in .f14_methods) {
    r <- .f14_run(f, m, 1L, bounds_mode = mode)
    expect_identical(c(r$status, r$iterations), c(4L, 1L), label = paste(m, mode))
    expect_identical(r$convergence_used$convergence_reason, "budget", label = paste(m, mode))
  }
})

test_that("T2: no solver has a step cap of its own", {
  f <- .f14_P()
  r <- .f14_run(f, "logit", 60L)
  expect_identical(c(r$status, r$iterations), c(4L, 60L), label = "logit")
  r <- .f14_run(f, "chebyshev", 501L)
  expect_identical(c(r$status, r$iterations), c(4L, 501L), label = "chebyshev")
  for (mode in c("cell", "unit")) for (B in c(1L, 60L)) {
    r <- .f14_run(f, "greg", B, max_weight = 2, bounds_mode = mode)
    expect_identical(c(r$status, r$iterations), c(4L, B), label = paste("greg", mode, B))
  }
  for (B in 2:3) {
    r <- .f14_run(f, "newton_kl", B)
    expect_identical(c(r$status, r$iterations), c(4L, B), label = paste("newton_kl", B))
  }
})

test_that("T3: the oris warm start of chebyshev spends the same max_iterations", {
  f <- .f14_P()
  # GH1-F23: a budget that ends inside the warm start gives that run's own best weights.
  r <- .f14_run(f, "chebyshev", 1L)
  expect_equal(r$max_error, .f14_run(f, "oris", 1L)$max_error, tolerance = 1e-9)
  expect_lt(r$max_error, .f14_resid(f, f$d))
  for (B in c(1L, 2L, 5L, 6L, 60L)) for (L in c(1L, 2L)) {
    r <- .f14_run(f, "chebyshev", B, homotopy_levels = L)
    expect_identical(c(r$status, r$iterations), c(4L, B), label = paste("chebyshev", B, L))
  }
})

test_that("T4: accelerated runs never exceed max_iterations evaluations", {
  f <- .f14_R20()
  for (B in 1:10) {
    r <- .f14_run(f, "raking", B, accelerate = TRUE, max_weight = 1.5, convergence = list())
    expect_identical(c(r$status, r$iterations), c(4L, B), label = paste("raking", B))
  }
  f <- .f14_P()
  for (B in 1:12) {
    r <- .f14_run(f, "greenkhorn", B, accelerate = TRUE, max_weight = 20,
                  convergence = list(absolute = 1e-4))
    expect_identical(c(r$status, r$iterations), c(4L, B), label = paste("greenkhorn", B))
  }
})

test_that("T5: accelerated greenkhorn scores the step that spends the budget", {
  f <- .f14_F2()
  run <- function(B) .f14_run(f, "greenkhorn", B, accelerate = TRUE, max_weight = 20,
                              convergence = list(absolute = 1e-6))
  r <- run(6L)
  expect_identical(c(r$status, r$iterations), c(0L, 6L))
  expect_lt(r$max_error, 1e-6)
  expect_identical(run(5L)$status, 4L)
})

test_that("T6: greenkhorn returns 5 only when it stops before the budget", {
  run <- function(B) .f14_run(.f14_G(), "greenkhorn", B, max_weight = 5,
                              convergence = list(improvement = 1e-15))
  for (B in c(5L, 40L)) {
    r <- run(B)
    expect_identical(c(r$status, r$iterations), c(4L, B), label = paste("B", B))
  }
  r <- run(50L)
  expect_identical(c(r$status, r$iterations), c(5L, 40L))
  expect_identical(r$convergence_used$convergence_reason, "stall")
})

test_that("T7: a raking stall on the last allowed sweep is a spent budget", {
  run <- function(B) .f14_run(.f14_R20(), "raking", B, max_weight = 1.5, convergence = list())
  for (B in 49:50) expect_identical(run(B)$status, 4L, label = paste("B", B))
  r <- run(51L)
  expect_identical(c(r$status, r$iterations), c(5L, 50L))
})

test_that("T8: logit without progress on its one step returns 4", {
  df <- data.frame(a = factor(c("x", "y", "z", "z")))
  tg <- list(a = c(x = 0.485188010530083, y = 0.0871913373010638, z = 0.427620652168853))
  f <- list(df = df, tg = tg, d = c(3.91436618072739, 5.7399871128625, 0.422937395256525,
                                    0.555009022185958))
  expect_identical(.f14_run(f, "logit", 1L, max_weight = 2.15577411064878,
                            convergence = list(absolute = 1e-10))$status, 4L)
})

test_that("T12: the retry of AUTO after a last-sweep raking stall is never worse", {
  f <- .f14_R20()
  for (B in 49:50) {
    rk <- .f14_run(f, "raking", B, max_weight = 1.5, convergence = list())
    au <- .f14_run(f, "auto", B, max_weight = 1.5, convergence = list())
    expect_identical(au$status, 4L, label = paste("B", B))
    expect_lte(au$margin_kl, rk$margin_kl)
  }
})

test_that("a non-finite chebyshev iterate is status 1, names its cause and keeps finite weights", {
  skip_on_cran()  # the breakdown comes from rounding at a tiny barrier parameter
  # Breaks down for 40 of 40 warm starts that differ by one ulp per weight.
  df <- data.frame(a = factor(c(1, 1, 1, 2, 1, 1)), b = factor(rep(1, 6)))
  expect_warning(
    w <- harvest(df, list(a = c("1" = .5, "2" = .5), b = c("1" = 1)), method = "chebyshev",
                 max_iterations = 100L, max_weight = 3, min_weight = 0, bounds_mode = "unit",
                 convergence = list(absolute = 1e-9), attach_weights = FALSE),
    "chebyshev: numerical failure, non-finite iterate at step")
  expect_identical(attr(w, "result")$status, 1L)
  expect_identical(attr(w, "result")$convergence_used$convergence_reason, "failed")
  expect_true(all(is.finite(w)))
})

test_that("negative chebyshev slacks are a numerical failure with weights, not an infeasible error", {
  skip_on_cran()  # the breakdown comes from rounding at a tiny barrier parameter
  f <- .f14_R20()
  f$tg$a[] <- c(.4, rep(.15, 4))
  expect_warning(
    w <- harvest(f$df, f$tg, method = "chebyshev", max_weight = 1.5, min_weight = 0,
                 bounds_mode = "unit", convergence = list(absolute = 1e-12),
                 attach_weights = FALSE),
    "chebyshev: numerical failure, 6 consecutive steps with negative slacks")
  expect_identical(attr(w, "result")$status, 1L)
  expect_identical(attr(w, "result")$convergence_used$convergence_reason, "failed")
  .expect_total_n(w, 20)
  expect_lte(max(w), 1.5)
})
