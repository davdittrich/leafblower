# GH1-F38: a history rule ends no run of oris, raking, sinkhorn or greenkhorn that misses its tolerance
# while its log factors still move the cells toward a solution (mirror: test_still_moving.py).

.f38 <- function(method, df, targets, w = NULL, cap = Inf, it = 500L, ...) {
  z <- suppressWarnings(harvest(df, targets, method = method, min_weight = 0, max_weight = cap,
                                design_weights = w, max_iterations = it, attach_weights = FALSE, ...))
  list(w = as.numeric(z), r = attr(z, "result"))
}
.f38_solves <- function(o, answer, label) {
  expect_identical(o$r$status, 0L, label = label)
  expect_lt(max(abs(o$w - answer)), 1e-4, label = label)
  expect_equal(sum(o$w), length(o$w), tolerance = 1e-12)
}
.f38_sweeps <- c("oris", "raking", "sinkhorn", "greenkhorn")
.f38_2x2 <- data.frame(a = c("1", "1", "2", "2"), b = c("1", "2", "1", "2"))

test_that("F38: a tiny cell grows until it holds its target (N22)", {
  tg <- list(a = c("1" = .75, "2" = .25), b = c("1" = .25, "2" = .75))
  w  <- c(1, 1e-20, 1e-20, 1)
  for (m in .f38_sweeps) .f38_solves(.f38(m, .f38_2x2, tg, w), c(1, 2, 0, 1), m)
  for (m in c("raking", "greenkhorn"))
    .f38_solves(.f38(m, .f38_2x2, tg, w, accelerate = TRUE), c(1, 2, 0, 1), paste(m, "accelerated"))
})

test_that("F38: the factors move while every cell sits at its cap (S5)", {
  tg <- list(a = c("1" = .6, "2" = .4), b = c("1" = .5, "2" = .5))
  for (e in c(1e-40, 1e-300)) for (m in c("oris", "sinkhorn"))
    .f38_solves(.f38(m, .f38_2x2, tg, c(e, 4 / 3, 4 / 3, 4 / 3), 1.3), c(1.1, 1.3, .9, .7), paste(m, e))
})

test_that("F38: a cell that grows by a factor 2 per sweep needs about 1000 sweeps (RS)", {
  df <- data.frame(p = c("a", "b", "a", "b"), q = c("x", "y", "y", "z"))
  tg <- list(p = c(a = .75, b = .25), q = c(x = .5, y = .375, z = .125))
  for (e in c(1e-300, 1e-310)) for (m in .f38_sweeps)
    .f38_solves(.f38(m, df, tg, c(e, e, 3, 1), 20, 3000L), c(2, .5, 1, .5), paste(m, e))
  # Within 500 plain sweeps only the refinement of oris meets the tolerance.
  for (m in .f38_sweeps)
    expect_identical(.f38(m, df, tg, c(1e-300, 1e-300, 3, 1), 20, accelerate = FALSE)$r$status, if (m == "oris") 0L else 4L, label = m)
})

test_that("F38: sinkhorn skips a category only at mass 0 (OV)", {
  df <- data.frame(g = c("a", "b", "b", "b"))
  .f38_solves(.f38("sinkhorn", df, list(g = c(a = .5, b = .5)), c(1, 1e-310, 1e-310, 1e-310)),
              c(2, 2 / 3, 2 / 3, 2 / 3), "OV")
})

test_that("F38: a problem without a solution still ends early", {
  set.seed(90063)
  n  <- 300
  df <- data.frame(a = factor(sample(3, n, TRUE)), b = factor(sample(4, n, TRUE)), c = factor(sample(3, n, TRUE)))
  df <- df[!(df$a == 1 & df$b == 1), ]
  tg <- list(a = c("1" = .6, "2" = .2, "3" = .2), b = c("1" = .6, "2" = .2, "3" = .1, "4" = .1),
             c = c("1" = .3, "2" = .3, "3" = .4))
  # sinkhorn at cap 2: 40 since GH1-F83, whose default metric marginal_kl stops one check later than kl.
  most <- list("Inf" = c(oris = 44, raking = 60, sinkhorn = 20, greenkhorn = 30),
               "2"   = c(oris = 18, raking = 60, sinkhorn = 40, greenkhorn = 20))
  for (cap in c(Inf, 2)) for (m in .f38_sweeps) {
    r <- .f38(m, df, tg, NULL, cap)$r
    expect_true(r$status %in% 5:6, label = paste(m, cap))
    expect_lte(r$iterations, most[[as.character(cap)]][[m]], label = paste(m, cap))
  }
})

test_that("F38: a run that only empties the named rows into the missing row ends early", {
  # Every sweep moves mass from the rows (1, 1) and (2, 2) to the missing row. No weights with mass in a
  # category meet the targets.
  df <- data.frame(a = c("1", "2", NA), b = c("1", "2", NA))
  tg <- list(a = c("1" = .75, "2" = .25), b = c("1" = .25, "2" = .75))
  for (cap in c(Inf, 2.5)) for (m in .f38_sweeps) {
    r <- .f38(m, df, tg, NULL, cap)$r
    expect_true(r$status %in% 5:6, label = paste(m, cap))
    expect_lte(r$iterations, 50, label = paste(m, cap))
  }
  for (m in c("raking", "greenkhorn"))
    expect_identical(.f38(m, df, tg, accelerate = TRUE)$r$status, 5L, label = m)
})

test_that("F38: accelerated raking goes on with plain sweeps when its reverts repeat", {
  b  <- function(s) strsplit(s, "")[[1]]
  df <- data.frame(a = b("01100000"), b = b("01100101"), c = b("01000101"))
  tg <- list(a = c("0" = 32 / 35, "1" = 3 / 35), b = c("0" = 4 / 7, "1" = 3 / 7), c = c("0" = 3 / 5, "1" = 2 / 5))
  o <- .f38("raking", df, tg, c(1, 2, 128, 128, 64, 16, 8, 512), 100, accelerate = TRUE,
            convergence = list(metric = "l1_weight", rule = "threshold", tol = 1e-6))
  expect_identical(o$r$status, 0L)
  expect_lt(o$r$max_error, 1e-5)
})

.f106_na <- c("a", "b", NA)
test_that("F106: a sweep keeps a mass below 1e-285 (W)", {
  df <- data.frame(p = c("a", "a", "b"), q = c("x", "y", "y"))
  for (t in c(.001, .01)) for (e in c(1e-290, 1e-300)) {
    o <- .f38("oris", df, list(p = c(a = .5, b = .5), q = c(x = t, y = 1 - t)), c(e, 1, 2))
    expect_identical(o$r$status, 0L)
    expect_lt(max(abs(o$w - 3 * c(t, .5 - t, .5))), 1e-9)
    expect_lte(o$r$iterations, 20)
  }
})

test_that("F106: a factor stays finite for a subnormal mass (OVF)", {
  df <- expand.grid(p = c("a", "b"), q = c("a", "b"), r = c("a", "b"), stringsAsFactors = FALSE)
  tg <- list(p = c(a = .4, b = .6), q = c(a = .45, b = .55), r = c(a = .3, b = .7))
  o  <- .f38("oris", df, tg, ifelse(df$p == "a", 1e-310, 1))
  expect_identical(o$r$status, 0L)
  expect_lt(max(abs(o$w - 8 * tg$p[df$p] * tg$q[df$q] * tg$r[df$r])), 1e-9)
})

test_that("F106: subnormal masses next to a missing row", {
  # The closest weights keep the missing row near 3 and share the rest .01/.99.
  o <- .f38("oris", data.frame(g = .f106_na), list(g = c(a = .01, b = .99)), c(2^-1074, 1e-6, 3 - 1e-6),
            convergence = list(metric = "max_err", rule = "threshold", tol = 1e-6))
  expect_identical(o$r$status, 0L)
  expect_lt(abs(o$w[1] / o$w[2] * 99 - 1), 1e-4)
  o <- .f38("oris", data.frame(g = .f106_na), list(g = c(a = .1, b = .9)), c(2^-1074, 2^-1074, 3))
  expect_true(all(is.finite(o$w)))
  expect_equal(sum(o$w), 3, tolerance = 1e-12)
})

test_that("F106: RS at 1e-300 needs at most 850 sweeps", {
  df <- data.frame(p = c("a", "b", "a", "b"), q = c("x", "y", "y", "z"))
  o  <- .f38("oris", df, list(p = c(a = .75, b = .25), q = c(x = .5, y = .375, z = .125)), c(1e-300, 1e-300, 3, 1),
             20, 3000L, convergence = list(metric = "marginal_kl", rule = "threshold", tol = 1e-12))
  expect_identical(o$r$status, 0L)
  expect_lte(o$r$iterations, 850)
})

test_that("F106: a mass that rounds to 0 within a sweep comes back", {
  # The first step takes the first row from 2^-1074 to 0; the answer needs 1.5 there.
  df <- data.frame(g = c("a", "a", "b", "b"), h = c("x", "y", "y", "y"))
  o  <- .f38("oris", df, list(g = c(a = .5, b = .5), h = c(x = .375, y = .625)), c(2^-1074, 16 / 3, 1, 1))
  expect_identical(o$r$status, 0L)
  expect_lt(max(abs(o$w - c(1.5, .5, 1, 1))), 1e-9)
})

test_that("F103: the refinement lets an empty cell with a tiny design weight come back (KLZ)", {
  df <- data.frame(g = c("a", "b", "b", "b"), h = c("h1", "h2", "h2", "h2"))
  o  <- .f38("oris", df, list(g = c(a = .1, b = .9), h = c(h1 = 1e-300, h2 = 1)), c(1e-100, 4 / 3, 4 / 3, 4 / 3))
  expect_identical(o$r$status, 6L)
  expect_lt(max(abs(o$w - c(.2, 3.8 / 3, 3.8 / 3, 3.8 / 3))), 1e-5)  # share .05: the zero of the slope of the KL
  expect_equal(o$r$margin_kl, .1 * log(.1 / .05) + .9 * log(.9 / .95) - log(.95), tolerance = 1e-6)
})

.f103_gx <- list(a = c("1" = .6, "2" = .4), b = c("1" = .5, "2" = .5))
test_that("F103: the sweeps go on to the closest weights after the refinement meets the tolerance", {
  o <- .f38("oris", .f38_2x2, .f103_gx, c(1e-40, 4 / 3, 4 / 3, 4 / 3), 1.3)
  expect_identical(o$r$status, 0L)
  expect_lt(max(abs(o$w - c(1.1, 1.3, .9, .7))), 1e-9)
  .f38_solves(.f38("oris", .f38_2x2, .f103_gx, c(2, 1e-100, 1, 1), 1.5), c(1.5, .9, .5, 1.1), "GX at 1e-100")
})

test_that("F103: refined weights give status 0 only when the selected rule accepts them (GX)", {
  gx  <- function(...) .f38("oris", .f38_2x2, .f103_gx, c(2, 2^-1074, 1, 1), 1.5, convergence = list(...))$r
  tol <- 1e-6
  r   <- gx()
  expect_identical(r$status, 0L)
  expect_lt(r$margin_kl, tol)
  # "all" also needs the sweeps to meet the tolerance, and they need 1750.
  r <- gx(metric = "marginal_kl", rule = "improvement", tol = 1e-3, absolute = tol, stop_when = "all")
  expect_lt(r$margin_kl, tol)
  expect_identical(r$status, 4L)
})

test_that("F10: sinkhorn keeps the smallest positive mass (SL)", {
  # The first margin step takes the first row from 2^-1074 to a third of it.
  df <- data.frame(a = c("a", "a", "b", "b"), r = c("r1", "s", "s", "s"))
  o  <- .f38("sinkhorn", df, list(a = c(a = .25, b = .75), r = c(r1 = .2, s = .8)), c(2^-1074, 3, .5, .5), 5)
  .f38_solves(o, c(.8, .2, 1.5, 1.5), "SL")
})
