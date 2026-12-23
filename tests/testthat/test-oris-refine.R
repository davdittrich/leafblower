# GH1-F64 (leafblower-5gyp.66): after its sweeps, oris lowers the margin KL within the caps, and it
# stops when it proves that no weights within the caps meet the targets.

.rf_S <- function(miss = FALSE, a = c(a1 = .3, a2 = .2, a3 = .5)) {
  g <- expand.grid(a = paste0("a", 1:3), b = paste0("b", 1:2), c = paste0("c", 1:2))
  d <- g[rep(seq_len(12), c(10, 40, 1, 10, 1, 20, 2, 10, 40, 5, 2, 40)), ]
  rownames(d) <- NULL
  if (miss) withr::with_seed(4, for (v in names(d)) d[[v]][sample(181, 20)] <- NA)
  list(d = d, tg = list(a = a, b = c(b1 = .7, b2 = .3), c = c(c1 = .3, c2 = .7)))
}
.rf_U <- function() withr::with_seed(7, {
  d <- as.data.frame(setNames(lapply(1:4, function(k) factor(sample(5, 5000, TRUE, prob = 1 / (1:5)))),
                              paste0("m", 1:4)))
  list(d = d, tg = lapply(d, function(f) setNames((1:5) / 15, levels(f))))
})
.rf_run <- function(f, cap, budget = 1000L, ...)
  .br_run(f$d, f$tg, "oris", budget, max_weight = cap, min_weight = 0, ...)
.rf_kl <- function(x, f) gh1_mkl_solver(x$w, f$d, f$tg)

# The largest fall of the margin KL that its tangent at w allows within the caps: the minimum of the
# linear form over the capped cell masses, by filling the cells in the order of their slope.
.rf_gap <- function(w, f, cap) {
  cell <- interaction(f$d, drop = TRUE); n <- length(w)
  s <- tapply(rowSums(mapply(function(g, t) {
    p <- tapply(w, g, sum)[names(t)] / n
    unname(ifelse(t > 0, (p - t) / (p + 1e-10), 1)[as.character(g)])  # target 0: the term is the share p
  }, f$d, f$tg)), cell, `[`, 1)
  x <- tapply(w, cell, sum); u <- cap * table(cell); o <- order(s)
  y <- pmin(u[o], pmax(0, n - c(0, cumsum(u[o])[-length(o)])))
  (sum(s * x) - sum(s[o] * y)) / n
}

test_that("oris reaches the lowest margin KL within the caps (S)", {
  f <- .rf_S()
  for (mode in c("cell", "unit")) {
    x <- .rf_run(f, 2, bounds_mode = mode)
    expect_lte(.rf_kl(x, f), 6.5613e-06, label = mode)
    expect_lte(.rf_gap(x$w, f, 2) / .rf_kl(x, f), 1e-3, label = mode)
    expect_lte(max(x$w), 2, label = mode)
    .expect_total_n(x$w, 181, mode)
  }
})

test_that("oris fits survey-like margins better than its sweeps alone (gen_small)", {
  g <- gh1_gen()
  expect_lte(.rf_kl(.rf_run(g, 4), g), .0175767)
})

test_that("the proof ends the sweeps and is not a fired rule (U)", {
  f <- .rf_U()
  x <- .rf_run(f, 1.5, 2000L, convergence = .br_thr("marginal_kl", 1e-9))
  expect_lte(.rf_kl(x, f), 1.27699)
  expect_lt(x$iter, 100L)
  expect_identical(x$status, 6L)
  expect_identical(x$r$convergence_used$fired_at_iter, -1L)
})

test_that("oris lowers the margin KL with missing rows (S, cap 1.5)", {
  f <- .rf_S(miss = TRUE)
  expect_lte(.rf_kl(.rf_run(f, 1.5), f), .0101510)
})

test_that("rows with target 0 stay empty when weight there cannot lower the margin KL (S)", {
  f <- .rf_S(a = c(a1 = .6, a2 = 0, a3 = .4))
  x <- .rf_run(f, 2)
  expect_lte(.rf_kl(x, f), .222622)
  expect_lt(sum(x$w[f$d$a == "a2"]), 1e-9)
})

test_that("rows with target 0 get weight when the targets cannot be met and this lowers the margin KL", {
  d <- data.frame(a = rep(c("a1", "a2", "a3"), c(35, 45, 20)),
                  b = rep(c("b1", "b2", "b1", "b2", "b1", "b2"), c(10, 25, 40, 5, 10, 10)),
                  stringsAsFactors = TRUE)
  f <- list(d = d, tg = list(a = c(a1 = .5, a2 = 0, a3 = .5), b = c(b1 = .9, b2 = .1)))
  x <- .rf_run(f, 2.5)
  expect_lte(.rf_kl(x, f), .32976)  # .36806 with these rows empty
  expect_lte(.rf_gap(x$w, f, 2.5) / .rf_kl(x, f), 1e-3)
  expect_gt(sum(x$w[d$a == "a2"]), 13)
  expect_lte(max(x$w), 2.5)
  .expect_total_n(x$w, 100, "zero target")
})

test_that("oris returns weights when every row lies in a category with target 0", {
  d <- data.frame(a = factor(c("a0", "a1")), b = factor(c("b0", "b1")))
  tg <- list(a = c(a0 = 0, a1 = 1), b = c(b0 = 1, b1 = 0))
  for (metric in c("marginal_kl", "max_err")) {
    x <- .br_run(d, tg, "oris", 100L, max_weight = 2, min_weight = 0, convergence = .br_thr(metric, 1e-6))
    expect_equal(x$w, c(1, 1), tolerance = 1e-12, label = metric)
    expect_true(x$status %in% c(4L, 6L), label = metric)
  }
})

test_that("sweeps that meet the tolerance keep their weights (S with missing rows, cap 2)", {
  f <- .rf_S(miss = TRUE)
  x <- .rf_run(f, 2)
  expect_identical(c(x$status, x$iter), c(0L, 20L))
})

test_that("a larger budget never raises the margin KL (gh1_k5)", {
  k <- gh1_k5(1)
  s <- vapply(20:40, function(b) .rf_kl(.rf_run(k, 10, b), k), 0)
  expect_lte(max(diff(s)), gh1_slack(300, 5))
})

test_that("sweeps and refinement steps share max_iterations", {
  d <- data.frame(p = c("a", "b", "a", "b"), q = c("x", "y", "y", "z"))
  f <- list(d = d, tg = list(p = c(a = .75, b = .25), q = c(x = .5, y = .375, z = .125)))
  # The answer needs 100 sweeps and 46 refinement steps.
  r <- attr(harvest(d, f$tg, method = "oris", design_weights = c(1, 1, 1e-40, 1e-40), max_weight = 20,
                    max_iterations = 200, attach_weights = FALSE), "result")
  expect_identical(c(r$status, r$iterations), c(0L, 146L))
})

test_that("auto starts no newton_kl run when oris proves with its last step that the targets are out of reach", {
  f <- .rf_U()
  run <- function(method, budget) {
    log <- capture.output(w <- suppressWarnings(harvest(f$d, f$tg, method = method, max_weight = 1.5, max_iterations = budget,
                                                        verbose = 1, attach_weights = FALSE)))
    list(log = log, r = attr(w, "result"))
  }
  steps <- run("oris", 1000)$r$iterations
  a <- run("auto", steps)
  expect_identical(a$r$status, 4L)
  expect_true(any(grepl("AUTO->ORIS", a$log)))
  expect_false(any(grepl("newton_kl", a$log)))
})
