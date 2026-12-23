# GH1-F78 (leafblower-5gyp.78): a plain oris call takes guarded over-relaxed steps between its sweeps
# and ends them at the proof that the caps rule the targets out. gh1_gen_capped() gives data whose
# solution is known: a product of category factors, cut at the cap.

.or_kl10 <- list(metric = "marginal_kl", rule = "threshold", tol = 1e-10)

test_that("oris reaches a known capped solution in few sweeps", {
  for (cap in c(1.5, 1.8, 2, Inf)) {
    g <- gh1_gen_capped(cap)
    x <- .br_run(g$d, g$tg, "oris", 5000L, max_weight = if (is.finite(cap)) g$cap else 1e6, min_weight = 0,
                 convergence = .or_kl10)
    expect_identical(x$status, 0L, label = paste("status, cap", cap))
    expect_lte(x$iter, 50L, label = paste("sweeps, cap", cap))
    expect_lte(max(abs(x$w - g$w)), 1e-4, label = paste("distance to the solution, cap", cap))
  }
})

test_that("oris ends its sweeps at the proof that the targets are out of reach, and fits them best", {
  d <- gh1_gen_capped(2)$d
  tg <- list(a = c(.1, .1, .1, .1, .6), b = c(.6, .1, .1, .1, .1))
  for (v in names(tg)) names(tg[[v]]) <- levels(d[[v]])
  x <- .br_run(d, tg, "oris", 5L, max_weight = 2, min_weight = 0)
  expect_lte(gh1_mkl_solver(x$w, d, tg), .2)
  x <- .br_run(d, tg, "oris", 500L, max_weight = 2, min_weight = 0)
  expect_identical(x$status, 6L)
  expect_lte(x$iter, 40L)
  expect_lte(gh1_mkl_solver(x$w, d, tg), .1838218 * (1 + 1e-3))  # the KL of the plain sweeps, 62 steps
  expect_lte(max(x$w), 2)
})

test_that("oris reaches a solution on the border, where one cell has mass 0 (GH1-F11)", {
  f <- .br_skewed()
  r <- vapply(c(5L, 10L, 20L, 50L, 100L, 200L, 500L), function(b) {
    x <- .br_run(f$d, f$tg, "oris", b, design_weights = f$dw, max_weight = 4, min_weight = 0)
    cell <- tapply(x$w, interaction(f$d), mean)  # cell mode caps the mean weight of a cell
    expect_lte(max(cell, na.rm = TRUE), 4 + 1e-12, label = paste("largest cell mean at", b))
    c(gh1_mkl_solver(x$w, f$d, f$tg), x$status)
  }, c(0, 0))
  expect_identical(r[2, 7], 0)
  expect_lte(max(diff(r[1, ])), gh1_slack(60, 2))
})

test_that("a larger budget never gives oris a worse fit", {
  for (s in 1:40) {
    p <- withr::with_seed(s, {
      n <- sample(60:400, 1); K <- sample(2:4, 1); z <- rnorm(n); cap <- c(1.5, 2, 3, 1e6)[s %% 4 + 1]
      d <- as.data.frame(lapply(seq_len(K), function(k)
        factor(as.integer(cut(rank(z * runif(1, 0, 2) + rnorm(n), ties.method = "first"), sample(2:6, 1))))))
      names(d) <- paste0("m", seq_len(K))
      w <- exp(rowSums(sapply(d, function(f) rnorm(nlevels(f), 0, .7)[f])))
      for (i in 1:300) w <- pmin(w / mean(w), cap)
      if (s %% 8 > 3) for (k in 1:2) d[runif(n) < .1, k] <- NA
      tg <- lapply(d, function(f) {
        t <- if (s %% 2) as.numeric(tapply(w, f, sum)) else rexp(nlevels(f)) + .05
        setNames(t / sum(t), levels(f)) })
      list(d = d, tg = tg, cap = if (s %% 2) max(w) * (1 + 1e-7) else cap, slack = gh1_slack(n, K))
    })
    kl <- vapply(c(5L, 10L, 15L, 20L, 30L, 50L, 100L, 200L, 500L), function(b) {
      x <- .br_run(p$d, p$tg, "oris", b, max_weight = p$cap, min_weight = 0)
      expect_lte(max(x$w), p$cap, label = paste("max weight, problem", s, "budget", b))
      gh1_mkl_solver(x$w, p$d, p$tg)
    }, 0)
    expect_lte(max(diff(kl)), p$slack, label = paste("largest rise, problem", s))
    if (s %% 2) expect_lte(kl[9], 1e-12, label = paste("final KL, problem", s))
  }
})

test_that("oris reports the weight change of its last sweep when its proof ends the sweeps", {
  d  <- data.frame(a = strsplit("00100", "")[[1]], b = strsplit("01011", "")[[1]], c = strsplit("10010", "")[[1]])
  tg <- lapply(c(a = .6, b = .2, c = .6), function(p) c("0" = p, "1" = 1 - p))
  run <- function(b) .br_run(d, tg, "oris", b, design_weights = c(.1, 2, 2, .1, 2), max_weight = 2, min_weight = 0,
                             convergence = list(metric = "marginal_kl", absolute = 1e-8))$r$l1_weight_change
  expect_gt(abs(run(1L) - run(2L)), .1)
  expect_equal(run(30L), run(2L), tolerance = 1e-12)
})
