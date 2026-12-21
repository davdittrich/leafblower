# GH #1 T2: when a capped solution exists, oris_soft meets the margins, stays within the
# caps and reports status 0. Fixtures: helper-gh1-fixtures.R.

capped_fit <- function(d, tg, cap) {
  r <- suppressWarnings(harvest(d, tg, method = "oris_soft", max_weight = cap,
    max_iterations = 2000, convergence = list(metric = "max_err", rule = "threshold", tol = 1e-12)))
  list(status = attr(r, "result")$status, w = r$weights)
}

expect_capped_fit <- function(d, tg, cap, lab) {
  f <- capped_fit(d, tg, cap)
  expect_identical(f$status, 0L, label = paste(lab, "status"))
  expect_lte(gh1_mxe(f$w, d, tg), 1e-12, label = paste(lab, "returned max_err"))
  expect_lte(gh1_mkl(f$w, d, tg), 1e-12, label = paste(lab, "returned marginal_kl"))
  expect_lte(max(f$w), cap + 1e-12, label = paste(lab, "max weight"))
}

test_that("oris_soft reaches a capped solution whose cap multiplier is large", {
  # Cells (x,p) (x,q) (y,p) (y,q) with 10, 10, 10 and 370 rows. Targets are the margins of
  # w = (2, 1.9, 1.9, wD), cap 2: cell (x,p) sits at the cap under a raked weight of
  # 1.9 * 1.9 / wD = 3.9, so its capacity multiplier is 1 - 2 / 3.9 = .487. Both sweep
  # paths run their own copy of the ALM dual step.
  n_c <- c(10, 10, 10, 370)
  w_sol <- c(2, 1.9, 1.9, (400 - 10 * (2 + 1.9 + 1.9)) / 370)
  d <- data.frame(a = factor(rep(c("x", "x", "y", "y"), n_c)),
                  b = factor(rep(c("p", "q", "p", "q"), n_c)))
  ws <- rep(w_sol, n_c)
  tg <- lapply(d, function(f) { t <- tapply(ws, f, sum) / sum(ws); setNames(as.numeric(t), levels(f)) })
  for (path in c("linear", "log")) {
    withr::with_envvar(c(LBW_ORIS_FORCE_PATH = path), expect_capped_fit(d, tg, 2, path))
  }
})

test_that("oris_soft meets the gen(2) and gen(3) capped targets at cap 4", {
  for (v in 2:3) {
    g <- gh1_gen(v)
    expect_capped_fit(g$d, gh1_targets_capped(g), 4, paste0("gen(", v, ")"))
  }
})
