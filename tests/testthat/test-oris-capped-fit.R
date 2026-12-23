# GH #1 T2: when a capped solution exists, oris meets the margins, stays within the
# caps and reports status 0. Fixtures: helper-gh1-fixtures.R.

capped_fit <- function(d, tg, cap) {
  r <- suppressWarnings(harvest(d, tg, method = "oris", max_weight = cap,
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

test_that("oris reaches a capped solution whose cap binds hard", {
  # Cells (x,p) (x,q) (y,p) (y,q) with 10, 10, 10 and 370 rows. Targets are the margins of
  # w = (2, 1.9, 1.9, wD), cap 2: cell (x,p) sits at the cap, where the raked weight is
  # 1.9 * 1.9 / wD = 3.9.
  n_c <- c(10, 10, 10, 370)
  w_sol <- c(2, 1.9, 1.9, (400 - 10 * (2 + 1.9 + 1.9)) / 370)
  d <- data.frame(a = factor(rep(c("x", "x", "y", "y"), n_c)),
                  b = factor(rep(c("p", "q", "p", "q"), n_c)))
  ws <- rep(w_sol, n_c)
  tg <- lapply(d, function(f) { t <- tapply(ws, f, sum) / sum(ws); setNames(as.numeric(t), levels(f)) })
  expect_capped_fit(d, tg, 2, "2 x 2")
})

test_that("oris meets the capped targets of 200,000 and 400,000 rows at cap 4", {
  for (g in list(gh1_gen(200000, 24, 1002), gh1_gen(400000, 40, 1003)))
    expect_capped_fit(g$d, gh1_targets_capped(g), 4, paste("gen", nrow(g$d)))
})
