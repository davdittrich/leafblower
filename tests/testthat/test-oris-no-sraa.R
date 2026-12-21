# GH #1 / T1: ORIS has no SRAA path. Metrics come from the returned weights.
# Fixture: rows x y y y, target x = .63, y = .37, max_weight = 2.5.

.t1_fixture <- function() {
  list(df  = data.frame(g = c("x", "y", "y", "y")),
       tgt = list(g = c(x = .63, y = .37)))
}

.t1_max_margin_err <- function(w, df) {
  p <- tapply(w, df$g, sum) / sum(w)
  max(abs(p - c(x = .63, y = .37)))
}

test_that("oris_soft reports the max_error of its returned weights", {
  f <- .t1_fixture()
  r <- suppressWarnings(harvest(f$df, f$tgt, method = "oris_soft", max_weight = 2.5,
                                convergence = list(absolute = .001)))
  reported <- attr(r, "result")$max_error
  returned <- .t1_max_margin_err(r$weights, f$df)
  expect_equal(reported, returned, tolerance = 1e-10)
})

# GH #1 T4a: oris used to return x = 2.5126 here (cell mode scaled it above the cap), so
# its x weight differed from oris_soft's. Now both return the capped fit x = 2.5.
test_that("control: oris_soft still carries ALM state; both stay at the cap", {
  f <- .t1_fixture()
  s <- suppressWarnings(harvest(f$df, f$tgt, method = "oris_soft", max_weight = 2.5))
  o <- suppressWarnings(harvest(f$df, f$tgt, method = "oris", max_weight = 2.5))
  expect_gt(attr(s, "result")$alm_max_dual_norm, 0)
  expect_equal(c(s$weights[1], o$weights[1]), c(2.5, 2.5), tolerance = 1e-12)
  expect_true(all(c(s$weights, o$weights) <= 2.5))
})
