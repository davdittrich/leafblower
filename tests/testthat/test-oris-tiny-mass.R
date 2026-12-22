# GH1-F35 (leafblower-5gyp.37): oris takes each step from the present masses within the caps, so a tiny
# capped cell rises to its solution value, whatever its design mass. 2 x 2 table (a1,b1), (a1,b2),
# (a2,b1), (a2,b2), targets a = (.6, .4), b = (.5, .5). TINY gets 60 iterations: a category that counts
# as empty before its mass is 0 delays it beyond that.
tm_run <- function(d, cap, metric, iter) {
  df <- data.frame(a = factor(c("a1", "a1", "a2", "a2")), b = factor(c("b1", "b2", "b1", "b2")))
  .br_run(df, list(a = c(a1 = .6, a2 = .4), b = c(b1 = .5, b2 = .5)), "oris", iter, design_weights = d,
          min_weight = 0, max_weight = cap, convergence = .br_thr(metric, 1e-9))
}
.tm_fx <- c(
  lapply(setNames(c(1e-40, 1e-100, 1e-300), paste("S5", c(1e-40, 1e-100, 1e-300))), function(d)
    list(d = c(d, 4/3, 4/3, 4/3), cap = 1.3, w = c(1.1, 1.3, .9, .7))),
  list(GX = list(d = c(2, 2^-1074, 1, 1), cap = 1.5, w = c(1.5, .9, .5, 1.1))),
  lapply(setNames(c(1e-20, 1e-40, 1e-300), paste("TINY", c(1e-20, 1e-40, 1e-300))), function(e)
    list(d = c(e, 2 * e, 2, 1), cap = 1.5, w = c(.9, 1.5, 1.1, .5))))

test_that("oris lifts a tiny capped cell to its solution value (GH1-F35)", {
  for (f in names(.tm_fx)) for (metric in c("max_err", "marginal_kl")) {
    x <- tm_run(.tm_fx[[f]]$d, .tm_fx[[f]]$cap, metric, if (startsWith(f, "TINY")) 60L else 5000L)
    expect_identical(x$status, 0L, label = paste(f, metric, "status"))
    expect_lte(max(abs(x$w - .tm_fx[[f]]$w)), if (metric == "max_err") 1e-6 else 1e-3,
               label = paste(f, metric, "distance to the solution"))
  }
})
