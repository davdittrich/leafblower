# GH #1 T4a: in bounds_mode = "cell" (the default) every solver that ends in the shared
# finalize_weights_buf returns cell means within [min_weight, max_weight] and sum n.
# Every fixture has one design weight per cell, so the cell mean is each weight of the
# cell and the bound check is per weight, with no tolerance.
# newton_kl is not here: it does not end in finalize_weights_buf (its bounds are a
# 5%-of-rows status gate). logit rejects targets outside its reachable range before it
# solves, so it runs only on the fixture whose targets are reachable.

cap_fixtures <- function() {
  small <- data.frame(g = factor(c("x", "x", rep("y", 8))))
  n_c <- c(10, 10, 10, 370)
  w_sol <- c(2, 1.9, 1.9, (400 - 10 * (2 + 1.9 + 1.9)) / 370)
  d22 <- data.frame(a = factor(rep(c("x", "x", "y", "y"), n_c)),
                    b = factor(rep(c("p", "q", "p", "q"), n_c)))
  ws <- rep(w_sol, n_c)
  tg22 <- lapply(d22, function(f) {
    t <- tapply(ws, f, sum) / sum(ws)
    setNames(as.numeric(t), levels(f))
  })
  list(
    # GH #1 T4 small case: x needs 2.5 per row at cap 2.
    small    = list(d = small, tg = list(g = c(x = .5, y = .5)), lo = 0, hi = 2),
    # GH #1 S2b fixture: x needs 2.52 at cap 2.5.
    xyyy     = list(d = data.frame(g = factor(c("x", "y", "y", "y"))),
                    tg = list(g = c(x = .63, y = .37)), lo = 0, hi = 2.5),
    # GH #1 T2 2x2: a capped solution exists and the cap binds at cell (x, p).
    capped22 = list(d = d22, tg = tg22, lo = 0, hi = 2),
    # The floor binds: x needs .5 per row at floor .8.
    floor    = list(d = small, tg = list(g = c(x = .1, y = .9)), lo = .8, hi = 2)
  )
}

cap_methods <- c("raking", "greg", "sinkhorn", "oris", "oris_soft", "chebyshev", "greenkhorn")

test_that("cell mode returns weights within the bounds and sum n for every solver", {
  for (nm in names(cap_fixtures())) {
    f <- cap_fixtures()[[nm]]
    for (m in c(cap_methods, if (nm == "capped22") "logit")) {
      r <- suppressWarnings(harvest(f$d, f$tg, method = m, min_weight = f$lo,
                                    max_weight = f$hi, max_iterations = 2000))
      w <- r$weights
      lab <- sprintf("%s %s: range [%.17g, %.17g]", nm, m, min(w), max(w))
      expect_true(all(w <= f$hi), label = paste(lab, "<= max_weight"))
      expect_true(all(w >= f$lo), label = paste(lab, ">= min_weight"))
      expect_equal(sum(w), nrow(f$d), tolerance = 1e-12, label = paste(nm, m, "sum"))
    }
  }
})

test_that("GH #1 T4 small case: oris and oris_soft return the best capped fit, not success", {
  f <- cap_fixtures()$small
  for (m in c("oris", "oris_soft")) {
    r <- suppressWarnings(harvest(f$d, f$tg, method = m, max_weight = 2))
    a <- attr(r, "result")
    # Best reachable within the cap: X = (4, 6), so x rows at 2 and y rows at .75.
    expect_true(all(r$weights <= 2), label = m)
    expect_equal(r$weights, rep(c(2, .75), c(2, 8)), tolerance = 1e-12, label = m)
    expect_equal(a$max_error, .1, tolerance = 1e-12, label = m)
    expect_false(a$status == 0L, label = m)
  }
})

test_that("in-bounds weights leave the cell bounds step byte for byte (cell = unit mode)", {
  # Every weight here lies well inside [0, 5]. Both bounds steps must then keep the
  # weights scaled to sum n untouched, so the two modes return identical bits.
  set.seed(42)
  n <- 300
  d <- data.frame(a = factor(sample(c("x", "y", "z"), n, TRUE)),
                  b = factor(sample(c("p", "q"), n, TRUE)))
  tg <- list(a = c(x = 1/3, y = 1/3, z = 1/3), b = c(p = .5, q = .5))
  for (m in c(cap_methods, "logit")) {
    w <- lapply(c("cell", "unit"), function(b)
      suppressWarnings(harvest(d, tg, method = m, bounds_mode = b, max_iterations = 500))$weights)
    expect_identical(w[[1]], w[[2]], label = m)
  }
})
