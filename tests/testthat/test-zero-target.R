# GH1-F17 (leafblower-45ju): sinkhorn scales a category with target 0 to exact zero, and its
# capacity step is the exact KL box projection shared with the exit (kl_box_project).
.f17_methods <- c("oris", "raking", "greenkhorn", "sinkhorn", "chebyshev", "greg",
                  "logit", "newton_kl")
.f17_modes <- c("cell", "unit")
.f17 <- function(d, tg, method = "sinkhorn", mode = "cell", ...) {
  w <- suppressWarnings(harvest(d, tg, method = method, bounds_mode = mode, attach_weights = FALSE, ...))
  r <- attr(w, "result")
  list(w = as.numeric(w), status = r$status, mxe = r$max_error)
}
.f17_ab <- function() list(
  d  = data.frame(a = factor(rep(c("x", "y", "z"), c(150, 90, 60))), b = factor(rep(c("s", "t"), 150))),
  tg = list(a = c(x = .6, y = .4, z = 0), b = c(s = .5, t = .5)))

test_that("every method drives a zero-target category to zero", {
  f <- .f17_ab()
  z <- f$d$a == "z"
  for (mode in .f17_modes) for (m in .f17_methods) for (v in list("a", c("a", "b"))) {
    r <- .f17(f$d[v], f$tg[v], m, mode)
    lab <- paste(m, mode, length(v))
    expect_identical(r$status, 0L, label = lab)
    # The interior-point and dual methods approach zero from above; 1e-6 is their loosest fit.
    expect_lte(sum(r$w[z]) / 300, 1e-6, label = paste(lab, "z share"))
  }
  for (mode in .f17_modes) for (m in c("sinkhorn", "raking", "greenkhorn", "oris", "greg", "chebyshev")) {
    r <- .f17(f$d, f$tg, m, mode, convergence = list(metric = "max_err", absolute = 1e-9))
    expect_identical(r$status, 0L, label = paste(m, mode))
    expect_true(all(r$w[z] == 0), label = paste(m, mode, "z weights exactly 0"))
  }
})

test_that("nearly all design weight on one row leaves the targets met", {
  f <- .f17_ab()
  # Row 1 has a positive target, row 300 a zero target.
  for (mode in .f17_modes) for (m in .f17_methods) for (i in list(c(1, 200), c(300, 5))) {
    r <- .f17(f$d, f$tg, m, mode, design_weights = replace(rep(1, 300), i[1], 1e12), max_weight = i[2])
    lab <- paste(m, mode, "row", i[1])
    expect_identical(r$status, 0L, label = lab)
    expect_lte(gh1_mxe(r$w, f$d, f$tg), 1e-6, label = lab)  # both margins, from the weights
    expect_equal(sum(r$w), 300, tolerance = 1e-12, label = lab)
  }
})

test_that("sinkhorn returns the best capped weights when a zero target cannot be met", {
  for (mode in .f17_modes) {
    # The floor holds the z row at .2.
    r <- .f17(data.frame(a = factor(c("x", "z"))), list(a = c(x = 1, z = 0)), mode = mode,
              min_weight = .2, max_weight = Inf)
    expect_equal(r$w, c(1.8, .2), tolerance = 1e-12)
    expect_identical(r$status, 5L)
    # The cap holds the x row at 2; the z rows share the rest in the shape of the design.
    d <- data.frame(a = factor(c("x", "z", "z")), b = factor(c("s", "t", "t")))
    for (v in list("a", c("a", "b"))) {
      r <- .f17(d[v], list(a = c(x = 1, z = 0), b = c(s = .5, t = .5))[v], mode = mode, max_weight = 2)
      expect_equal(r$w, c(2, .5, .5), tolerance = 1e-12)
      expect_identical(r$status, 5L)
    }
  }
})

test_that("a zero-target level without rows is valid for every method", {
  d <- data.frame(a = factor(c("x", "y"), levels = c("x", "y", "z")))
  for (mode in .f17_modes) for (m in .f17_methods) {
    r <- .f17(d, list(a = c(x = .5, y = .5, z = 0)), m, mode)
    expect_equal(r$w, c(1, 1), tolerance = 1e-12, label = paste(m, mode))
    expect_identical(r$status, 0L, label = paste(m, mode))
  }
  expect_error(.f17(d, list(a = c(x = .5, y = .25, z = .25))), "level 'z' has the target 0.25, but no rows")
  expect_error(.f17(d, list(a = c(x = .5, y = .5 - 1e-13, z = 1e-13))), "level 'z' has the target 1e-13, but no rows")
})

test_that("sinkhorn meets solvable capped targets with zero-target cells", {
  g <- gh1_gen(200000, 24, 1002)
  r <- .f17(g$d, gh1_targets_capped(g, 4), max_weight = 4, max_iterations = 2000,
            convergence = list(metric = "max_err", absolute = 1e-9))
  expect_identical(r$status, 0L)
})

test_that("sinkhorn fills a capacity that ends within rounding of n", {
  d <- data.frame(b = factor(c("p", "q", "r", "r")), a = factor(c("x", "x", "x", "z")))
  m <- 2 - 5e-13
  for (mode in .f17_modes) {
    # Exact shortfall of the capped cells: 4 - 3 * fl(4 / 3) = 2^-52.
    r <- .f17(d, list(b = c(p = 1, q = 1, r = 1) / 3, a = c(x = 1, z = 0)), mode = mode,
              design_weights = c(6, 1, 1, 1), max_weight = 4 / 3)
    expect_identical(r$status, 0L)
    expect_identical(r$w, c(4 / 3, 4 / 3, 4 / 3, 2^-52))
    r <- .f17(data.frame(a = factor(c("x", "z"))), list(a = c(x = 1, z = 0)), mode = mode, max_weight = m)
    expect_identical(r$status, 0L)
    expect_identical(r$w, c(m, 2 - m))
  }
})

test_that("sinkhorn keeps total n when zero targets take mass from other margins", {
  for (mode in .f17_modes) {
    # Every row is in a zero-target category: no sweep keeps any mass.
    r <- .f17(data.frame(a = factor(c("x", "z")), b = factor(c("z", "x"))),
              list(a = c(x = 1, z = 0), b = c(x = 1, z = 0)), mode = mode)
    expect_equal(r$w, c(1, 1), tolerance = 1e-12)
    expect_identical(r$status, 5L)
    # Zeroing z empties s, so every sweep loses mass.
    r <- .f17(data.frame(a = factor(c("x", "z")), b = factor(c("t", "s"))),
              list(a = c(x = 1, z = 0), b = c(s = .5, t = .5)), mode = mode,
              convergence = list(metric = "max_err", absolute = 1e-9))
    expect_equal(r$w, c(1, 1), tolerance = 1e-12)
    expect_identical(r$status, 5L)
  }
})

test_that("sinkhorn accepts every box that preentry accepts, and preentry alone rejects", {
  # Exact capacity 3 * 1.3 + 3 * .7 = 6 = n; the rounded cap sum is 5.999999999999999.
  d <- data.frame(a = factor(c("x", NA, NA, NA, NA, NA)))
  r <- .f17(d, list(a = c(x = 1)), mode = "unit", design_weights = c(2, 2, 2, 0, 0, 0),
            min_weight = .7, max_weight = 1.3)
  expect_equal(r$w, rep(c(1.3, .7), each = 3), tolerance = 1e-12)
  # Capacity 2.9999997 < n = 3.
  d <- data.frame(a = factor(c("x", "y", "y")))
  for (mode in .f17_modes)
    expect_error(.f17(d, list(a = c(x = 1, y = 2) / 3), mode = mode, max_weight = .9999999),
                 "max_weight=.* allows a sum of at most")
})

test_that("the box projection keeps a share whose multiplier is below the smallest normal double", {
  sym <- getNativeSymbolInfo("C_kl_box_project_probe", getLoadedDLLs()[["leafblower"]])
  w <- .Call(sym, c(2^1023, 2^1020), c(0, 0), c(1, 1), 2^-52)
  expect_equal(as.numeric(w) / 2^-52, c(8, 1) / 9, tolerance = 1e-15)
})
