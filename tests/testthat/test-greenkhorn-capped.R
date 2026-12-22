# GH1-N2, GH1-F82: greenkhorn keeps one uncapped log factor per category.
.n2_run <- function(df, tg, cap, ..., B = 3000L, tol = 1e-10) .br_run(df, tg, "greenkhorn", B,
  max_weight = cap, min_weight = 0, convergence = .br_thr("marginal_kl", tol), ...)
.n2_modes <- expand.grid(bounds_mode = c("cell", "unit"), accelerate = c(FALSE, TRUE),
                         stringsAsFactors = FALSE)
.n2_block <- data.frame(a = factor(c("a1", "a1", "a2", "a2")), b = factor(c("b1", "b2", "b1", "b2")))

test_that("greenkhorn returns the closest capped weights", {
  f <- gh1_gen_capped(2)
  for (i in seq_len(nrow(.n2_modes))) {
    r <- do.call(.n2_run, c(list(f$d, f$tg, f$cap, tol = 1e-13), .n2_modes[i, ]))
    expect_identical(r$status, 0L)
    expect_lt(max(abs(r$w - f$w)), 1e-4)
  }
})

test_that("greenkhorn reaches reachable targets under a cap", {
  for (i in seq_len(nrow(.n2_modes))) {
    m <- as.list(.n2_modes[i, ])
    r <- do.call(.n2_run, c(list(.n2_block, list(a = c(a1 = .5, a2 = .5), b = c(b1 = .3, b2 = .7)), 1.5,
                                 design_weights = c(1, 4, 1, 1)), m))
    expect_identical(r$status, 0L)
    expect_equal(r$w, c(.5, 1.5, .7, 1.3), tolerance = 1e-4)
    # A cell with a tiny start weight keeps its support.
    r <- do.call(.n2_run, c(list(.n2_block, list(a = c(a1 = .15, a2 = .85), b = c(b1 = .46, b2 = .54)), 1.75,
                                 design_weights = c(2^-1074, 1.5, 1.4, 1.1)), m))
    expect_identical(r$status, 0L)
    expect_equal(r$w, c(.09, .51, 1.75, 1.65), tolerance = 1e-3)
  }
})

test_that("greenkhorn empties a zero target that holds almost all start mass", {
  r <- .n2_run(data.frame(z = factor(c("z1", "z0"))), list(z = c(z0 = 0, z1 = 1)), 5,
               design_weights = c(1e-16, 2))
  expect_identical(r$status, 0L)
  expect_equal(r$w, c(2, 0))
})

test_that("one greenkhorn step takes the margin with the largest KL", {
  df <- data.frame(s = factor(c("s1", "s2", "s1", "s2")), r = factor(c("r1", "r1", "r2", "r2")))
  r <- .br_run(df, list(s = c(s1 = .5, s2 = .5), r = c(r1 = .04, r2 = .96)), "greenkhorn", 1L,
               design_weights = 4 * c(.56 * .004, .44 * .004, .56 * .996, .44 * .996),
               max_weight = 50, min_weight = 0, convergence = .br_thr("kl"))
  expect_equal(r$r$kl, .0072523, tolerance = 1e-4)
})

test_that("greenkhorn keeps the total n when no solution exists and the factors grow", {
  df <- data.frame(a = factor(c(1, 2, 2, 3, 2, 3, 2, 3, 2, 2, 1, 1)),
                   b = factor(c(1, 3, 3, 1, 2, 2, 1, 2, 1, 2, 2, 2)))
  tg <- list(a = c("1" = 5, "2" = 2, "3" = 1) / 8, b = c("1" = 2, "2" = 9, "3" = 7) / 18)
  r <- .br_run(df, tg, "greenkhorn", 200L, max_weight = 3, min_weight = 0, accelerate = TRUE,
               convergence = .br_thr("chi2", 1e-10))
  expect_identical(r$status, 5L)
  expect_equal(sum(r$w), 12)
  expect_lte(max(r$w), 3 * (1 + 1e-12))
})
