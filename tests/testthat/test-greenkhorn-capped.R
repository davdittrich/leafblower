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

# GH1-F105: a margin with missing rows whose categories sit on their bounds. Each problem has a solution.
.f105 <- function(d, tg, dw, cap, lo = 0, B = 5000L, ...) .br_run(d, tg, "greenkhorn", B, design_weights = dw,
  max_weight = cap, min_weight = lo, convergence = .br_thr("marginal_kl", 1e-10), ...)

test_that("greenkhorn keeps the masses of a margin whose total has one value", {
  # At most 1.5 for A and at least .5 for B leave only the total 2, and b gives the missing rows .8 and 1.2.
  d <- data.frame(a = factor(c("A", "B", NA, NA)), b = factor(c("p", "q", "p", "q")))
  for (accelerate in c(FALSE, TRUE)) {
    r <- .f105(d, list(a = c(A = .75, B = .25), b = c(p = 2.3, q = 1.7) / 4), c(.5, 1.5, 1, 1), 1.5, .5,
               accelerate = accelerate)
    expect_identical(r$status, 0L)
    expect_equal(r$w, c(1.5, .5, .8, 1.2), tolerance = 1e-4)
  }
})

test_that("greenkhorn does not repeat one margin when the root of its step is a jump", {
  d <- data.frame(m1 = factor(c(4, 4, 2, 4, 2, 2, 2, 2, 1, 2, 2, 2)),
                  m2 = factor(c(1, 4, 1, 4, 1, 3, 1, 2, 4, NA, 3, NA)),
                  m3 = factor(c(1, 2, 1, 1, 1, 2, 1, 1, 1, 1, 1, 2)))
  tg <- list(m1 = c("1" = .0189174516017, "2" = .9097794257287, "4" = .0713031226695),
             m2 = c("1" = .2271219007456, "2" = .1953010344453, "3" = .4996229568300, "4" = .0779541079791),
             m3 = c("1" = .561048133172, "2" = .438951866828))
  dw <- replace(rep(1, 12), c(1, 4, 11), c(2.17e-98, 1.42e-32, 5.91e-31))
  r <- .f105(d, lapply(tg, function(t) t / sum(t)), dw, 4)
  expect_identical(r$status, 0L)
  expect_lt(max(r$w), 4 * (1 + 1e-9))
})

test_that("greenkhorn passes a jump on 200 rows with a third of them missing", {
  # One entry per group of equal rows; k is its number of rows.
  k <- c(24, 3, 1, 6, 2, 7, 11, 3, 5, 8, 1, 28, 20, 4, 29, 8, 8, 3, 16, 13)
  d <- data.frame(m1 = factor(c(NA, 2, 3, 1, 3, 4, NA, 1, 2, 4, NA, 1, 2, 3, 4, 1, 2, 3, 4, NA)),
                  m2 = factor(c(3, 1, 2, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, NA, NA, NA, NA, NA)))
  dw <- c(9.427e-237, 1.321e-171, 8.793e-95, 9.258e-39, rep(1, 16))
  tg <- list(m1 = c("1" = .14052256624531, "2" = .30299619077715, "3" = .15290908889574, "4" = .4035721540818),
             m2 = c("1" = .19581388271287, "2" = .10876520097015, "3" = .69542091631698))
  i <- rep(seq_along(k), k)
  for (accelerate in c(FALSE, TRUE)) {
    r <- .f105(d[i, ], lapply(tg, function(t) t / sum(t)), dw[i], 2 * (1 + 1e-9), accelerate = accelerate)
    expect_identical(r$status, 0L)
  }
})

# GH1-F113: while a cell with a tiny design weight grows, the metric is flat and cannot judge a trial.
test_that("accelerated greenkhorn leaves a flat metric", {
  k <- c(1, 7, 3, 7, 3, 4, 1, 1, 5, 3, 2, 1, 1, 1)
  d <- data.frame(m1 = factor(c(2, 2, 2, 2, 2, 2, 1, 1, 2, 2, 1, 1, 2, 1)),
                  m2 = factor(c(rep(1, 12), 2, 1)),
                  m3 = factor(c(2, 1, 1, 3, 4, 3, 1, 2, 2, 4, 2, 3, 3, 3)),
                  m4 = factor(c(2, 1, 2, 2, 1, 1, 1, 1, 1, 2, 2, 1, 2, 2)))
  dw <- c(6.99e-21, 1, 1, 5.75e-31, 1.77e-57, 1.18e-34, rep(1, 8))
  tg <- list(m1 = c("1" = .0402003120482, "2" = .959799687952),
             m2 = c("1" = .982105043593, "2" = .017894956407),
             m3 = c("1" = .204138409302, "2" = .222818229958, "3" = .123996407882, "4" = .449046952858),
             m4 = c("1" = .69778988897, "2" = .30221011103))
  i <- rep(seq_along(k), k)
  r <- .f105(d[i, ], lapply(tg, function(t) t / sum(t)), dw[i], 4, accelerate = TRUE)
  expect_identical(r$status, 0L)
  expect_lte(max(r$w), 4 * (1 + 1e-9))
})

# GH1-F45: the best fit is flat from step 10 to 20 while the present one falls (KL .0140 at step 20, .0094 at 60).
test_that("greenkhorn goes on while its fit falls", {
  k <- c(25, 1, 18, 3, 8, 3, 11, 3, 15, 1, 2, 1, 6, 2, 12, 2, 1, 1, 28, 1, 14, 1, 2, 2, 6, 1, 2, 0, 1, 0, 63, 9, 32, 5, 11, 7)
  d <- expand.grid(a = c(1:5, NA), b = c(1:5, NA))[rep(1:36, k), ]
  tg <- list(a = c("1" = .096, "2" = 0, "3" = .765, "4" = .081, "5" = .058),
             b = c("1" = .478, "2" = 0, "3" = .134, "4" = .324, "5" = .064))
  r <- .br_run(d, tg, "greenkhorn", 6000L, max_weight = 2.5, min_weight = 1e-9)
  expect_lt(r$r$margin_kl, .0095)
})
