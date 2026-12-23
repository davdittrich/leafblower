# tests/testthat/test-chebyshev.R
# RED tests for chebyshev Mehrotra warm-start rewrite

test_that("T_cheby_warm: chebyshev K=3 converges with status=0 and max_err <= raking", {
  set.seed(7); n <- 5000L
  df <- data.frame(
    a = factor(sample(letters[1:3], n, TRUE)),
    b = factor(sample(LETTERS[1:4], n, TRUE)),
    c = factor(sample(c("M","F"),   n, TRUE))
  )
  tgt <- list(
    a = setNames(c(0.4,0.35,0.25), letters[1:3]),
    b = setNames(c(0.3,0.3,0.2,0.2), LETTERS[1:4]),
    c = c(M=0.48, F=0.52)
  )
  r_cheby  <- suppressWarnings(harvest(df, tgt, method="chebyshev",
                                        max_iterations=500L, attach_weights=FALSE))
  r_raking <- suppressWarnings(harvest(df, tgt, method="raking",
                                        max_iterations=500L, attach_weights=FALSE))
  me_c <- attr(r_cheby,  "result")$max_error
  me_r <- attr(r_raking, "result")$max_error
  st_c <- attr(r_cheby,  "result")$status
  expect_equal(st_c, 0L,
    label="chebyshev must converge (status=0) on K=3")
  expect_true(is.finite(me_c),
    label="chebyshev max_error must be finite")
  expect_lte(me_c, me_r * 1.001 + 1e-10,
    label=sprintf("chebyshev (%.4e) must not exceed raking (%.4e)", me_c, me_r))
  expect_lt(me_c, 1e-3,
    label="chebyshev must converge to <1e-3 on K=3")
})

test_that("T_cheby_warm_fallback: chebyshev returns finite result even with marginal warm-start", {
  # With very few iterations, oris warm-start is weak but chebyshev should
  # still return a finite (if not converged) result without crashing.
  set.seed(7); n <- 1000L
  df  <- data.frame(x=factor(sample(letters[1:3],n,TRUE)),
                    y=factor(sample(c("M","F"),n,TRUE)))
  tgt <- list(x=c(a=0.3,b=0.4,c=0.3), y=c(M=0.5,F=0.5))
  r <- suppressWarnings(harvest(df, tgt, method="chebyshev",
                                 max_iterations=200L, attach_weights=FALSE))
  expect_true(is.finite(attr(r, "result")$max_error),
    label="chebyshev must return finite max_error (not NaN from bad warm-start)")
})

test_that("T_cheby_K4: chebyshev converges on K=4 overlapping-margin problem (ν fix)", {
  set.seed(7L); n <- 2000L
  df <- data.frame(
    a = factor(sample(3L, n, replace = TRUE)),
    b = factor(sample(4L, n, replace = TRUE)),
    c = factor(sample(3L, n, replace = TRUE)),
    d = factor(sample(2L, n, replace = TRUE))
  )
  tgt <- list(
    a = setNames(rep(1/3, 3L), as.character(1:3)),
    b = setNames(rep(1/4, 4L), as.character(1:4)),
    c = setNames(rep(1/3, 3L), as.character(1:3)),
    d = setNames(rep(1/2, 2L), as.character(1:2))
  )
  r <- suppressWarnings(
    harvest(df, tgt, method = "chebyshev", max_iterations = 300L,
            attach_weights = FALSE, verbose = 0L)
  )
  res <- attr(r, "result")
  expect_equal(res$status, 0L,
    label = sprintf("K=4 chebyshev: status=%d max_err=%.2e", res$status, res$max_error))
  expect_lt(res$max_error, 1e-3,
    label = sprintf("K=4 chebyshev: max_err=%.2e", res$max_error))
})

test_that("T_cheby_K9: chebyshev K=9 stepstone max_err <= greenkhorn", {
  skip_if_not_installed("arrow")
  skip_if_not_installed("jsonlite")
  skip_if(!file.exists(bench_path("stepstone_fulldata_bench_data.parquet")),
          "stepstone benchmark data not available")
  df  <- arrow::read_parquet(bench_path("stepstone_fulldata_bench_data.parquet"))
  df$uuid <- NULL
  tgt <- lapply(jsonlite::fromJSON(bench_path("stepstone_fulldata_bench_targets.json")),
                function(t) { t <- unlist(t); t / sum(t) })
  for (nm in names(tgt)) df[[nm]] <- factor(df[[nm]])
  r_c <- suppressWarnings(harvest(df, tgt, method="chebyshev",
                                   max_weight=5, min_weight=0, max_iterations=5000L,
                                   attach_weights=FALSE, verbose=0))
  r_g <- suppressWarnings(harvest(df, tgt, method="greenkhorn",
                                   max_weight=5, min_weight=0, max_iterations=5000L,
                                   attach_weights=FALSE, verbose=0))
  me_c <- attr(r_c, "result")$max_error
  me_g <- attr(r_g, "result")$max_error
  expect_equal(attr(r_c, "result")$status, 5L,
    label="no capped solution exists on K=9: early stop")
  expect_lte(me_c, me_g * 1.001 + 1e-10,
    label=sprintf("chebyshev (%.4e) must not exceed greenkhorn (%.4e)", me_c, me_g))
  expect_lte(me_c, 1.001 * .00118671)  # LP minimum (HiGHS)
})

# ──────────────────────────────────────────────────────────────────────────────
# CR-A2 (mxcl.2): the returned per-obs weights must REALIZE the calibrated cell
# masses X_out, i.e. Σ_{i∈c} w_i = X_out[c], so the achieved margins match the
# reported metrics. The default chebyshev path warm-starts unconditionally
# (r_bridge.cpp:738). The bug: X_warm.swap(X_init) (chebyshev.cpp:115) makes the
# exit denominator the WARM masses while st.weights are still design weights, so
# the exit mult = X_out/X_warm ≈ 1 returns ≈ the UNCALIBRATED design weights while
# res$max_error (from X_out) reports calibrated quality — a silent mismatch.
# Discriminator: recompute achieved margins from the RETURNED weights. Bug ⇒
# ≈ design proportions (err ≈ |design−target|, large). Fix ⇒ ≈ target (err small,
# matching res$max_error). Targets are chosen far from the design proportions.
# ──────────────────────────────────────────────────────────────────────────────

test_that("chebyshev warm-start: returned weights realize the calibrated margins, not design (CR-A2)", {
  set.seed(20260703)
  n <- 800L
  # Design proportions deliberately skewed FAR from the targets.
  a <- factor(sample(c("A", "B", "C"), n, replace = TRUE, prob = c(0.60, 0.25, 0.15)))
  b <- factor(sample(c("X", "Y"),      n, replace = TRUE, prob = c(0.70, 0.30)))
  data <- data.frame(a = a, b = b)
  target <- list(a = c(A = 0.40, B = 0.35, C = 0.25),
                 b = c(X = 0.50, Y = 0.50))

  w <- harvest(data, target, method = "chebyshev",
               min_weight = 0.01, max_weight = 100,
               attach_weights = FALSE, verbose = 0)
  r <- attr(w, "result")
  expect_equal(r$status, 0L, info = "chebyshev converges")

  # Achieved margins recomputed from the RETURNED per-obs weights.
  Wt <- sum(w)
  ach_a <- tapply(w, data$a, sum)[names(target$a)] / Wt
  ach_b <- tapply(w, data$b, sum)[names(target$b)] / Wt
  achieved_err <- max(abs(ach_a - target$a), abs(ach_b - target$b))

  # The returned weights must actually hit the targets (matching the reported
  # metric); the design proportions are ~0.2 away, so the bug fails this hard.
  expect_lt(achieved_err, 1e-3)
  # And the returned-weight error must agree with the reported X_out error.
  expect_lt(abs(achieved_err - r$max_error), 1e-3)
})

# GH1-F21 (leafblower-5gyp.23): the minimax optimum. LP minima from HiGHS (scipy linprog).
.f21_run <- function(f, ...) suppressWarnings(harvest(f$df, f$tg, method = "chebyshev", ...,
  design_weights = f[["d"]], convergence = list(metric = "max_err", absolute = 1e-9),
  max_iterations = 500L, attach_weights = FALSE))
.f21_err <- function(w, f) gh1_mxe(as.numeric(w), f$df, f$tg)
.f21_P <- function() {
  i <- 0:59
  list(df = data.frame(a = factor(ifelse(i %% 10 < 6, "p", ifelse(i %% 10 < 9, "q", "r"))),
                       b = factor(ifelse(i %% 5 == 0, "t", "s"))),
       tg = list(a = c(p = .3, q = .4, r = .3), b = c(s = .5, t = .5)),
       d = 0.5 + ((7 * i) %% 11) / 4)
}
.f21_C4 <- function(t) list(
  df = data.frame(a = factor(rep(c("x", "y", "z"), c(150, 90, 60))), b = factor(rep(c("s", "t"), 150))),
  tg = list(a = setNames(t, c("x", "y", "z")), b = c(s = .5, t = .5)))
.f21_small <- function() {
  skip_if_not(file.exists(test_path("fixtures/stepstone_small.parquet")), "fixtures/ is not in the built package")
  df <- as.data.frame(arrow::read_parquet(test_path("fixtures/stepstone_small.parquet")))
  tg <- readRDS(test_path("fixtures/stepstone_small_targets.rds"))
  list(df = as.data.frame(lapply(df[names(tg)], factor)), tg = tg)
}
.f21_gh1 <- function(g) list(df = g$d, tg = g$tg)

test_that("chebyshev returns the minimax optimum", {
  chk <- function(lab, f, lp, ...) {
    w <- .f21_run(f, ...); r <- attr(w, "result")
    expect_lte(.f21_err(w, f), lp * (1 + 1e-5) + 1e-9, label = paste(lab, "max_error"))
    expect_identical(r$status, if (lp == 0) 0L else 5L, label = paste(lab, "status"))
    expect_equal(r$convergence_used$solver_objective, r$max_error, tolerance = 0, label = lab)
  }
  j <- 0:19
  chk("P 1.5", .f21_P(), .2, max_weight = 1.5)
  chk("P 4", .f21_P(), .1, max_weight = 4)
  chk("G", list(df = data.frame(a = factor(rep(1:2, each = 50)), b = factor(rep(c("x", "y"), each = 50))),
                tg = list(a = c("1" = .5, "2" = .5), b = c(x = .8, y = .2))), .15, max_weight = 3)
  chk("R20", list(df = data.frame(a = factor(j %% 5), b = factor(j %/% 5)),
                  tg = list(a = setNames(c(.6, rep(.1, 4)), 0:4), b = setNames(rep(.25, 4), 0:3))),
      .2, max_weight = 2, bounds_mode = "unit")
  chk("C4", .f21_C4(c(.6, .4, 0)), 0, max_weight = Inf)
  chk("D2", .f21_C4(c(.6, .38, .02)), 0, min_weight = .1, max_weight = Inf)
  chk("C1", list(df = data.frame(a = factor(rep(c("x", "z"), each = 50))), tg = list(a = c(x = 1, z = 0))),
      .1, min_weight = .2, max_weight = Inf)
  chk("six rows", list(df = data.frame(a = factor(c(1, 1, 1, 2, 1, 1)), b = factor(rep(1, 6))),
                       tg = list(a = c("1" = .5, "2" = .5), b = c("1" = 1))), 0, max_weight = 3, bounds_mode = "unit")
  # GH1-F39: a cell of small design mass whose optimum needs it at weight 1.1 or more.
  for (d1 in c(.1, 1e-5))
    chk(paste("S5", d1), list(df = data.frame(a = factor(c(1, 1, 2, 2)), b = factor(c(1, 2, 1, 2))),
        tg = list(a = c("1" = .6, "2" = .4), b = c("1" = .5, "2" = .5)), d = c(d1, 4/3, 4/3, 4/3)), 0, max_weight = 1.3)
  # GH1-F49: the design mass of category 2 is s times that of category 1.
  for (s in c(1, 1e-18, 1e-20, 1e-300))
    chk(paste("F0", s), list(df = data.frame(a = factor(rep(1:2, each = 200)), b = factor(rep(1:2, 200))),
        tg = list(a = c("1" = .5, "2" = .5), b = c("1" = .5, "2" = .5)), d = rep(c(1, s), each = 200)), 0, max_weight = 5)
  gen <- .f21_gh1(gh1_gen_small())
  chk("gen 2", gen, 8.299326795e-3, max_weight = 2)
  chk("gen 4", gen, 3.068822237e-3, max_weight = 4)
  k5 <- .f21_gh1(gh1_k5(1))
  chk("k5 2", k5, .36533333334, max_weight = 2)
  chk("k5 3", k5, .3, max_weight = 3)
  skip_if_not_installed("arrow")
  small <- .f21_small()
  chk("small 3", small, 2.039336473e-4, max_weight = 3)
  chk("small 5", small, 1.393633456e-4, max_weight = 5)
})

test_that("chebyshev meets reachable targets of margins with NA rows", {
  for (s in 1:3) {
    f <- withr::with_seed(s, {
      n <- 400; a <- sample(letters[1:3], n, TRUE); b <- sample(LETTERS[1:4], n, TRUE)
      k <- sample(c("u", "v"), n, TRUE); b[sample(n, 60)] <- NA
      if (s == 2) a[sample(n, 30)] <- NA
      list(df = data.frame(a = factor(a), b = factor(b), k = factor(k)),
           tg = list(a = c(a = .5, b = .3, c = .2), b = c(A = .4, B = .3, C = .2, D = .1), k = c(u = .7, v = .3)))
    })
    r <- attr(.f21_run(f, max_weight = 4), "result")
    expect_identical(r$status, 0L, label = paste("seed", s)); expect_lt(r$max_error, 1e-8)
  }
})

test_that("last-bit changes of the input do not change chebyshev's fit", {
  moves <- function(f, ...) {
    n <- nrow(f$df); d <- if (is.null(f[["d"]])) rep(1, n) else f[["d"]]; w0 <- .f21_run(f, ...)
    bits <- function(x) x * (1 + sample(-1:1, length(x), TRUE) * 2^-52)
    withr::with_seed(5, apply(vapply(1:20, function(i) {
      g <- f; g$d <- bits(d); g$tg <- lapply(f$tg, bits); w <- .f21_run(g, ...)
      c(abs(.f21_err(w, f) - .f21_err(w0, f)), max(abs(as.numeric(w) - as.numeric(w0))))
    }, c(0, 0)), 1, max))
  }
  expect_lt(moves(.f21_gh1(gh1_gen_small()), max_weight = 4)[1], 1e-8)
})

test_that("the margin KL decides between candidates of equal max_err", {
  # Sweeps 1 and 2 of oris both reach max_error .2; sweep 1 has margin KL .18685.
  f <- .f21_P()
  for (m in c("oris", "chebyshev")) {
    w <- suppressWarnings(harvest(f$df, f$tg, method = m, max_weight = 1.5, min_weight = 0,
      design_weights = f[["d"]], convergence = list(metric = "max_err", absolute = 1e-9),
      max_iterations = 50L, attach_weights = FALSE))
    expect_equal(.f21_err(w, f), .2, tolerance = 1e-12, label = m)
    expect_lt(gh1_mkl_solver(as.numeric(w), f$df, f$tg), .1618, label = m)
  }
})

# GH1-F94: at the end of a run the weights of the cells reach 1e13 and the matrix loses its last digits.
test_that("chebyshev reports the best fit, not a failure, when rounding ends the run", {
  run <- function(d, tg, ...) attr(suppressWarnings(harvest(d, tg, method = "chebyshev", ...,
    max_iterations = 500L, attach_weights = FALSE, convergence = list(metric = "max_err", absolute = 1e-9))), "result")
  # The dual bound proves a max_error of at least 6.9e-5.
  r <- run(data.frame(a = c(NA, "b", "c", NA, NA, "b", NA, NA, "e", "d", "e", "b")),
           list(a = c(b = .3745, c = .2505, d = .1748, e = .2002)), min_weight = .8, max_weight = 2)
  expect_identical(r$status, 5L); expect_lte(r$max_error, 1.12e-4)
  problem <- function(seed) withr::with_seed(seed, {
    K <- sample(6, 1); n <- sample(c(6, 12, 30, 100), 1); v <- letters[1:K]
    lo <- sample(c(0, .2, .5, .8), 1); hi <- sample(c(1.05, 1.2, 1.4, 2, 4, Inf), 1)
    d <- as.data.frame(setNames(lapply(v, function(k) sample(letters[seq_len(sample(2:6, 1))], n, TRUE)), v))
    for (k in v) if (runif(1) < .8) d[[k]][sample(n, ceiling(runif(1, .05, .9) * n))] <- NA
    tg <- lapply(d, function(x) {
      l <- sort(unique(x)); t <- rexp(length(l))^sample(c(1, 3, 8), 1)
      if (runif(1) < .2 && length(l) > 1) t[1] <- 0
      setNames(t / sum(t), l) })
    list(d = d, tg = tg, lo = lo, hi = hi, dw = exp(rnorm(n, 0, sample(c(0, .5, 2, 6), 1)))) })
  # The smallest max_err of each problem, rounded up (GH1-F102; HiGHS, generalized Dinkelbach method). In 1021
  # the non-missing weight of a margin must fall step by step. 26837 has a solution at the rounding level.
  limit <- c("2885" = .38954, "6055" = .25793, "7229" = 1.04e-4, "7512" = .00969, "26837" = 1e-6, "26257" = 1.399e-4,
             "1021" = .00133)
  for (s in names(limit)) {
    p <- problem(as.integer(s))
    r <- run(p$d, p$tg, min_weight = p$lo, max_weight = p$hi, design_weights = p$dw,
             bounds_mode = if (as.integer(s) %% 2) "cell" else "unit")
    expect_identical(r$status, 5L, label = paste("seed", s))
    expect_lte(r$max_error, limit[[s]], label = paste("seed", s))
  }
})

test_that("chebyshev returns the smallest reported max_err when a margin has missing rows", {
  # By hand: x and the missing q rows stay at .5. With y = the weight of the y rows, both errors are equal at
  # 3 / (3 + y) - .05 = (y - 1.9) / 17.
  n  <- c(4, 2, 4, 6, 1)
  df <- data.frame(a = rep(c("x", "x", "y", NA, NA), n), b = rep(c("p", "q", "q", "p", "q"), n))
  best <- ((sqrt(1.95^2 + 4 * 54.15) - 1.95) / 2 - 1.9) / 17
  for (mode in c("cell", "unit")) {
    w <- suppressWarnings(harvest(df, list(a = c(x = .05, y = .95), b = c(p = .8, q = .2)), method = "chebyshev",
      min_weight = .5, max_weight = 2, bounds_mode = mode, max_iterations = 500L, attach_weights = FALSE,
      convergence = list(metric = "max_err", absolute = 1e-9)))
    r <- attr(w, "result")
    expect_identical(r$status, 5L, label = mode)
    expect_equal(r$max_error, best, tolerance = 1e-6, label = mode)
    expect_lte(max(w), 2 * (1 + 1e-12), label = mode)
    expect_gte(min(w), .5 * (1 - 1e-12), label = mode)
    expect_equal(sum(w), 17, tolerance = 1e-12, label = mode)
  }
})

test_that("chebyshev ends when rows without any category can hold all the weight", {
  # The two targets ask for opposite shares of the same rows, so .25 is the minimum. The row without a
  # category can take the whole total, so no lower bound above 0 has a proof.
  for (n in c(1L, 40L)) {
    df <- data.frame(a = rep(c("x", "y", NA), n), b = rep(c("x", "y", NA), n))
    r <- attr(suppressWarnings(harvest(df, list(a = c(x = .25, y = .75), b = c(x = .75, y = .25)), method = "chebyshev",
      min_weight = 0, max_weight = 3, max_iterations = 500L, attach_weights = FALSE,
      convergence = list(metric = "max_err", absolute = 1e-9))), "result")
    expect_identical(r$status, 5L); expect_equal(r$max_error, .25, tolerance = 1e-6); expect_lt(r$iterations, 100L)
  }
})

test_that("chebyshev reaches the smallest max_err when most first steps are short", {
  # GH1-F110. The minimum is from HiGHS. A corrector of full size gave steps of almost no length; the run
  # then ended after 9 steps with the start weights and a max_err of .129.
  n <- 600L; u <- numeric(n * 5L + 40L); x <- 60
  for (i in seq_along(u)) { x <- (16807 * x) %% 2147483647; u[i] <- x / 2147483647 }
  g <- matrix(floor(8 * u[seq_len(n * 5L)]^1.5), n); t <- matrix(.02 - log(u[-seq_len(n * 5L)]), 8)
  df <- as.data.frame(lapply(setNames(1:5, paste0("m", 1:5)), function(k) letters[g[, k] + 1]))
  tg <- lapply(setNames(1:5, names(df)), function(k) setNames(t[, k] / sum(t[, k]), letters[1:8]))
  w <- suppressWarnings(harvest(df, tg, method = "chebyshev", min_weight = 0, max_weight = 20,
    max_iterations = 500L, attach_weights = FALSE, convergence = list(metric = "max_err", absolute = 1e-9)))
  expect_equal(attr(w, "result")$max_error, .0322032448, tolerance = 1e-5)
  expect_lte(max(w), 20 * (1 + 1e-12))
})

# GH1-F115: many weights can reach the smallest max_error. chebyshev returns those with the lowest margin KL.
.f115_run <- function(d, tg, ...) attr(suppressWarnings(harvest(d, tg, method = "chebyshev", max_weight = 1.5,
  attach_weights = FALSE, ...)), "result")

test_that("chebyshev returns the lowest margin KL at the smallest max_error", {
  # Rows per cell of x by y. The smallest max_error and the lowest KL at it are from clarabel.
  d <- expand.grid(x = c("a", "b", "c"), y = c("s", "t", "u"), stringsAsFactors = FALSE)
  chk <- function(n, x, y, err, kl) {
    r <- .f115_run(d[rep(1:9, n), ], list(x = setNames(x, c("a", "b", "c")), y = setNames(y, c("s", "t", "u"))))
    expect_lte(r$max_error, err * (1 + 1e-6))
    expect_lte(r$margin_kl, kl * 1.03)
    expect_identical(r$status, 5L)
  }
  chk(c(2, 3, 1, 3, 1, 1, 5, 6, 3), c(.5, .1, .4), c(.6, .3, .1), .24, .25333459)
  chk(c(2, 6, 1, 3, 1, 6, 5, 2, 2), c(.1, .2, .7), c(.5, .2, .3), .2178571429, .13401882)
})

test_that("chebyshev lowers the margin KL at the smallest max_error with missing rows", {
  v <- function(s) { x <- strsplit(s, "")[[1]]; x[x == "."] <- NA; x }
  d <- data.frame(a = v("211421221112114341442111.441114323121244.4134423242143414131"),
                  b = v("2232.53123351121223222124223222352.325.222112231122222213352"),
                  c = v("121212121221122121112222212122..2112221222121121222222221222"))
  w <- c(2.43, 1.82, .72, .49, .68, .29, 2.74, .38, .45, .79, 2.08, 1.09, .73, .98, .97, 1.8, .34, 1.53, .2, 1.85,
         .96, .58, .81, 1.04, .85, 1.27, 2.02, 3.05, .79, .88, .36, 1.13, 1.03, 2.39, 1.45, 1.51, 1.1, .78, .47, .32,
         1.29, 2.02, 2.61, 1.41, .79, .54, .56, .68, .59, .29, 1.18, .87, 1.04, 1.21, .89, 2.21, .83, 1.6, 1.4, .88)
  tg <- list(a = c("1" = .3414, "2" = .1, "3" = .1045, "4" = .4541),
             b = c("1" = .0177, "2" = .3667, "3" = .2636, "4" = .0083, "5" = .3437), c = c("1" = .035, "2" = .965))
  tg$b <- tg$b / sum(tg$b)
  r <- .f115_run(d, tg, design_weights = w)
  # Without the choice by KL: max_error .208565215867 and margin KL .4830.
  expect_lte(r$max_error, .208565215867 * (1 + 1e-5))
  expect_lte(r$margin_kl, .32)
})

test_that("a larger budget does not raise chebyshev's margin KL", {
  # Rows are the categories of b, columns those of a; the last of each is missing.
  n <- c(8, 8, 4, 7,  9, 4, 1, 8,  4, 10, 9, 1,  9, 7, 6, 4)
  d <- data.frame(a = rep(rep(c("1", "2", "3", NA), 4), n), b = rep(rep(c("1", "2", "3", NA), each = 4), n))
  tg <- list(a = c("1" = 64, "2" = 91, "3" = 13) / 168, b = c("1" = 27, "2" = 12, "3" = 29) / 68)
  r <- lapply(c(62L, 500L), function(b) .f115_run(d, tg, max_iterations = b,
                                                  convergence = list(metric = "max_err", absolute = 1e-9)))
  expect_lte(r[[2]]$margin_kl, r[[1]]$margin_kl)
  expect_lte(r[[2]]$max_error, r[[1]]$max_error * (1 + 1e-9))
})
