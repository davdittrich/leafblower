# tests/testthat/test-chebyshev.R
# RED tests for chebyshev Mehrotra warm-start rewrite + greg quality warning

test_that("T_greg_warn: greg warns when max_err > 5% on K=5 tight-bounds problem", {
  set.seed(99); n <- 3000L
  df <- data.frame(
    a = factor(sample(letters[1:4], n, TRUE)),
    b = factor(sample(LETTERS[1:3], n, TRUE)),
    c = factor(sample(c("x","y"),   n, TRUE)),
    d = factor(sample(c("M","F"),   n, TRUE)),
    e = factor(sample(c("Y","O"),   n, TRUE))
  )
  tgt <- list(
    a = setNames(c(0.4,0.3,0.2,0.1), letters[1:4]),
    b = setNames(c(0.5,0.3,0.2),     LETTERS[1:3]),
    c = c(x=0.6,y=0.4), d = c(M=0.45,F=0.55), e = c(Y=0.55,O=0.45)
  )
  expect_warning(
    harvest(df, tgt, method="greg", max_weight=1.4, min_weight=0,
            max_iterations=50L, attach_weights=FALSE),
    regexp="greg.*unreliable|greg.*max_err",
    label="greg must warn on K=5 tight-bounds (max_err expected >5%)")
})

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
