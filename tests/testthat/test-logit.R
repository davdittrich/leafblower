test_that("F(0) = 1 for logit link", {
  expect_equal(.Call("C_logit_F_at_zero", 0.5, 5.0), 1.0, tolerance = 1e-12)
})

test_that("F(u) stays in [L,U] for logit link", {
  vals <- .Call("C_logit_range_check", 0.5, 5.0, as.double(seq(-10, 10, by=0.5)))
  expect_true(all(vals >= 0.5 - 1e-12))
  expect_true(all(vals <= 5.0 + 1e-12))
})

test_that("H prime equals F for logit link (numerical diff)", {
  result <- .Call("C_logit_Hprime_check", 0.5, 5.0, 1.0)
  expect_equal(result, 0.0, tolerance = 1e-8)
})

test_that("exp link: F(u) = exp(u)", {
  expect_equal(.Call("C_logit_F_at_zero", 0.0, Inf), 1.0, tolerance = 1e-12)
})

test_that("H'(u) = F(u) holds near safe_exp clamp boundary (u=559 for L=0,U=5)", {
  # logit_scale = (5-0)/((5-1)*(1-0)) = 1.25
  # logit_scale * 559 = 698.75 (just below the safe_exp clamp at 700)
  # safe_exp clamp preserves H'(u) = F(u) because both F and H use the same
  # safe_exp(logit_scale*u) value; the algebraic identity is maintained.
  result <- .Call("C_logit_Hprime_check", 0.0, 5.0, 559.0)
  expect_equal(result, 0.0, tolerance = 1e-4)  # wider tol: finite-diff truncation error near saturation (F(u)≈U=5)
})

# ---------------------------------------------------------------------------
# eb79.3 (T3): a converged logit solution recovers every margin target and has finite weights
# inside [min_weight, max_weight]. On the collinear K >= 6 fixture this also shows that the
# multipliers do not drift along the null space of the margins.
# ---------------------------------------------------------------------------

test_that("eb79.3: K>=2 logit converges to a valid fixed point (targets recovered, in-bounds)", {
  library(leafblower)
  set.seed(11)
  n <- 300
  data <- data.frame(
    a = factor(sample(c("1", "2", "3"), n, replace = TRUE)),
    b = factor(sample(c("x", "y"), n, replace = TRUE))
  )
  target <- list(a = c("1" = 1/3, "2" = 1/3, "3" = 1/3), b = c(x = 0.5, y = 0.5))
  w <- harvest(data, target, method = "logit", min_weight = 0.2, max_weight = 5,
               max_iterations = 500L, attach_weights = FALSE)
  r <- attr(w, "result")

  expect_equal(r$status, 0L, label = "status must be RK_OK=0")
  expect_true(all(is.finite(w)), label = "all weights finite (no λ blowup)")
  expect_true(all(w >= 0.2 - 1e-9 & w <= 5 + 1e-9), label = "weights within bounds")

  # Fixed-point invariant: weighted margins recover targets * n.
  expect_equal(sum(w[data$a == "1"]), n/3, tolerance = 1e-4)
  expect_equal(sum(w[data$b == "x"]), n/2, tolerance = 1e-4)
  expect_equal(sum(w), n, tolerance = 1e-6)

  # 14 steps before GH1-F88. Any later rise trips the limit.
  ITERS_PREFIX_K2 <- 14L
  expect_lte(r$iterations, ITERS_PREFIX_K2)
})

test_that("eb79.3: collinear K>=6 fixture — no λ null-space blowup (agy RISK)", {
  library(leafblower)
  set.seed(23)
  n <- 200
  base <- factor(c(rep("A", n/2), rep("B", n/2)))
  base2 <- factor(rep(c("P", "Q", "P", "Q"), length.out = n))  # 50/50, orthogonal-ish to base
  # 6 margins, deliberately rank-deficient: v1..v3 are identical copies of base
  # (perfectly collinear), v4..v6 identical copies of base2 → AA^T is rank-3
  # (basis {1_A,1_B,1_P,1_Q} with the single dependency 1_A+1_B=1_P+1_Q=𝟙) embedded
  # in a 12-column dual space, i.e. a large null space.
  data <- data.frame(
    v1 = base, v2 = base, v3 = base,
    v4 = base2, v5 = base2, v6 = base2
  )
  tgt_ab <- c(A = 0.5, B = 0.5)
  tgt_pq <- c(P = 0.5, Q = 0.5)
  target <- list(v1 = tgt_ab, v2 = tgt_ab, v3 = tgt_ab,
                 v4 = tgt_pq, v5 = tgt_pq, v6 = tgt_pq)

  w <- harvest(data, target, method = "logit", min_weight = 0.1, max_weight = 10,
               max_iterations = 500L, attach_weights = FALSE)
  r <- attr(w, "result")

  # (b) Observable guard for the agy RISK: finite, in-bounds weights.
  expect_true(all(is.finite(w)),
              label = "collinear fixture: weights finite (no catastrophic cancellation in z_c)")
  expect_true(all(w >= 0.1 - 1e-9 & w <= 10 + 1e-9),
              label = "collinear fixture: weights within bounds (no null-space λ drift blowup)")

  # The fixture is consistent and feasible: base and base2 each split 50/50, so the design
  # weights (w == 1) already meet all 6 redundant margins with sum n. logit starts there.
  expect_equal(r$status, 0L,
    label = "collinear (consistent): converges to feasible optimum (eb79.18 E2)")
  expect_equal(sum(w), n, tolerance = 1e-6)
  # Every margin met in absolute-count space (design weights w==1 are optimal).
  expect_lt(r$max_error, 1e-6)
})

# ---------------------------------------------------------------------------
# eb79.16 (E1): scale-aware logit convergence + absolute-space reported error.
# The convergence gate and residual-class reported fields (max_error,
# best_error, mean_error, grake_norm) are computed against the true target
# total n, not the current weight sum. kl/chi2 stay proportion-space.
# ---------------------------------------------------------------------------

test_that("eb79.18: consistent collinear fixture converges to the feasible optimum (Sum(w)==n)", {
  library(leafblower)
  set.seed(23)
  n <- 200
  base <- factor(c(rep("A", n/2), rep("B", n/2)))
  base2 <- factor(rep(c("P", "Q", "P", "Q"), length.out = n))
  data <- data.frame(
    v1 = base, v2 = base, v3 = base,
    v4 = base2, v5 = base2, v6 = base2
  )
  tgt_ab <- c(A = 0.5, B = 0.5)
  tgt_pq <- c(P = 0.5, Q = 0.5)
  target <- list(v1 = tgt_ab, v2 = tgt_ab, v3 = tgt_ab,
                 v4 = tgt_pq, v5 = tgt_pq, v6 = tgt_pq)

  w <- harvest(data, target, method = "logit", min_weight = 0.1, max_weight = 10,
               max_iterations = 500L, attach_weights = FALSE)
  r <- attr(w, "result")

  # logit starts at the design weights, which meet all 6 redundant margins with sum n.
  expect_equal(r$status, 0L, label = "consistent collinear: converges (eb79.18 E2)")
  expect_equal(sum(w), n, tolerance = 1e-6)
  expect_lt(r$max_error, 1e-6)
})

test_that("eb79.18: INCONSISTENT redundant margins stay honestly infeasible (STALL, not false success)", {
  library(leafblower)
  set.seed(23)
  n <- 200
  base <- factor(c(rep("A", n/2), rep("B", n/2)))
  # v1 and v2 are the SAME variable (base) with CONTRADICTORY targets: 0.5/0.5 vs
  # 0.8/0.2. No weighting can satisfy both — genuinely infeasible.
  data <- data.frame(v1 = base, v2 = base)
  target <- list(v1 = c(A = 0.5, B = 0.5), v2 = c(A = 0.8, B = 0.2))

  w <- suppressWarnings(harvest(data, target, method = "logit", min_weight = 0.1,
               max_weight = 10, max_iterations = 500L, attach_weights = FALSE))
  r <- attr(w, "result")
  expect_true(r$status != 0L, label = "inconsistent collinear: honest STALL/INFEAS")
  expect_gt(r$max_error, 0.05)
})

test_that("eb79.18: consistent collinear with HETEROGENEOUS design weights still reaches feasibility", {
  library(leafblower)
  set.seed(23)
  n <- 200
  base <- factor(c(rep("A", n/2), rep("B", n/2)))
  base2 <- factor(rep(c("P", "Q", "P", "Q"), length.out = n))
  data <- data.frame(v1 = base, v2 = base, v3 = base2, v4 = base2)
  target <- list(v1 = c(A = 0.5, B = 0.5), v2 = c(A = 0.5, B = 0.5),
                 v3 = c(P = 0.5, Q = 0.5), v4 = c(P = 0.5, Q = 0.5))
  # Unequal design weights: the start does not meet the targets, the run must still reach them.
  base_w <- runif(n, 0.5, 2.0)
  w <- harvest(data, target, method = "logit", design_weights = base_w,
               min_weight = 0.05, max_weight = 20, max_iterations = 500L,
               attach_weights = FALSE)
  r <- attr(w, "result")
  # Feasible (consistent) redundant margins: solver must converge, not STALL.
  expect_equal(r$status, 0L, label = "heterogeneous consistent collinear: converges (eb79.18)")
  expect_lt(r$max_error, 1e-4)
})

test_that("eb79.16: non-default convergence cfg on a feasible fixture still converges (no spurious STALL)", {
  library(leafblower)
  set.seed(11)
  n <- 300
  data <- data.frame(
    a = factor(sample(c("1", "2", "3"), n, replace = TRUE)),
    b = factor(sample(c("x", "y"), n, replace = TRUE))
  )
  target <- list(a = c("1" = 1/3, "2" = 1/3, "3" = 1/3), b = c(x = 0.5, y = 0.5))

  # metric = "kl": absolute gate must not flip a legitimately-converged case.
  w_kl <- harvest(data, target, method = "logit", min_weight = 0.2, max_weight = 5,
                  max_iterations = 500L, attach_weights = FALSE,
                  convergence = list(metric = "kl"))
  r_kl <- attr(w_kl, "result")
  expect_equal(r_kl$status, 0L, label = "metric=kl feasible fixture: status RK_OK=0")
  expect_equal(sum(w_kl), n, tolerance = 1e-6)

  # absolute shorthand (metric="max_err", rule="threshold"): the absolute gate
  # scales with the user tol and must NOT spuriously flip a feasible case.
  w_thr <- harvest(data, target, method = "logit", min_weight = 0.2, max_weight = 5,
                   max_iterations = 500L, attach_weights = FALSE,
                   convergence = list(metric = "max_err", absolute = 1e-3))
  r_thr <- attr(w_thr, "result")
  expect_equal(r_thr$status, 0L, label = "absolute-rule feasible fixture: status RK_OK=0")
  # Loose user tol (absolute=1e-3): the absolute gate stops at max_abs_resid<=1e-3*n,
  # so Sum(w) is within the user's chosen tolerance of n (NOT machine-exact) — the
  # point of this test is that a feasible case is NOT spuriously flipped to STALL.
  expect_equal(sum(w_thr), n, tolerance = 1e-2)
})

test_that("eb79.16: tight-but-feasible fixture converges (status=0, Sum(w)=n)", {
  library(leafblower)
  set.seed(11)
  n <- 300
  data <- data.frame(
    a = factor(sample(c("1", "2", "3"), n, replace = TRUE)),
    b = factor(sample(c("x", "y"), n, replace = TRUE))
  )
  target <- list(a = c("1" = 1/3, "2" = 1/3, "3" = 1/3), b = c(x = 0.5, y = 0.5))
  w <- harvest(data, target, method = "logit", min_weight = 0.2, max_weight = 5,
               max_iterations = 500L, attach_weights = FALSE)
  r <- attr(w, "result")
  expect_equal(r$status, 0L, label = "tight-but-feasible: status RK_OK=0")
  expect_equal(sum(w), n, tolerance = 1e-6)
})

test_that("eb79.20: logit populates l1_weight_change = mean(|w - 1|) (was struct default)", {
  library(leafblower)
  # Deterministic skewed-but-feasible fixture (no RNG) — bit-identical to the Python
  # parity test (test_python.py test_logit_l1_and_objective_populated_eb79_20): data
  # 60/40, targets 45/55 → calibration moves weights off the design value of 1, so
  # l1_weight_change is strictly positive and the hand-check below is real (not 0==0).
  n <- 400
  data <- data.frame(
    a = factor(c(rep("x", 240), rep("y", 160))),
    b = factor(ifelse((seq_len(n) - 1L) %% 100L < 60L, "p", "q"))
  )
  target <- list(a = c(x = 0.45, y = 0.55), b = c(p = 0.45, q = 0.55))
  w <- harvest(data, target, method = "logit", min_weight = 0.2, max_weight = 5,
               max_iterations = 500L, attach_weights = FALSE)
  r <- attr(w, "result")
  expect_equal(r$status, 0L, label = "skewed-feasible: status RK_OK=0")

  # l1_weight_change = Σ_i|Δw|/n. Default design weights are 1 (Σw=n), so the
  # calibrated-minus-design L1 equals mean(|w - 1|). Was left at 0 (struct default)
  # before eb79.20; now populated in logit_calib.cpp exit block.
  expect_true(is.finite(r$l1_weight_change))
  expect_gt(r$l1_weight_change, 0)                                   # weights actually moved
  expect_equal(r$l1_weight_change, mean(abs(w - 1)), tolerance = 1e-6)
})

test_that("eb79.22: cleanly-converging collinear-feasible problem reports OK, not spurious BUDGET", {
  library(leafblower)
  # Skewed-but-feasible with 4 collinear (redundant) margins. The residual shrinks
  # monotonically to ~0 (feasible), but pre-eb79.22 the default gate ALSO required the
  # improvement/plateau rule — which never fires on monotone convergence — so the solver
  # reached the optimum yet ran to the 50-iter cap and reported status=4 (BUDGET). eb79.22
  # makes absolute-count feasibility SUFFICIENT for OK-convergence.
  set.seed(41); n <- 400
  av <- factor(sample(c("x", "y"), n, TRUE, prob = c(0.6, 0.4)))
  bv <- factor(sample(c("p", "q"), n, TRUE, prob = c(0.6, 0.4)))
  d <- data.frame(a1 = av, a2 = av, a3 = av, a4 = av, b = bv)
  t <- list(a1 = c(x = 0.45, y = 0.55), a2 = c(x = 0.45, y = 0.55),
            a3 = c(x = 0.45, y = 0.55), a4 = c(x = 0.45, y = 0.55), b = c(p = 0.5, q = 0.5))
  w <- harvest(d, t, method = "logit", min_weight = 0.1, max_weight = 3,
               max_iterations = 50L, attach_weights = FALSE)
  r <- attr(w, "result")
  expect_equal(r$status, 0L, label = "feasible collinear: OK, not BUDGET (eb79.22)")
  expect_lt(r$iterations, 50L)                        # converged before the cap
  # margins met in absolute-count space (the OK criterion)
  amax <- 0
  for (v in names(t)) for (lv in names(t[[v]]))
    amax <- max(amax, abs(sum(w[d[[v]] == lv]) - t[[v]][[lv]] * n))
  expect_lt(amax, 1e-6 * n)
})

test_that("eb79.22/23: a margin out of reach of the cap gives status 5 and the cap, never a false OK", {
  # The rows of y hold at most 1.5 each, below the 0.6 * 400 = 240 that y needs.
  set.seed(41); n <- 400
  av <- factor(sample(c("x", "y"), n, TRUE, prob = c(0.8, 0.2)))
  bv <- factor(sample(c("p", "q"), n, TRUE, prob = c(0.75, 0.25)))
  d <- data.frame(a1 = av, a2 = av, a3 = av, a4 = av, b = bv)
  t <- list(a1 = c(x = 0.4, y = 0.6), a2 = c(x = 0.4, y = 0.6),
            a3 = c(x = 0.4, y = 0.6), a4 = c(x = 0.4, y = 0.6), b = c(p = 0.5, q = 0.5))
  w <- suppressWarnings(harvest(d, t, method = "logit", min_weight = 0.1, max_weight = 1.5,
                                attach_weights = FALSE))
  expect_identical(attr(w, "result")$status, 5L)
  expect_lte(max(w), 1.5 + 1e-9)
  expect_equal(sum(w), n, tolerance = 1e-9)
})

test_that("eb79.23: feasible / borderline-corner logit NOT flagged infeasible (no false INFEAS)", {
  library(leafblower)
  set.seed(41); n <- 400
  av <- factor(sample(c("x", "y"), n, TRUE, prob = c(0.8, 0.2)))
  bv <- factor(sample(c("p", "q"), n, TRUE, prob = c(0.75, 0.25)))
  d <- data.frame(a1 = av, a2 = av, a3 = av, a4 = av, b = bv)
  t <- list(a1 = c(x = 0.4, y = 0.6), a2 = c(x = 0.4, y = 0.6),
            a3 = c(x = 0.4, y = 0.6), a4 = c(x = 0.4, y = 0.6), b = c(p = 0.5, q = 0.5))
  # mw=3 makes y reachable (borderline: max y mass ≈ target); must NOT be flagged INFEAS —
  # solvable, falls through to the Newton loop (status 0/4/5, NOT the 2/3 error path).
  w <- suppressWarnings(harvest(d, t, method = "logit", min_weight = 0.1, max_weight = 3,
                                max_iterations = 50L, attach_weights = FALSE))
  expect_true(attr(w, "result")$status %in% c(0L, 4L, 5L),
              label = "feasible/corner NOT flagged INFEAS(2)/BADARG(3)")
})

# ---------------------------------------------------------------------------
# GH1-F34 (leafblower-5gyp.36, .48): targets that no capped weighting can meet give the best
# reached weights with status 5; status 0 only when the selected metric meets its tolerance.
# ---------------------------------------------------------------------------

.f34_logit <- function(df, tg, ...) {
  w <- suppressWarnings(harvest(df, tg, method = "logit", attach_weights = FALSE, ...))
  list(w = as.numeric(w), r = attr(w, "result"))
}

test_that("F34: a category above its capacity gets the best capped weights and status 5", {
  a <- factor(c("x", "z", "z")); b <- factor(c("s", "t", "t"))
  cases <- list(
    C2  = list(data.frame(a), list(a = c(x = 1, z = 0)), 1 / 3),
    C2m = list(data.frame(a, b), list(a = c(x = 1, z = 0), b = c(s = .5, t = .5)), 1 / 3),
    C2b = list(data.frame(a), list(a = c(x = .9, z = .1)), .9 - 2 / 3))
  for (nm in names(cases)) {
    x <- cases[[nm]]
    o <- .f34_logit(x[[1]], x[[2]], max_weight = 2, min_weight = 0)
    expect_identical(o$r$status, 5L, label = nm)
    expect_equal(o$w, c(2, .5, .5), tolerance = 1e-3, label = nm)
    expect_equal(o$r$max_error, x[[3]], tolerance = 1e-3, label = nm)
    expect_lte(max(o$w), 2 + 1e-9, label = nm)
  }
})

test_that("F34: margins that conflict only together stop with status 5, on the last step with 4", {
  df <- data.frame(a = factor(rep(c("1", "2"), c(90, 10))),
                   b = factor(rep(c("x", "y", "x", "y"), c(85, 5, 5, 5))))
  tg <- list(a = c("1" = .5, "2" = .5), b = c(x = .9, y = .1))
  o <- .f34_logit(df, tg, max_weight = 6, min_weight = .2)
  expect_identical(o$r$status, 5L)
  expect_lte(o$r$max_error, .05503)
  expect_lt(o$r$iterations, 100L)
  last <- .f34_logit(df, tg, max_weight = 6, min_weight = .2, max_iterations = o$r$iterations)
  expect_identical(last$r$status, 4L)
  expect_identical(last$w, o$w)
  # The stop does not read the tolerance.
  expect_identical(.f34_logit(df, tg, max_weight = 6, min_weight = .2,
                              convergence = list(metric = "max_err", absolute = 1e-300))$r$iterations, o$r$iterations)
})

test_that("F34: status 0 needs the selected metric below its tolerance", {
  i <- 0:399
  df <- data.frame(a = factor(c("a", "b", "c")[1 + (i %% 10 >= 6) + (i %% 10 >= 9)]),
                   b = factor(LETTERS[1:4][1 + (i %% 7 >= 4) + (i %% 7 >= 5) + (i %% 7 >= 6)]))
  tg <- list(a = c(a = .3, b = .4, c = .3), b = c(A = .25, B = .25, C = .25, D = .25))
  o <- .f34_logit(df, tg, max_weight = 8,
                  convergence = list(metric = "chi2", rule = "threshold", absolute = .01))
  expect_identical(o$r$status, 0L)
  expect_lt(o$r$chi2, .01)
  expect_identical(o$r$convergence_used$metric, "chi2")
  expect_identical(o$r$convergence_used$rule, "threshold")
  expect_identical(o$r$convergence_used$tol, .01)
})

test_that("F34: a small solvable problem close to its bounds is solved (GH1-F84, F86: in few steps)", {
  r <- function(s) factor(strsplit(s, "")[[1]])
  d <- data.frame(v1 = r("002022202002211200020220020220"), v2 = r("001100201100110000010001000210"),
                  v3 = r("100010001000000010010000100100"), v4 = r("111100111111110111010100111101"))
  dw <- c(0.43542736875290183, 0.0020708162868155805, 0, 0.010045049594735688, 0.024784026767412662, 0.0065881698799337063,
    4.8394771173468225, 0.77015783846511776, 0.35689523594777856, 0.048183267588361126, 7.0580280948987708, 0.1188036586659926, 0,
    2.7696137841073698, 0.15344616112450057, 0.99694364728894458, 0.080077848722104827, 0.75520074600844189, 0, 0.13781618233083393,
    0.0065892482917510294, 0.039278790729078979, 0.74437993907222122, 0.61405640614738077, 0.2690638676678675, 1.6578562100478447,
    2.889627690618922, 0.31770733234181125, 4.7912620794454472, 0.10661942186083086)
  tg <- list(v1 = c("0" = 0.66505603033145222, "1" = 6.0654442027389141e-07, "2" = 0.33494336312412742),
             v2 = c("0" = 0.66523670937573276, "1" = 0.0014274422118976081, "2" = 0.33333584841236963),
             v3 = c("0" = 4.9478652920886466e-06, "1" = 0.99999505213470785),
             v4 = c("0" = 0.00017995201854910413, "1" = 0.99982004798145097))
  cv <- list(metric = "chi2", rule = "threshold", absolute = 1e-6)
  o <- .f34_logit(d, tg, design_weights = dw, max_weight = 10, min_weight = 0, convergence = cv)
  expect_identical(o$r$status, 0L)
  expect_lt(o$r$chi2, 1e-6)
  # The line search on the squared residual needed 398 steps here.
  expect_lte(o$r$iterations, 30L)
  # max_iterations is the only step cap.
  b <- .f34_logit(d, tg, design_weights = dw, max_weight = 10, min_weight = 0, convergence = cv,
                  max_iterations = 10L)
  expect_identical(c(b$r$status, b$r$iterations), c(4L, 10L))
})

# ---------------------------------------------------------------------------
# GH1-F88 (leafblower-5gyp.88, .84, .86): the design weights are the centre of the logit distance.
# ---------------------------------------------------------------------------

.f88_df <- expand.grid(i = 1:50, a = c("x", "y"), b = c("p", "q"))[, 2:3]
.f88_tg <- list(a = c(x = .6, y = .4), b = c(p = .5, q = .5))
.f88_cell <- interaction(.f88_df$a, .f88_df$b)           # x.p, y.p, x.q, y.q
.f88_dw <- ifelse(.f88_cell == "x.p", 8, 1)
.f88_D <- tapply(.f88_dw * 200 / sum(.f88_dw), .f88_cell, sum)
.f88_err <- function(tol) list(metric = "max_err", absolute = tol)

test_that("F88: the design weights decide which weights that meet the targets are returned", {
  # The margins leave one free cell x. The nearest weights have no interaction in logit(w) - logit(D).
  k <- function(x) {
    w <- c(x, 100 - x, 120 - x, x - 20)
    sum(c(1, -1, -1, 1) * (log(w / (250 - w)) - log(.f88_D / (250 - .f88_D))))
  }
  x <- uniroot(k, c(20.0001, 99.999), tol = 1e-13)$root
  expect_equal(x, 85.127279709, tolerance = 1e-9)
  for (mode in c("cell", "unit")) {
    o <- .f34_logit(.f88_df, .f88_tg, design_weights = .f88_dw, min_weight = 0, max_weight = 5,
                    bounds_mode = mode, convergence = .f88_err(1e-10))
    expect_identical(o$r$status, 0L, label = mode)
    expect_lt(max(abs(tapply(o$w, .f88_cell, sum) - c(x, 100 - x, 120 - x, x - 20))), 1e-6, label = mode)
  }
})

test_that("F88: a large cap costs no steps and approaches raking", {
  rk <- as.numeric(harvest(.f88_df, .f88_tg, method = "raking", design_weights = .f88_dw, min_weight = 0,
                           max_weight = 1e8, convergence = .f88_err(1e-12), attach_weights = FALSE))
  for (cap in c(1e8, 1e308)) {
    o <- .f34_logit(.f88_df, .f88_tg, design_weights = .f88_dw, min_weight = 0, max_weight = cap,
                    convergence = .f88_err(1e-9))
    expect_identical(o$r$status, 0L, label = format(cap))
    expect_lte(o$r$iterations, 10L, label = format(cap))
    expect_lt(max(abs(o$w - rk)), 1e-6, label = format(cap))
  }
})

test_that("F88: 40 copies of one margin do not make the steps too long", {
  d <- as.data.frame(rep(list(factor(rep(c("x", "y"), each = 10))), 40))
  names(d) <- paste0("v", 1:40)
  tg <- setNames(rep(list(c(x = .5, y = .5)), 40), names(d))
  o <- .f34_logit(d, tg, design_weights = rep(c(1, .1), each = 10), min_weight = 0, max_weight = 1.5,
                  convergence = .f88_err(1e-8), max_iterations = 200L)
  expect_identical(o$r$status, 0L)
  expect_lte(o$r$iterations, 20L)
})

test_that("F88: design weights that meet the targets come back, at distance 0", {
  tg <- lapply(.f88_df, function(v) { p <- tapply(.f88_dw, v, sum) / sum(.f88_dw); setNames(as.numeric(p), names(p)) })
  o <- .f34_logit(.f88_df, tg, design_weights = .f88_dw, min_weight = 0, max_weight = 5)
  expect_identical(o$r$status, 0L)
  expect_lt(max(abs(o$w - .f88_dw * 200 / sum(.f88_dw))), 1e-12)
  expect_lt(abs(o$r$convergence_used$solver_objective), 1e-20)
})

test_that("F88: a row with the smallest design weight can still move", {
  o <- .f34_logit(data.frame(a = factor(c("x", "y"))), list(a = c(x = .5, y = .5)),
                  design_weights = c(2^-1074, 2), min_weight = .1, max_weight = 5)
  expect_identical(o$r$status, 0L)
  expect_equal(o$w, c(1, 1), tolerance = 1e-5)
  expect_true(is.finite(o$r$convergence_used$solver_objective))
})

test_that("F88: a run ends when a step no longer changes the weights", {
  o <- .f34_logit(data.frame(a = factor(c("x", "y"))), list(a = c(x = .5 + 1e-14, y = .5 - 1e-14)),
                  min_weight = 0, max_weight = 1e306, convergence = .f88_err(1e-16))
  expect_identical(o$r$status, 5L)
  expect_lt(o$r$iterations, 500L)
  expect_equal(o$w, c(1, 1), tolerance = 1e-12)
})
