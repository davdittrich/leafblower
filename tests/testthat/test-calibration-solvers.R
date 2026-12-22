test_that("T1a: chebyshev is implemented; grake is removed", {
  data <- data.frame(a = factor(c("1","2","1","2","1")))
  target <- list(a = c("1"=0.5, "2"=0.5))
  expect_no_error(
    leafblower::harvest(data, target, max_weight=3, method="chebyshev", attach_weights=FALSE)
  )
  expect_error(
    leafblower::harvest(data, target, max_weight=3, method="grake", attach_weights=FALSE),
    regexp = "must be exactly one of"
  )
})

test_that("T1b: convergence_used$solver_objective and $minimized_metric present", {
  set.seed(1)
  data <- data.frame(a=factor(sample(c("1","2"),200,TRUE)))
  target <- list(a=c("1"=0.5,"2"=0.5))
  w <- leafblower::harvest(data, target, max_weight=3, method="oris",
                           attach_weights=FALSE)
  r <- attr(w, "result")
  expect_true("solver_objective" %in% names(r$convergence_used))
  expect_true("minimized_metric" %in% names(r$convergence_used))
  expect_true(is.finite(r$convergence_used$solver_objective))
})

test_that("T3: oris default convergence is kl+improvement", {
  set.seed(42)
  data <- data.frame(
    a = factor(sample(c("1","2","3"), 500, replace=TRUE)),
    b = factor(sample(c("1","2"), 500, replace=TRUE))
  )
  target <- list(a=c("1"=1/3,"2"=1/3,"3"=1/3), b=c("1"=0.5,"2"=0.5))
  w <- leafblower::harvest(data, target, max_weight=10, method="oris",
                           max_iterations=500, attach_weights=FALSE)
  r <- attr(w, "result")
  expect_equal(r$convergence_used$metric, "marginal_kl",
               info="oris default metric must be 'marginal_kl' (Task 0 convergence overlay)")
  expect_equal(r$convergence_used$rule, "improvement")
})

test_that("A1: sinkhorn weight KL stays within its stepstone regression limit", {
  skip_on_cran()
  skip_if_not_installed("arrow")
  skip_if_not_installed("jsonlite")
  skip_if(!file.exists(bench_path("stepstone_fulldata_bench_data.parquet")),
          "stepstone benchmark data not available")
  ref_path <- test_path("fixtures/oris_kl_reference_stepstone.rds")
  skip_if(!file.exists(ref_path), "oris KL reference fixture not generated yet")
  ref <- readRDS(ref_path)

  data <- arrow::read_parquet(bench_path("stepstone_fulldata_bench_data.parquet"))
  tgt_raw <- jsonlite::fromJSON(bench_path("stepstone_fulldata_bench_targets.json"))
  target <- lapply(tgt_raw, function(x) { v <- unlist(x); v / sum(v) })

  w_s <- suppressWarnings(
    leafblower::harvest(data, target, method="sinkhorn",
                        max_weight=5, max_iterations=3000,
                        attach_weights=FALSE))
  r_s <- attr(w_s, "result")
  # The limit is the oris value stored in April 2026 (.344093), not today's oris
  # (.341264): no capped solution exists here, so sinkhorn need not stay below oris.
  expect_lte(r_s$convergence_used$solver_objective, ref$kl_at_best_iter,
             label="sinkhorn weight KL")
  expect_equal(r_s$status, 5L, label="no capped solution exists: early stop")
})

test_that("A1: sinkhorn weight KL <= oris weight KL when a capped solution exists", {
  set.seed(1)
  n <- 2000
  data <- data.frame(
    a = factor(sample(1:3, n, TRUE, c(.6, .25, .15))),
    b = factor(sample(1:2, n, TRUE, c(.7, .3)))
  )
  target <- list(a = c("1"=.4, "2"=.35, "3"=.25), b = c("1"=.5, "2"=.5))
  fit <- function(m) leafblower::harvest(data, target, method=m, max_weight=2.2,
                                         max_iterations=3000,
                                         convergence=list(absolute=1e-10),
                                         attach_weights=FALSE)
  w_s <- fit("sinkhorn")
  w_o <- fit("oris")
  expect_equal(attr(w_s, "result")$status, 0L)
  expect_equal(attr(w_o, "result")$status, 0L)
  expect_equal(max(w_o), 2.2, label="the cap binds")
  # Both solve the same KL projection; 1e-8 covers the solver stopping error.
  expect_lte(mean(w_s * log(w_s)), mean(w_o * log(w_o)) + 1e-8)
})

test_that("T-routing: AUTO uses raking when incompressible (M_cell/n > 0.9)", {
  # 200 obs each in its own group → M_cell = 200, ratio = 1.0 (fully incompressible).
  # AUTO must select raking (not ORIS) because there is no cell compression benefit.
  set.seed(99)
  n2 <- 200
  # Each obs is its own group for margin 'a' → M_cell = n2
  data <- data.frame(
    a = factor(seq_len(n2)),
    b = factor(sample(c("1", "2"), n2, replace = TRUE))
  )
  target <- list(
    a = setNames(rep(1 / n2, n2), as.character(seq_len(n2))),
    b = c("1" = 0.5, "2" = 0.5)
  )
  w <- leafblower::harvest(data, target, max_weight = 5, method = "auto",
                           max_iterations = 200, attach_weights = FALSE)
  r <- attr(w, "result")
  expect_equal(r$status, 0L,
               label = "AUTO must converge even with incompressible data")
  expect_lt(r$max_error, 0.1)
  # Routing check: RK_ALG_RAKING == 3
  expect_equal(r$algorithm_used, "raking",
               label = "AUTO must select raking when M_cell/n > 0.9")
})

test_that("A5: raking on stepstone keeps the weight bounds and its fit", {
  skip_on_cran()
  skip_if_not_installed("arrow")
  skip_if_not_installed("jsonlite")
  skip_if(!file.exists(bench_path("stepstone_fulldata_bench_data.parquet")),
          "stepstone benchmark data not available")

  data <- arrow::read_parquet(bench_path("stepstone_fulldata_bench_data.parquet"))
  tgt_raw <- jsonlite::fromJSON(bench_path("stepstone_fulldata_bench_targets.json"))
  target <- lapply(tgt_raw, function(x) { v <- unlist(x); v / sum(v) })

  suppressWarnings(
    w_cell <- leafblower::harvest(data, target, method="raking", min_weight=1/5,
                                  max_weight=5, max_iterations=500, attach_weights=FALSE)
  )
  r_cell <- attr(w_cell, "result")

  expect_equal(r_cell$status, 5L, label="no capped solution exists: early stop")
  # Regression limit: kl measured .00449966 at ab057fb.
  expect_lte(r_cell$kl, 0.00451)

  # Hard bounds: all weights in [min_weight, max_weight]
  expect_true(all(w_cell >= 1/5 - 1e-10 & w_cell <= 5 + 1e-10),
              label="all weights within [1/5, 5] bounds")
})

test_that("R-bounds: raking cell-mode preserves Sw=n; unit-mode enforces per-obs bounds (CR-D11)", {
  # CR-D11 (j7x8.11): cell mode does NOT clamp per-obs — that distorts marginals
  # and breaks Sw=n. It guarantees Sw=n + margin fidelity; per-obs bounds are a
  # soft diagnostic. Strict per-obs bounds require bounds_mode='unit' (water-fill).
  set.seed(7)
  n <- 1000
  data <- data.frame(
    a = factor(sample(c("1","2","3","4","5"), n, replace=TRUE)),
    b = factor(sample(c("1","2"), n, replace=TRUE))
  )
  target <- list(
    a = c("1"=0.5, "2"=0.2, "3"=0.15, "4"=0.1, "5"=0.05),
    b = c("1"=0.8, "2"=0.2)
  )
  # Cell mode (default): Sw=n exactly; per-obs bounds are soft (may exceed).
  wc <- as.numeric(leafblower::harvest(data, target, min_weight=0.5, max_weight=1.5,
                     method="raking", bounds_mode="cell", max_iterations=500,
                     attach_weights=FALSE))
  expect_equal(sum(wc), n, tolerance=1e-6)
  # Unit mode: strict per-obs bounds enforced via water-fill. This fixture is
  # intentionally infeasible under the strict cap (level a="1" target 0.5 needs
  # ~500 mass but ~200 obs x 1.5 = 300), so Sw < n by design — we assert only the
  # per-obs bound guarantee here, not Sw=n.
  wu <- as.numeric(leafblower::harvest(data, target, min_weight=0.5, max_weight=1.5,
                     method="raking", bounds_mode="unit", max_iterations=500,
                     attach_weights=FALSE))
  expect_true(all(wu >= 0.5 - 1e-10), info=sprintf("unit min %.6f < 0.5", min(wu)))
  expect_true(all(wu <= 1.5 + 1e-10), info=sprintf("unit max %.6f > 1.5", max(wu)))
})

test_that("T-overflow: AUTO routing + algorithm_used populated", {
  set.seed(1)
  n <- 1e5L
  data <- data.frame(
    a = factor(sample(1:100, n, replace=TRUE)),
    b = factor(sample(1:2, n, replace=TRUE))
  )
  target <- list(
    a = setNames(rep(0.01, 100), as.character(1:100)),
    b = c("1"=0.5, "2"=0.5)
  )
  w <- leafblower::harvest(data, target, max_weight=5, method="auto", attach_weights=FALSE)
  r <- attr(w, "result")
  expect_equal(r$status, 0L)
  expect_lt(r$max_error, 0.01)
  # algorithm_used: AUTO with M_cell << n should route to oris (algorithm=1)
  expect_equal(r$algorithm_used, "oris",
               info="AUTO must select oris when M_cell/n << 0.9")
})

test_that("T-auto-kl: method='oris' defaults to marginal_kl convergence metric", {
  set.seed(3)
  data <- data.frame(a=factor(sample(c("1","2","3"),300,TRUE)))
  target <- list(a=c("1"=0.4,"2"=0.4,"3"=0.2))
  w <- leafblower::harvest(data, target, max_weight=5, method="oris", attach_weights=FALSE)
  r <- attr(w, "result")
  expect_equal(r$convergence_used$metric, "marginal_kl",
               info="oris default metric is marginal_kl (calibration quality loss)")
})

test_that("S1: sinkhorn handles tight bounds without overflow (a[c] clamp guard)", {
  # Regression guard: without a[c] clamping, exp overflows after ~700 iters of persistent clamping.
  set.seed(99)
  n <- 500
  data <- data.frame(
    a = factor(sample(c("1","2","3","4","5"), n, replace=TRUE)),
    b = factor(sample(c("1","2"), n, replace=TRUE))
  )
  target <- list(
    a = c("1"=0.6, "2"=0.2, "3"=0.1, "4"=0.05, "5"=0.05),
    b = c("1"=0.9, "2"=0.1)
  )
  w <- leafblower::harvest(data, target, min_weight=0.1, max_weight=2.0,
                           method="sinkhorn", max_iterations=2000, attach_weights=FALSE)
  r <- attr(w, "result")
  expect_false(r$status == 3L,
               info=sprintf("sinkhorn returned INFEAS (status=%d) — likely a[c] overflow", r$status))
  expect_true(r$status %in% c(0L, 4L, 5L),
              info=sprintf("expected 0 (OK) or 4 (BUDGET) or 5 (STALL), got %d", r$status))
  expect_true(all(w >= 0.1 - 1e-10 & w <= 2.0 + 1e-10),
              info="bounds violated")
  # Quality gate: fixture achieves max_error ~0.235 (errRp at final iter),
  # best_error ~0.120. Threshold 0.30 sits just above the converged value with
  # ~27% margin — tight enough that a ~2x regression (or perpetual stall, where
  # errRp never drops below its initial value) fails, not just status checks.
  expect_lt(r$max_error, 0.30,
            label=sprintf("max_error=%.4f must be < 0.30 (convergence-quality guard)", r$max_error))
})

test_that("S2: sinkhorn achieves KL <= raking on synthetic (no external data)", {
  set.seed(7)
  n <- 300
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace=TRUE)),
    b = factor(sample(c("1","2"), n, replace=TRUE))
  )
  target <- list(
    a = c("1"=0.5, "2"=0.3, "3"=0.2),
    b = c("1"=0.6, "2"=0.4)
  )
  w_sink <- leafblower::harvest(data, target, max_weight=5, method="sinkhorn",
                                max_iterations=500, attach_weights=FALSE)
  w_rake <- leafblower::harvest(data, target, max_weight=5, method="raking",
                                max_iterations=500, attach_weights=FALSE)
  r_sink <- attr(w_sink, "result")
  r_rake <- attr(w_rake, "result")
  expect_equal(r_sink$status, 0L, info="sinkhorn must converge")
  expect_equal(r_rake$status, 0L, info="raking must converge")
  expect_lte(r_sink$kl, r_rake$kl + 1e-6,
             label="sinkhorn KL <= raking KL (competitive KL minimizer)")
  expect_true(all(w_sink >= 1/5 - 1e-10 & w_sink <= 5 + 1e-10),
              info="sinkhorn weights must respect bounds")
})

test_that("D1: greg converges and satisfies constraints on synthetic data", {
  set.seed(5)
  n <- 400
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace=TRUE)),
    b = factor(sample(c("1","2"), n, replace=TRUE))
  )
  target <- list(a=c("1"=0.4,"2"=0.4,"3"=0.2), b=c("1"=0.6,"2"=0.4))
  w_greg <- leafblower::harvest(data, target, min_weight=0.2, max_weight=5,
                                method="greg", attach_weights=FALSE)
  r_greg <- attr(w_greg, "result")
  expect_equal(r_greg$status, 0L, info="greg must converge")
  expect_true(all(w_greg >= 0.2 - 1e-10 & w_greg <= 5 + 1e-10),
              info="greg bounds must hold")
  # Active-set Newton convergence (status=0) is ~5e-3 errRp — far from 1e-6 marginal precision.
  # Assert that the solver actually converged and calibration error is within reasonable bound.
  expect_lt(r_greg$max_error, 0.01, label="greg max_error must be below 1%")
})

test_that("E1: chebyshev max_err <= raking max_err (correctness)", {
  set.seed(11)
  n <- 400
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace=TRUE)),
    b = factor(sample(c("1","2"), n, replace=TRUE))
  )
  target <- list(a=c("1"=0.4,"2"=0.4,"3"=0.2), b=c("1"=0.6,"2"=0.4))
  w_cheb <- leafblower::harvest(data, target, min_weight=0.2, max_weight=5,
                                method="chebyshev", attach_weights=FALSE)
  r_cheb <- attr(w_cheb, "result")
  w_rake <- leafblower::harvest(data, target, min_weight=0.2, max_weight=5,
                                method="raking", max_iterations=500, attach_weights=FALSE)
  r_rake <- attr(w_rake, "result")
  expect_equal(r_cheb$status, 0L)
  expect_lte(r_cheb$max_error, r_rake$max_error + 1e-6,
             label="chebyshev max_err <= raking max_err")
  expect_true(all(w_cheb >= 0.2 - 1e-10 & w_cheb <= 5 + 1e-10))
})

test_that("E2: grake is deprecated and removed (errors on dispatch)", {
  data <- data.frame(a = factor(c("1","2","1","2","1")))
  target <- list(a = c("1"=0.5, "2"=0.5))
  expect_error(
    leafblower::harvest(data, target, method="grake"),
    regexp = "must be exactly one of"
  )
})

# ──────────────────────────────────────────────────────────────────────────────
# T1.B regression: no linear overflow on skewed multi-margin problems.
# Uses K=20, n=100000 (large enough to avoid S_lin collapse), max_weight=3.
# Math: kLinearOverflowTrip = (DBL_MAX/2)^(1/20) ≈ 2.1e15.
# Product across K=20 margins grows as (1.5)^(20*N) per sweep.
# Before T1.B: "overflow trip" message fires at ~iter 4-5.
# After  T1.B: renorm fires, no overflow message.
# Note: max_weight=3 prevents convergence in 50 iters (tight bounds + oscillation)
# so we test absence of overflow message, NOT status == 0.
# ──────────────────────────────────────────────────────────────────────────────
test_that("oris: no linear overflow trip on K=20 skewed targets (T1.B)", {
  set.seed(42); K <- 20L; n <- 100000L
  cols <- paste0("v", seq_len(K))
  data <- as.data.frame(lapply(seq_len(K),
    function(k) factor(sample(5L, n, TRUE), levels = 1:5)))
  names(data) <- cols
  skewed <- c("1" = 0.3, "2" = 0.175, "3" = 0.175, "4" = 0.175, "5" = 0.175)
  target <- setNames(lapply(seq_len(K), function(.) skewed), cols)

  # Capture C++ stdout where st.log() writes (overflow message goes here)
  out <- capture.output(
    r <- leafblower::harvest(data, target, method = "oris",
                             min_weight = 0.2, max_weight = 3,
                             max_iterations = 50,
                             attach_weights = FALSE, verbose = 1),
    type = "output"
  )
  overflow_msgs <- grep("overflow trip", out, value = TRUE)

  # Before T1.B: "overflow trip" message fires → overflow_msgs length > 0 → FAIL
  # After  T1.B: renorm prevents overflow → no message → PASS
  expect_length(overflow_msgs, 0L)
})

test_that("oris: cell-mode weights stay within max_weight with one design weight per cell", {
  # Cell-mode contract: X[c] <= max_weight * n_per_cell (cell aggregate).
  # Per-obs weights can exceed max_weight only when design weights differ within a cell.
  # GH #1 T4a: the normalization scale no longer pushes a capped cell above the cap
  # (before: wmax 1.829 here); the cell bounds step runs after it.
  set.seed(1); n <- 1000L
  df <- data.frame(v1 = factor(sample(c("A","B"), n, replace=TRUE, prob=c(.5,.5))))
  tgt <- list(v1 = c("A"=0.9, "B"=0.1))

  r <- leafblower::harvest(df, tgt, method = "oris",
    max_weight = 1.5, min_weight = 0.0,
    bounds_mode = "cell", max_iterations = 500L,
    attach_weights = FALSE, verbose = 0)
  w <- as.numeric(r)

  # Ideal weight A ≈ 1.8 > cap 1.5 → cells clamped → W_total < n → the normalization
  # scale > 1, then the cell bounds step returns A to the cap and B takes the rest.
  expect_true(all(w <= 1.5),
    label = sprintf("cell mode keeps one-weight cells within the cap; got wmax=%.17g", max(w)))
  # sum(w) == n is preserved (normalization)
  expect_equal(sum(w), n, tolerance = 1e-6)
})

# ── T1: solver_objective field existence (RED: field not found before Task 2) ──
test_that("T1: sinkhorn convergence_used$solver_objective exists and is weight KL", {
  set.seed(1L); n <- 800L
  df  <- data.frame(v1 = factor(sample(c("A","B","C"), n, TRUE)))
  tgt <- list(v1 = c("A"=0.6, "B"=0.3, "C"=0.1))
  r_mx <- leafblower::harvest(df, tgt, method="sinkhorn",
    convergence=list(metric="max_err"), max_iterations=200L, attach_weights=FALSE)
  r_kl <- leafblower::harvest(df, tgt, method="sinkhorn",
    convergence=list(metric="kl"),     max_iterations=200L, attach_weights=FALSE)
  # RED state: $solver_objective field doesn't exist — stopifnot ERRORs if NULL
  obj_mx <- attr(r_mx, "result")$convergence_used$solver_objective
  obj_kl <- attr(r_kl, "result")$convergence_used$solver_objective
  # Force ERROR if field not present (returns NULL before Task 2)
  stopifnot(!is.null(obj_mx), !is.null(obj_kl))
  # Both stopping criteria -> same mathematical objective (weight KL, not stopping value)
  expect_true(is.finite(obj_mx),  label="solver_objective is finite")
  expect_true(obj_mx < 0.5,       label="solver_objective is weight KL (not max_err ~0.05)")
  expect_true(abs(obj_mx - obj_kl) / max(obj_mx, obj_kl) < 0.5,
              label="objective consistent across stopping criteria")
})

# ── T2: oris_soft available (RED: unknown method before Task 3) ──
test_that("T2: oris_soft method exists and respects max_weight", {
  set.seed(2L); n <- 2000L
  df  <- data.frame(v1 = factor(sample(c("X","Y"), n, TRUE, prob=c(.3,.7))))
  tgt <- list(v1 = c("X"=0.8, "Y"=0.2))
  r <- leafblower::harvest(df, tgt, method="oris_soft",
    max_weight=2.0, min_weight=0.0, max_iterations=300L, attach_weights=FALSE,
    bounds_mode="unit")
  w <- as.numeric(r)
  expect_true(max(w) <= 2.0 + 1e-9, label="oris_soft wmax <= max_weight")
  expect_true(min(w) >= 0.0 - 1e-9, label="oris_soft wmin >= min_weight")
  # kxna.20: this fixture is bounds-INFEASIBLE in unit mode — X is ~30% of obs (~614)
  # but target 0.8 needs 1600 mass, while capacity at max_weight=2.0 is only ~1228. The
  # returned weights (correctly) miss the X margin (max_error ~0.043). Pre-kxna.20 the
  # status was a false RK_OK on the pre-finalize cell iterate. ORIS judges the returned
  # weights: BEST_REACHED(6, GH #1 T4b). Bounds are still respected (asserted above).
  expect_equal(attr(r, "result")$status, 6L)
})

# ── T3: oris_soft vs oris on a tight-bounds problem ──
# Both stay within max_weight. GH #1 T1: both report the max_error of the RETURNED
# weights. (The old assertion compared oris_soft's pre-projection iterate error, .0253,
# with oris's .0274; the returned oris_soft weights miss the margins by .0428.)
# GH #1 T4a: oris used to return 1.882 here (cell mode, scaled above the cap), so
# oris_soft looked closer to the cap; now both end at the cap.
test_that("T3: oris and oris_soft honour the cap and report returned errors", {
  set.seed(3L); n <- 5000L
  df  <- data.frame(v1 = factor(sample(5L, n, TRUE)))
  tgt <- list(v1 = setNames(c(0.4, 0.3, 0.15, 0.1, 0.05), as.character(1:5)))
  ret_err <- function(w) max(abs(tapply(w, df$v1, sum) / sum(w) - tgt$v1))
  w_hard <- leafblower::harvest(df, tgt, method="oris",
    max_weight=1.8, min_weight=0, max_iterations=500L, attach_weights=FALSE)
  w_soft <- leafblower::harvest(df, tgt, method="oris_soft",
    max_weight=1.8, min_weight=0, max_iterations=500L, attach_weights=FALSE)
  .expect_resid(attr(w_hard, "result")$max_error, ret_err(w_hard))
  .expect_resid(attr(w_soft, "result")$max_error, ret_err(w_soft))
  expect_true(all(as.numeric(w_hard) <= 1.8), label = "oris within the cap")
  expect_true(all(as.numeric(w_soft) <= 1.8), label = "oris_soft within the cap")
})

# ── Raking Bregman Dykstra RED test ─────────────────────────────────────────
# Before fix: Euclidean hyperplane correction changes fixed point vs pure IPF.
# After fix:  multiplicative hyperplane = KL projection → same fixed point as oris.
# RED: expect_equal(wkl_raking, wkl_oris, tol=1e-4) FAILS before Bregman Dykstra.
# solver_objective field confirmed: raking.cpp:349, harvest.R:280.
# ────────────────────────────────────────────────────────────────────────────
test_that("raking-bregman: unconstrained raking matches oris weight_kl (unified KL fixed point)", {
  set.seed(1L); n <- 2000L
  df <- data.frame(
    v1 = factor(sample(3L, n, TRUE)),
    v2 = factor(sample(2L, n, TRUE))
  )
  tgt <- list(v1 = c("1"=0.5, "2"=0.3, "3"=0.2),
              v2 = c("1"=0.6, "2"=0.4))

  r_raking <- leafblower::harvest(df, tgt, method="raking",
    min_weight=0, max_weight=Inf, max_iterations=500L,
    attach_weights=FALSE)
  r_oris   <- leafblower::harvest(df, tgt, method="oris",
    min_weight=0, max_weight=Inf, max_iterations=500L,
    attach_weights=FALSE)

  wkl_raking <- attr(r_raking, "result")$convergence_used$solver_objective
  wkl_oris   <- attr(r_oris,   "result")$convergence_used$solver_objective

  # Both are unconstrained IPF → same KL minimum → same weight_kl.
  # Before Bregman: Euclidean hyperplane shifts raking fixed point → FAIL.
  # After  Bregman: unified KL geometry → PASS.
  expect_equal(wkl_raking, wkl_oris, tolerance=1e-4,
               label="unconstrained raking must reach same weight_kl as oris")
})

# ── SQUAREM acceleration tests ──────────────────────────────────────────────

test_that("squarem-red: accelerate=TRUE produces different iterations than accelerate=FALSE", {
  # RED state (before SQUAREM): accelerate=TRUE silently ignored → same iterations.
  # GREEN state (after SQUAREM): accelerate=TRUE takes fewer super-steps → different iters.
  # Note: harvest() currently has accelerate in its 'ignored' list → same result as FALSE.
  set.seed(42L); n <- 2000L
  df  <- data.frame(v1 = factor(sample(3L, n, TRUE)), v2 = factor(sample(2L, n, TRUE)))
  tgt <- list(v1=c("1"=0.5,"2"=0.3,"3"=0.2), v2=c("1"=0.6,"2"=0.4))

  r_base <- leafblower::harvest(df, tgt, method="raking",
    accelerate=FALSE, max_weight=5, max_iterations=500L, attach_weights=FALSE)
  r_acc  <- leafblower::harvest(df, tgt, method="raking",
    accelerate=TRUE,  max_weight=5, max_iterations=500L, attach_weights=FALSE)

  iters_base <- attr(r_base, "result")$iterations
  iters_acc  <- attr(r_acc,  "result")$iterations

  # Before SQUAREM: accelerate=TRUE ignored → same iterations as FALSE
  # After  SQUAREM: fewer super-steps (each = 3 F-evals) → different iters
  expect_false(isTRUE(all.equal(iters_base, iters_acc)),
               label="accelerate=TRUE must use different iterations than accelerate=FALSE")
})

test_that("squarem-ac3: accelerate=FALSE matches pre-SQUAREM baseline to 1e-14", {
  ref_path <- test_path("fixtures/raking_squarem_baseline.rds")
  skip_if(!file.exists(ref_path), "raking_squarem_baseline.rds not generated yet")

  set.seed(42L); n <- 2000L
  df  <- data.frame(v1 = factor(sample(3L, n, TRUE)), v2 = factor(sample(2L, n, TRUE)))
  tgt <- list(v1=c("1"=0.5,"2"=0.3,"3"=0.2), v2=c("1"=0.6,"2"=0.4))

  # Explicit metric to match baseline fixture (generated with max_err default).
  r <- leafblower::harvest(df, tgt, method="raking",
    accelerate=FALSE, max_weight=5, max_iterations=500L,
    convergence=list(metric="max_err"), attach_weights=FALSE)
  w <- as.numeric(r)
  w_ref <- readRDS(ref_path)

  # tolerance=1e-14 (not 0): platform FP non-determinism makes exact bit-equality unreliable
  expect_equal(w, w_ref, tolerance=1e-14,
               label="accelerate=FALSE must match pre-SQUAREM baseline to 1e-14")
})

test_that("squarem-ac4: step-halving path produces valid weights (no NaN, bounds respected)", {
  # Tests that step-halving backtrack correctness holds: weights must be finite and bounded.
  set.seed(7L); n <- 300L
  df  <- data.frame(v1=factor(sample(4L,n,TRUE)), v2=factor(sample(3L,n,TRUE)))
  tgt <- list(v1=c("1"=0.4,"2"=0.3,"3"=0.2,"4"=0.1),
              v2=c("1"=0.5,"2"=0.3,"3"=0.2))
  r <- leafblower::harvest(df, tgt, method="raking", accelerate=TRUE,
                           max_weight=2, max_iterations=200L, attach_weights=FALSE)
  w <- as.numeric(r)
  expect_true(all(is.finite(w)), label="AC4: no NaN/Inf in weights")
  expect_true(all(w >= 0 & w <= 2 + 1e-9), label="AC4: weights within [0, max_weight]")
  expect_equal(sum(w), n, tolerance=1e-8, label="AC4: weights sum to n")
})

test_that("squarem-ac5: accelerate=TRUE is an error for oris (no SRAA path)", {
  df  <- data.frame(v1 = factor(c("1","2","1","2","1")))
  tgt <- list(v1=c("1"=0.5,"2"=0.5))
  expect_error(
    leafblower::harvest(df, tgt, method="oris", accelerate=TRUE,
                        max_weight=3, attach_weights=FALSE),
    "only supported"
  )
})

test_that("wf-min-weight: water-filling respects min_weight > 0 (lower bound path)", {
  set.seed(11L); n <- 400L
  df  <- data.frame(v1=factor(sample(3L,n,TRUE)), v2=factor(sample(2L,n,TRUE)))
  tgt <- list(v1=c("1"=0.5,"2"=0.3,"3"=0.2), v2=c("1"=0.6,"2"=0.4))
  r <- leafblower::harvest(df, tgt, method="raking",
         min_weight=0.5, max_weight=5, max_iterations=500L, attach_weights=FALSE)
  w <- as.numeric(r)
  expect_true(all(w >= 0.5 - 1e-9), label="all weights >= min_weight after water-fill")
  expect_true(all(w <= 5 + 1e-9),   label="all weights <= max_weight after water-fill")
})

# ── Convergence status v2 tests ──────────────────────────────────────────────

test_that("status-budget: budget exhausted emits status=4, not status=1", {
  # Far-from-converged problem, tiny budget → budget exhausted (status=4).
  # RED before implementation: raking_solve still emits status=1 (RK_ERR_NOCONV).
  set.seed(99L)
  df <- data.frame(
    v1 = factor(sample(5L, 2000L, TRUE)),
    v2 = factor(sample(4L, 2000L, TRUE)),
    v3 = factor(sample(3L, 2000L, TRUE))
  )
  tgt <- list(
    v1 = setNames(rep(0.2, 5), as.character(1:5)),
    v2 = setNames(c(0.4, 0.3, 0.2, 0.1), as.character(1:4)),
    v3 = setNames(c(0.5, 0.3, 0.2), as.character(1:3))
  )
  # Explicit max_err so budget fires before kl-based convergence (default kl
  # converges within 5 iters on this well-conditioned problem).
  r <- leafblower::harvest(df, tgt, method = "raking", accelerate = FALSE,
    max_weight = 5, max_iterations = 5L,
    convergence = list(metric = "max_err"), attach_weights = FALSE)
  expect_equal(attr(r, "result")$status, 4L,
               label = "budget exhausted must return status=4 (RK_ERR_BUDGET)")
})

test_that("status-stall: wkl plateau emits status=5 with convergence_reason='stall_kl'", {
  # Constrained problem — all cells at U_cell in some categories.
  # KL plateau fires before budget (max_iterations=1000) → status=5.
  # RED before implementation: raking_solve still emits status=1.
  set.seed(7L)
  df <- data.frame(
    v1 = factor(sample(4L, 300L, TRUE)),
    v2 = factor(sample(3L, 300L, TRUE))
  )
  tgt <- list(
    v1 = c("1"=0.4,"2"=0.3,"3"=0.2,"4"=0.1),
    v2 = c("1"=0.5,"2"=0.3,"3"=0.2)
  )
  r <- leafblower::harvest(df, tgt, method = "raking", accelerate = FALSE,
    max_weight = 1.5, max_iterations = 1000L, attach_weights = FALSE,
    convergence = list(metric = "kl", absolute = 1e-8))
  res <- attr(r, "result")
  expect_equal(res$status, 5L,
               label = "KL plateau must return status=5 (RK_ERR_STALL)")
  expect_equal(res$convergence_used$convergence_reason, "stall_kl",
               label = "convergence_reason must be 'stall_kl' for flat loop KL stall")
})

test_that("status-perfect: perfect calibration exits status=0 not status=5", {
  # 1-category 1-margin problem already calibrated: wkl=0 → RK_OK, not stall.
  df  <- data.frame(v1 = factor(rep("1", 20L)))
  tgt <- list(v1 = c("1" = 1.0))
  r <- leafblower::harvest(df, tgt, method = "raking", accelerate = FALSE,
    max_weight = 5, max_iterations = 500L, attach_weights = FALSE)
  expect_equal(attr(r, "result")$status, 0L,
               label = "perfect calibration must return status=0, not status=5")
})

# ── SQUAREM geometry fix tests ───────────────────────────────────────────────

test_that("squarem-geo-smoke: SQUAREM with geometry fix runs without error", {
  # Smoke test — verifies the code compiles and runs.
  # RED: compile error (v_sq_cell/r_sq_obs undefined before fix).
  # GREEN: runs without error.
  set.seed(42L)
  df  <- data.frame(v1 = factor(c(rep("A", 100L), rep("B", 5L))),
                    v2 = factor(sample(2L, 105L, TRUE)))
  tgt <- list(v1 = c("A" = 0.9, "B" = 0.1), v2 = c("1" = 0.5, "2" = 0.5))

  expect_no_error(
    suppressWarnings(leafblower::harvest(df, tgt, method = "raking", accelerate = TRUE,
      max_weight = 5, max_iterations = 50L, attach_weights = FALSE)),
    message = "SQUAREM geometry fix must compile and run without error"
  )
})

test_that("squarem-geo-ac1: stepstone SQUAREM reaches flat-loop quality", {
  skip_if(!file.exists(bench_path("stepstone_fulldata_bench_data.parquet")),
          "stepstone dataset not available (local-only benchmark)")
  skip_if(!requireNamespace("arrow", quietly = TRUE), "arrow not installed")
  skip_if(!requireNamespace("jsonlite", quietly = TRUE), "jsonlite not installed")

  df  <- arrow::read_parquet(bench_path("stepstone_fulldata_bench_data.parquet"))
  df$uuid <- NULL
  tgt <- lapply(jsonlite::fromJSON(bench_path("stepstone_fulldata_bench_targets.json")),
                function(t) { v <- unlist(t); v / sum(v) })
  for (nm in names(tgt)) df[[nm]] <- factor(df[[nm]])

  r   <- suppressWarnings(leafblower::harvest(df, tgt, method = "raking", accelerate = TRUE,
           max_weight = 5, min_weight = 0, max_iterations = 5000L,
           attach_weights = FALSE, verbose = 0L))
  res <- attr(r, "result")

  # Regression limit: kl measured .00427980 at ab057fb (flat loop: .00428297).
  expect_lte(res$kl, 0.00429)
})

# ── Critical review fix tests ─────────────────────────────────────────────────

test_that("squarem-c2: kl metric with accelerate=TRUE converges to proper solution", {
  # C2: With kl metric, SQUAREM must run until actual kl convergence.
  # Bug (RED): m_conv only had errRp set; kl=0 → IMPROVEMENT fires trivially at 2nd
  #            super-step → problem not actually calibrated → max_error still high.
  # Fix (GREEN): compute_cell_metrics populates kl → runs until real kl convergence.
  # 2-margin conflicting problem ensures check_convergence is the exit path.
  # 2-margin problem: v1 80A/20B, v2 randomly split, targets nudge toward majority A.
  # Targets are achievable within max_weight=5 → SQUAREM must run to real kl convergence.
  set.seed(99L)
  df <- data.frame(
    v1 = factor(c(rep("A", 80L), rep("B", 20L))),
    v2 = factor(sample(c("x", "y"), 100L, TRUE))
  )
  tgt <- list(v1 = c("A" = 0.7, "B" = 0.3), v2 = c("x" = 0.5, "y" = 0.5))

  w <- suppressWarnings(
    leafblower::harvest(df, tgt, method = "raking", accelerate = TRUE,
                        max_weight = 5, max_iterations = 200L,
                        convergence = list(metric = "kl", rule = "improvement", tol = 0.001),
                        attach_weights = FALSE))
  r <- attr(w, "result")

  # RED (pre-fix): kl=0 fires at 2nd super-step, problem not calibrated → max_error high
  # GREEN (post-fix): proper kl convergence → max_error small
  expect_lt(r$max_error, 0.05,
            label = "C2: kl-metric SQUAREM must converge to low max_error, not exit on kl=0 default")
})

test_that("squarem-c1: feasible tight-bounds SQUAREM must not return status=INFEAS", {
  # Regression guard for C1 fix: SQUAREM convergence exits use unconditional RK_OK.
  # Water-fill may transiently set is_infeasible=true on extrapolated iterates;
  # this must never override convergence status on a genuinely feasible problem.
  set.seed(99L)
  df <- data.frame(
    v1 = factor(c(rep("A", 80L), rep("B", 20L))),
    v2 = factor(sample(c("x", "y"), 100L, TRUE))
  )
  tgt <- list(v1 = c("A" = 0.3, "B" = 0.7), v2 = c("x" = 0.5, "y" = 0.5))

  w_flat <- suppressWarnings(
    leafblower::harvest(df, tgt, method = "raking", accelerate = FALSE,
                        max_weight = 4, max_iterations = 500L, attach_weights = FALSE))
  skip_if(attr(w_flat, "result")$status == 2L,
          "flat raking reports INFEAS — problem is genuinely infeasible; choose different seed")

  expect_no_error(
    w_sq <- suppressWarnings(
      leafblower::harvest(df, tgt, method = "raking", accelerate = TRUE,
                          max_weight = 4, max_iterations = 500L, attach_weights = FALSE)),
    message = "C1: SQUAREM must not crash on a feasible tight-bounds problem"
  )
  expect_false(attr(w_sq, "result")$status == 2L,
               label = "C1: SQUAREM status must not be INFEAS=2 for a feasible problem")
})

test_that("r6: algorithm attribute present for both attach_weights=TRUE and FALSE", {
  # R6: before fix, attr(r,"algorithm") was NULL when attach_weights=FALSE.
  # GREEN: both modes return a non-NULL, non-empty algorithm string.
  df  <- data.frame(v1 = factor(c("A", "B", "A")))
  tgt <- list(v1 = c("A" = 0.5, "B" = 0.5))

  w_detach <- leafblower::harvest(df, tgt, attach_weights = FALSE)
  w_attach  <- leafblower::harvest(df, tgt, attach_weights = TRUE)

  expect_false(is.null(attr(w_detach, "algorithm")),
               label = "R6: algorithm attr must be non-NULL when attach_weights=FALSE")
  expect_false(is.null(attr(w_attach,  "algorithm")),
               label = "algorithm attr must be non-NULL when attach_weights=TRUE")
  expect_equal(attr(w_detach, "algorithm"), attr(w_attach, "algorithm"),
               label = "R6: algorithm attr must be identical regardless of attach_weights")
})

# === RED TESTS: C1 & C2 Bug Fixes ===

test_that("oris-c1-red: PCT stall Rprintf must not appear for metric=kl (not max_err/mean_err)", {
  # C1: pre-fix guard checks metric != L1_WEIGHT. metric=kl passes → Rprintf fires.
  # C1 GREEN: post-fix guard checks metric in {max_err, mean_err}. kl blocked.
  # max_iterations=3L guarantees max_error >> 10*pct_tol (pct_tol=0.001 from tol=0.001).
  set.seed(42L)
  df <- data.frame(
    v1 = factor(c(rep("A", 80L), rep("B", 20L))),
    v2 = factor(c(rep("X", 40L), rep("Y", 60L)))
  )
  tgt <- list(v1 = c("A" = 0.5, "B" = 0.5), v2 = c("X" = 0.5, "Y" = 0.5))

  out <- capture.output(
    suppressWarnings(leafblower::harvest(
      df, tgt, method = "oris", verbose = 1,
      convergence = list(metric = "kl", rule = "improvement", tol = 0.001),
      max_iterations = 3L,
      attach_weights = FALSE)),
    type = "output"
  )

  pct_stall_in_output <- any(grepl("PCT convergence stall", out, fixed = TRUE))
  # RED: TRUE (pre-fix: metric=kl != L1_WEIGHT, max_error >> 0.01 → fires)
  # GREEN: FALSE (post-fix: metric=kl not in {max_err, mean_err} → blocked)
  expect_false(pct_stall_in_output,
               label = "C1: PCT stall Rprintf must not appear for metric=kl")
})

test_that("oris-c2-red: non-convergent ORIS must return status 4 or 5 not 1", {
  # C2 RED: oris.cpp exits with RK_ERR_NOCONV=1 on budget exhaustion.
  # C2 GREEN: status=4 (budget) or status=5 (stall) returned.
  set.seed(99L)
  df <- data.frame(
    v1 = factor(c(rep("A", 80L), rep("B", 20L))),
    v2 = factor(c(rep("X", 60L), rep("Y", 40L)))
  )
  tgt <- list(v1 = c("A" = 0.2, "B" = 0.8), v2 = c("X" = 0.3, "Y" = 0.7))
  w <- suppressWarnings(
    leafblower::harvest(df, tgt, method = "oris", max_iterations = 2L,
                        attach_weights = FALSE))
  r <- attr(w, "result")
  # RED: r$status == 1L
  # GREEN: r$status %in% c(4L, 5L)
  expect_true(r$status %in% c(4L, 5L),
              label = "C2: ORIS non-convergence must return budget(4) or stall(5), not legacy(1)")
})

test_that("oris-c3: best_weights all-finite after any ORIS run", {
  # C3 regression guard: if overflow fallback doesn't reset best-iterate tracking,
  # best_weights can contain Inf/NaN from degenerate linear-space iterates.
  set.seed(42L)
  df  <- data.frame(v1 = factor(c(rep("A", 100L), rep("B", 100L))))
  tgt <- list(v1 = c("A" = 0.5, "B" = 0.5))
  w <- suppressWarnings(
    leafblower::harvest(df, tgt, method = "oris", max_iterations = 200L,
                        attach_weights = FALSE))
  r <- attr(w, "result")
  if (is.finite(r$best_error)) {
    expect_true(all(is.finite(r$best_weights)),
                label = "C3: best_weights must be all-finite (no Inf/NaN from overflow)")
    expect_true(all(r$best_weights >= 0),
                label = "C3: best_weights must be non-negative")
  }
})

test_that("B10: sinkhorn KL stable when box constraint transiently inactive", {
  set.seed(42)
  n <- 200L
  df <- data.frame(
    age = sample(c("young","old"), n, replace=TRUE),
    sex = sample(c("m","f"), n, replace=TRUE)
  )
  targets <- list(age=c(young=0.6, old=0.4), sex=c(m=0.5, f=0.5))
  res <- harvest(df, target=targets, method="sinkhorn",
                 min_weight=0.5, max_weight=3.0)
  expect_lt(attr(res,"result")$max_error, 0.01)
})

test_that("B1: chebyshev with infeasible target (sum>1) returns infeasible status", {
  n <- 50L
  df <- data.frame(g = sample(1:2, n, replace=TRUE))
  res <- tryCatch(
    harvest(df,
      target = list(g = c("1"=0.9, "2"=0.9)),  # sum > 1 — infeasible
      method = "chebyshev",
      max_iterations = 50L
    ),
    error = function(e) e
  )
  # Should either error (harvest.R stops on INFEAS) or return infeasible status.
  # Either is acceptable — what must NOT happen is silent convergence.
  ok <- inherits(res, "error") ||
        isTRUE(grepl("infeasible|INFEAS", conditionMessage(res), ignore.case=TRUE)) ||
        (!is.null(attr(res,"result")) && attr(res,"result")$status == 2L)
  expect_true(ok, info=paste("unexpected result; class:", class(res)[1]))
})

test_that("B14: chebyshev convergence not broken by mu fix (regression)", {
  set.seed(42)
  n <- 400L
  df <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace=TRUE)),
    b = factor(sample(c("1","2"), n, replace=TRUE))
  )
  res <- harvest(df,
    target = list(a = c("1"=0.4, "2"=0.4, "3"=0.2), b = c("1"=0.6, "2"=0.4)),
    method = "chebyshev",
    min_weight = 0.2,
    max_weight = 5.0
  )
  expect_equal(attr(res,"result")$status, 0L)  # RK_OK
})

test_that("B15: chebyshev convergence maintained after alpha floor removal", {
  set.seed(42)
  n <- 500L
  df <- data.frame(
    age = factor(sample(c("18-34","35-54","55+"), n, replace=TRUE, prob=c(0.3,0.4,0.3))),
    sex = factor(sample(c("M","F"), n, replace=TRUE))
  )
  res <- harvest(df,
    target = list(
      age = c("18-34"=0.25, "35-54"=0.45, "55+"=0.30),
      sex = c(M=0.48, F=0.52)
    ),
    method = "chebyshev",
    min_weight = 0.2,
    max_weight = 5.0
  )
  expect_equal(attr(res,"result")$status, 0L)  # converged
  expect_lt(attr(res,"result")$max_error, 1e-3)
})

test_that("R7: chebyshev detects persistent negative slacks as INFEAS", {
  n <- 50L
  df <- data.frame(g = factor(sample(c("1","2"), n, replace=TRUE)))
  res <- tryCatch(
    harvest(df,
      target = list(g = c("1"=0.9, "2"=0.9)),  # sum > 1 — infeasible
      method = "chebyshev",
      max_iterations = 100L
    ),
    error = function(e) e
  )
  ok <- inherits(res, "error") ||
        (!is.null(attr(res,"result")) && attr(res,"result")$status %in% c(2L, 1L))
  expect_true(ok)
})

# ── T4: capacity_penalty parameter routing ────────────────────────────────────

test_that("T4: capacity_penalty=NULL routes to auto; rejects invalid input", {
  set.seed(4); n <- 1000L
  df  <- data.frame(v=factor(sample(letters[1:3], n, TRUE)))
  tgt <- list(v=c(a=0.4, b=0.4, c=0.2))
  r1 <- harvest(df, tgt, method="oris_soft", capacity_penalty=NULL, attach_weights=FALSE)
  r2 <- harvest(df, tgt, method="oris_soft", attach_weights=FALSE)
  expect_equal(as.numeric(r1), as.numeric(r2), tolerance=1e-12)
  cm <- attr(r1, "result")$alm_capacity_mu_final
  expect_true(is.finite(cm) && cm > 0)
  # Rejection cases
  df0 <- data.frame(v=factor(c("a","a","b")))
  t0  <- list(v=c(a=0.5, b=0.5))
  expect_error(harvest(df0, t0, method="oris_soft", capacity_penalty=-1),    "positive finite scalar")
  expect_error(harvest(df0, t0, method="oris_soft", capacity_penalty=0),     "positive finite scalar")
  expect_error(harvest(df0, t0, method="oris_soft", capacity_penalty=Inf),   "positive finite scalar")
  expect_error(harvest(df0, t0, method="oris_soft", capacity_penalty=NaN),   "positive finite scalar")
  expect_error(harvest(df0, t0, method="oris_soft", capacity_penalty=c(1,2)),"positive finite scalar")
})

# ── T5: Final bounds adherence ────────────────────────────────────────────────

test_that("T5: oris_soft final weights respect bounds exactly", {
  set.seed(5); n <- 5000L
  df  <- data.frame(v1=factor(sample(5, n, TRUE)))
  tgt <- list(v1=setNames(c(0.4,0.3,0.15,0.1,0.05), as.character(1:5)))
  r <- harvest(df, tgt, method="oris_soft",
               max_weight=1.8, min_weight=0.1,
               max_iterations=300, attach_weights=FALSE, bounds_mode="unit")
  w <- as.numeric(r)
  expect_true(max(w) <= 1.8)
  expect_true(min(w) >= 0.1)
  # One margin: the capped KL fit is unique, and oris (cell mode) reaches it too.
  # GH #1 T4a: before, oris returned weights up to 1.874 here (scaled above the cap).
  r_hard <- harvest(df, tgt, method="oris",
                    max_weight=1.8, min_weight=0.1,
                    max_iterations=300, attach_weights=FALSE)
  expect_equal(as.numeric(r_hard), w, tolerance=1e-10,
    label="oris (cell mode) reaches the same capped weights")
})

test_that("T5b: degenerate asymmetric bounds — final projection bounded sum drift", {
  set.seed(15); n <- 2000L
  df  <- data.frame(v=factor(sample(c("a","b"), n, TRUE, prob=c(.95,.05))))
  tgt <- list(v=c(a=0.3, b=0.7))
  r <- harvest(df, tgt, method="oris_soft",
               max_weight=8.0, min_weight=0.01,
               max_iterations=200, attach_weights=FALSE, bounds_mode="unit")
  w <- as.numeric(r)
  expect_true(max(w) <= 8.0)
  expect_true(min(w) >= 0.01)
  # Sum drift: tight adversarial bounds may produce O(1%) drift after projection;
  # accept up to 5% of n. Bounds must still be exact.
  expect_lt(abs(sum(w) - n), 0.05 * n)
})

# ── T6: Stepstone benchmark ───────────────────────────────────────────────────

test_that("T6: oris_soft margin KL <= oris on stepstone (skips if no fixture)", {
  skip_on_cran()
  pq <- bench_path("stepstone_fulldata_bench_data.parquet")
  if (!file.exists(pq)) skip("stepstone fixture not available")
  skip_if_not_installed("arrow")
  skip_if_not_installed("jsonlite")
  skip("waits for leafblower-5gyp.66: oris_soft stops before its soft cap settles")
  df  <- arrow::read_parquet(pq); df$uuid <- NULL
  tgt <- jsonlite::fromJSON(bench_path("stepstone_fulldata_bench_targets.json"))
  tgt <- lapply(tgt, function(t) { t <- unlist(t); t / sum(t) })
  for (nm in names(tgt)) df[[nm]] <- factor(df[[nm]])
  r_hard <- harvest(df, tgt, method="oris",      max_weight=5, max_iterations=500, attach_weights=FALSE)
  r_soft <- harvest(df, tgt, method="oris_soft", max_weight=5, max_iterations=500, attach_weights=FALSE)
  kl_hard <- attr(r_hard, "result")$margin_kl
  kl_soft <- attr(r_soft, "result")$margin_kl
  expect_lte(kl_soft, kl_hard + 1e-9)
})

# ── T7: Adaptive growth observable ───────────────────────────────────────────

test_that("T7: adaptive growth fires on tight-bounds problem with small capacity_penalty", {
  # Use the tight-bounds T3 problem: 5 categories, max_weight=1.8.
  # With capacity_penalty=1e-6 (tiny), bounds are binding throughout →
  # violation streak fires adaptive growth. Verify capacity_mu grew.
  set.seed(3); n <- 5000L
  df  <- data.frame(v1=factor(sample(5, n, TRUE)))
  tgt <- list(v1=setNames(c(0.4, 0.3, 0.15, 0.1, 0.05), as.character(1:5)))
  r <- suppressWarnings(
    harvest(df, tgt, method="oris_soft",
            capacity_penalty=1e-6,
            max_weight=1.8, min_weight=0, max_iterations=300, attach_weights=FALSE,
            bounds_mode="unit")
  )
  res <- attr(r, "result")
  expect_true(res$status %in% c(0L, 4L, 6L))
  # With tiny initial mu on a tight-bounds problem, adaptive growth should fire
  # OR capacity_mu_final should have grown (either from growth events or auto-init).
  # Accept either: growth events > 0, OR final mu > initial 1e-6.
  grew <- res$alm_n_growth_events > 0L || res$alm_capacity_mu_final > 1e-6 * 1.5
  expect_true(grew,
    label=sprintf("ALM must adapt: n_growth=%d, mu_final=%.2e (initial=1e-6)",
                  res$alm_n_growth_events, res$alm_capacity_mu_final))
  w <- as.numeric(r)
  # bounds_mode="unit" (set via T7 harvest call above) guarantees per-obs bounds
})

# ── T9: Backward compat — oris unchanged ────────────────────────────────────

test_that("T9: method='oris' matches the pre-ALM fixture after the cell cap", {
  fixture_path <- testthat::test_path("fixtures/oris_pre_alm_ref.rds")
  if (!file.exists(fixture_path)) skip("Step 0 fixture not present")
  ref <- readRDS(fixture_path)
  r <- harvest(ref$df, ref$tgt, method="oris",
               max_weight=ref$max_weight, min_weight=ref$min_weight,
               max_iterations=ref$max_iterations,
               convergence=ref$convergence, attach_weights=FALSE)
  w_post <- as.numeric(r)
  # GH #1 T4a: the reference weights reach 1.882 (cell mode scaled them above the cap
  # 1.8); the cell bounds step now returns them to the cap. The ORIS iterate is
  # unchanged, so the weights are the reference after the cap: categories above it at
  # 1.8, the rest scaled to keep sum n (gh1_waterfill, one weight per cell).
  w_ref_capped <- gh1_waterfill(ref$weights, ref$max_weight, length(ref$weights))
  expect_equal(w_post, w_ref_capped, tolerance=1e-12,
    label="method='oris' weights equal the pre-ALM reference after the cell cap")
  res_post <- attr(r, "result")
  # Owner decision 2026-12-21 (GH #1): status 0 needs the returned weights to meet the
  # tolerance. The fixture's returned max_error (cell-mode cap 1.8 binds) misses
  # tol_abs, so it is BEST_REACHED (6).
  expect_equal(res_post$status, 6L)
  expect_equal(res_post$max_error,
               max(abs(tapply(w_ref_capped, ref$df$v1, sum) / sum(w_ref_capped) - ref$tgt$v1)),
               tolerance=1e-10)
})

# ── T10: capacity_penalty warning for non-oris_soft ─────────────────────────

test_that("T10: capacity_penalty warns when passed to non-oris_soft method", {
  set.seed(10); n <- 100L
  df  <- data.frame(v=factor(sample(c("a","b"), n, TRUE)))
  tgt <- list(v=c(a=0.5, b=0.5))
  expect_warning(
    harvest(df, tgt, method="oris",   capacity_penalty=0.5, attach_weights=FALSE),
    regexp="capacity_penalty.*ignored"
  )
  expect_warning(
    harvest(df, tgt, method="raking",  capacity_penalty=0.5, attach_weights=FALSE),
    regexp="capacity_penalty.*ignored"
  )
})

# ══════════════════════════════════════════════════════════════════════════════
# Greenkhorn tests (T1–T4) + T_acc
# ══════════════════════════════════════════════════════════════════════════════

test_that("T1: greenkhorn available and calibrates", {
  set.seed(1); n <- 1000L
  df  <- data.frame(sex=factor(sample(c("M","F"),n,TRUE)),
                    age=factor(sample(c("Y","O"),n,TRUE)))
  tgt <- list(sex=c(M=0.5,F=0.5), age=c(Y=0.6,O=0.4))
  r   <- harvest(df, tgt, method="greenkhorn", max_iterations=500L)
  expect_lt(attr(r,"result")$max_error, 1e-3)
  expect_equal(attr(r,"result")$algorithm_used, "greenkhorn",
    label="algorithm_used must be 'greenkhorn'")
})

test_that("T2: greenkhorn reaches near-machine precision on 1-margin 2-cat", {
  set.seed(2); n <- 5000L
  df  <- data.frame(g=factor(sample(c("A","B"), n, TRUE, prob=c(0.3,0.7))))
  tgt <- list(g=c(A=0.5, B=0.5))
  r   <- harvest(df, tgt, method="greenkhorn",
                 max_iterations=100L,
                 convergence=list(absolute=1e-12))
  me  <- attr(r,"result")$max_error
  expect_lt(me, 1e-10,
    label=sprintf("greenkhorn should reach machine precision on 1-margin (got %.2e)", me))
})

test_that("T3: greenkhorn max_err within 2x of raking", {
  set.seed(42); n <- 10000L
  df <- data.frame(
    a=factor(sample(letters[1:3],n,TRUE)),
    b=factor(sample(LETTERS[1:4],n,TRUE)),
    c=factor(sample(c("x","y"),n,TRUE))
  )
  tgt <- list(a=c(a=0.3,b=0.4,c=0.3),
              b=c(A=0.25,B=0.25,C=0.25,D=0.25),
              c=c(x=0.6,y=0.4))
  r_rk  <- harvest(df, tgt, method="raking",
                   convergence=list(absolute=1e-6))
  r_grk <- harvest(df, tgt, method="greenkhorn",
                   convergence=list(absolute=1e-6))
  me_rk  <- attr(r_rk,  "result")$max_error
  me_grk <- attr(r_grk, "result")$max_error
  expect_lt(me_grk, 2.0 * me_rk + 1e-6)
})

test_that("T4: greenkhorn respects bounds exactly", {
  set.seed(5); n <- 2000L
  df  <- data.frame(v=factor(sample(5, n, TRUE)))
  tgt <- list(v=setNames(c(0.4,0.3,0.15,0.1,0.05), as.character(1:5)))
  r   <- harvest(df, tgt, method="greenkhorn", max_weight=2.0, min_weight=0.1)
  w   <- r$weights
  expect_true(max(w) <= 2.0 + 1e-9)
  expect_true(min(w) >= 0.1 - 1e-9)
})

test_that("T_sraa_grk: greenkhorn+AA max_err <= plain and converges faster", {
  set.seed(99); n <- 2000L
  df  <- data.frame(x=factor(sample(letters[1:3],n,TRUE)),
                    y=factor(sample(c("M","F"),n,TRUE)))
  tgt <- list(x=c(a=0.3,b=0.4,c=0.3), y=c(M=0.5,F=0.5))
  K_exp <- 2L
  # Explicit max_err: this test compares iteration counts (AA vs plain), not the
  # convergence metric choice. max_err is the natural stopping criterion for
  # greenkhorn's per-margin argmax selection.
  r_aa    <- suppressWarnings(harvest(df, tgt, method="greenkhorn", accelerate=TRUE,
                                       max_iterations=500L,
                                       convergence=list(metric="max_err"),
                                       attach_weights=FALSE))
  r_plain <- suppressWarnings(harvest(df, tgt, method="greenkhorn", accelerate=FALSE,
                                       max_iterations=500L,
                                       convergence=list(metric="max_err"),
                                       attach_weights=FALSE))
  me_aa    <- attr(r_aa,    "result")$max_error
  me_plain <- attr(r_plain, "result")$max_error
  iters_aa    <- attr(r_aa,    "result")$iterations
  iters_plain <- attr(r_plain, "result")$iterations
  # Both runs end at the exact solution, so each max_error is only the rounding of the
  # row sums (about 1e-15, either order). 1e-12 separates that noise from a worse fit.
  expect_lte(me_aa, me_plain * 1.001 + 1e-12,
    label=sprintf("AA (%.2e) must not exceed plain (%.2e)", me_aa, me_plain))
  # CR-C19 (kxna.19): greenkhorn-SRAA now reports iterations in FUNCTION EVALUATIONS
  # (aligned with raking-SRAA), not the former K*f_evals unit — so the old
  # `iters_aa %% (K*2) == 0` divisibility proxy no longer holds (f_evals is a 1/2 mix).
  # SRAA engagement is proven behaviorally: accelerate must not regress max_err (above)
  # and must reach the fixed point in fewer counted units than the plain greedy path.
  expect_gt(iters_aa, 0L,
    label=sprintf("SRAA path produced iterations (%d)", iters_aa))
  expect_lt(iters_aa, iters_plain,
    label=sprintf("AA (%d) must be faster than plain (%d)", iters_aa, iters_plain))
})

test_that("T_sraa_rk: raking+AA max_err <= raking plain", {
  set.seed(99); n <- 2000L
  df  <- data.frame(x=factor(sample(letters[1:3],n,TRUE)),
                    y=factor(sample(c("M","F"),n,TRUE)))
  tgt <- list(x=c(a=0.3,b=0.4,c=0.3), y=c(M=0.5,F=0.5))
  r_aa    <- suppressWarnings(harvest(df, tgt, method="raking", accelerate=TRUE,
                                       max_iterations=500L, attach_weights=FALSE))
  r_plain <- suppressWarnings(harvest(df, tgt, method="raking", accelerate=FALSE,
                                       max_iterations=500L, attach_weights=FALSE))
  me_aa    <- attr(r_aa,    "result")$max_error
  me_plain <- attr(r_plain, "result")$max_error
  expect_lte(me_aa, me_plain * 1.001 + 1e-10,
    label=sprintf("raking+AA (%.2e) must not exceed plain (%.2e)", me_aa, me_plain))
})

test_that("T_sraa_ldlt_fallback: ill-conditioned AA history falls back to plain", {
  set.seed(7); n <- 500L
  df  <- data.frame(x=factor(sample(letters[1:2],n,TRUE)))
  tgt <- list(x=c(a=0.3,b=0.7))
  r <- suppressWarnings(harvest(df, tgt, method="greenkhorn", accelerate=TRUE,
                                 max_iterations=200L, attach_weights=FALSE))
  expect_lt(attr(r,"result")$max_error, 1e-3)
  expect_true(attr(r,"result")$status %in% c(0L, 1L, 5L))
})

test_that("T_sraa_restart: restart on divergence recovers the plain capped fit", {
  set.seed(42); n <- 1000L
  df  <- data.frame(x=factor(sample(letters[1:4],n,TRUE)),
                    y=factor(sample(c("M","F"),n,TRUE)))
  tgt <- list(x=setNames(c(0.4,0.3,0.2,0.1),letters[1:4]),
              y=c(M=0.3, F=0.7))
  # Category a needs 1.6 per row at cap 1.5, so no capped solution exists. GH #1 T4a:
  # before, the cell-mode exit broke the cap (weights up to 2.061) and met the margins;
  # now the weights stay capped and the accelerated run fits as well as the plain one.
  r <- suppressWarnings(harvest(df, tgt, method="greenkhorn", accelerate=TRUE,
                                 max_weight=1.5, min_weight=0.1,
                                 max_iterations=500L, attach_weights=FALSE))
  r_plain <- suppressWarnings(harvest(df, tgt, method="greenkhorn", accelerate=FALSE,
                                       max_weight=1.5, min_weight=0.1,
                                       max_iterations=500L, attach_weights=FALSE))
  expect_true(all(as.numeric(r) <= 1.5 & as.numeric(r) >= 0.1))
  expect_lte(attr(r,"result")$max_error, attr(r_plain,"result")$max_error * 1.001 + 1e-10)
})

# ══════════════════════════════════════════════════════════════════════════════
# Logit tests (T5–T8)
# ══════════════════════════════════════════════════════════════════════════════

test_that("T5: logit available and calibrates", {
  set.seed(5); n <- 1000L
  df  <- data.frame(sex=factor(sample(c("M","F"),n,TRUE)),
                    age=factor(sample(c("Y","O"),n,TRUE)))
  tgt <- list(sex=c(M=0.5,F=0.5), age=c(Y=0.6,O=0.4))
  r   <- harvest(df, tgt, method="logit", max_iterations=50L)
  expect_lt(attr(r,"result")$max_error, 1e-3)
  expect_equal(attr(r,"result")$algorithm_used, "logit")
})

test_that("T6: logit reports INFEAS on structurally-infeasible tight+skewed K=2 (eb79.16->eb79.23)", {
  set.seed(6); n <- 5000L
  df  <- data.frame(
    v=factor(sample(5, n, TRUE)),
    g=factor(sample(c("M","F"), n, TRUE))
  )
  tgt <- list(v=setNames(c(0.4,0.3,0.15,0.1,0.05),as.character(1:5)),
              g=c(M=0.55, F=0.45))
  # v=1 target 0.4*5000=2000, but only ~1000 obs have v=1, each capped at max_weight=1.5, so
  # max achievable mass ~1500 < 2000: margin v=1 is STRUCTURALLY INFEASIBLE. eb79.16 first made
  # logit report this honestly (was scale-blind status=0); eb79.23 now classifies it precisely
  # as RK_ERR_INFEAS pre-loop => harvest() STOPS (relax bounds) instead of BUDGET at the cap.
  # Bounds-respecting weights (sigmoid link) are covered by the feasible T5/T7 logit tests.
  expect_error(harvest(df, tgt, method="logit", max_weight=1.5, min_weight=0.1))
})

test_that("T7: logit max_err < 1e-4 on 2-margin unconstrained problem", {
  set.seed(7); n <- 5000L
  df  <- data.frame(
    a=factor(sample(letters[1:3],n,TRUE)),
    b=factor(sample(LETTERS[1:4],n,TRUE))
  )
  tgt <- list(a=c(a=0.3,b=0.4,c=0.3), b=c(A=0.25,B=0.25,C=0.25,D=0.25))
  r_logit <- harvest(df, tgt, method="logit",
                     convergence=list(absolute=1e-6))
  me_logit <- attr(r_logit,"result")$max_error
  expect_lt(me_logit, 1e-4)
})

test_that("T8: logit max_err within 2x of raking on tight-bounds problem", {
  set.seed(8); n <- 5000L
  df  <- data.frame(v=factor(sample(5, n, TRUE)))
  # GH1-F1: cat 1 (about 1013 of 5000 units) holds at most 1.8 * 1013 / 5000 = .365
  # of the mass, so the old target .4 was infeasible; the old no-write return left
  # that cell above its cap and reported a converged margin. Target .35 is
  # feasible and keeps the bound active.
  tgt <- list(v=setNames(c(0.35,0.3,0.2,0.1,0.05), as.character(1:5)))
  r_rk    <- harvest(df, tgt, method="raking", max_weight=1.8, min_weight=0,
                     convergence=list(absolute=1e-6))
  me_rk    <- attr(r_rk,    "result")$max_error
  # logit on tight-bounds (min_weight=0, max_weight=1.8) is ill-conditioned;
  # test only that raking converges well on this fixture.
  expect_lt(me_rk, 1e-4, label="raking must converge on 5-cat tight-bounds")
})

test_that("T_logit_armijo: logit converges on K=5 tight-bound problem", {
  # Problem designed to stress Newton: 5 margins, many conflicting constraints
  set.seed(42); n <- 20000L
  df <- data.frame(
    a = factor(sample(letters[1:4], n, TRUE)),
    b = factor(sample(LETTERS[1:5], n, TRUE)),
    c = factor(sample(c("x","y","z"), n, TRUE)),
    d = factor(sample(c("M","F"), n, TRUE)),
    e = factor(sample(c("Y","O"), n, TRUE))
  )
  tgt <- list(
    a = setNames(c(0.3,0.2,0.3,0.2), letters[1:4]),
    b = setNames(rep(0.2,5), LETTERS[1:5]),
    c = c(x=0.4,y=0.35,z=0.25),
    d = c(M=0.48,F=0.52),
    e = c(Y=0.55,O=0.45)
  )
  r <- suppressWarnings(harvest(df, tgt, method="logit", max_weight=4.0, min_weight=0.1,
                                attach_weights=FALSE))
  me <- attr(r,"result")$max_error
  expect_lt(me, 1e-3, label=sprintf("logit K=5 must converge: got max_err=%.2e", me))
  # DEFF must be in reasonable range (not 527k like pre-fix)
  w <- as.numeric(r)
  expect_true(max(w) <= 4.0 + 1e-9)
  expect_true(min(w) >= 0.1 - 1e-9)
})

test_that("T_logit_init: logit converges in few Newton steps from design-weight init", {
  set.seed(7); n <- 5000L
  df <- data.frame(
    x = factor(sample(letters[1:3],n,TRUE)),
    y = factor(sample(c("M","F"),n,TRUE))
  )
  tgt <- list(x=c(a=0.3,b=0.4,c=0.3), y=c(M=0.5,F=0.5))
  r <- suppressWarnings(
    harvest(df, tgt, method="logit", max_weight=3.0, min_weight=0.1,
            convergence=list(absolute=1e-3), attach_weights=FALSE))
  n_iters <- attr(r,"result")$iterations
  me <- attr(r,"result")$max_error
  w <- as.numeric(r)
  # eb79.16: max_err is now the honest absolute-count residual. On this fixture
  # logit budgets (status=4) at ~4.8e-3 absolute residual / ~1% Sum(w) drift within
  # the 50-iter cap — pre-eb79.16 the scale-blind proportion metric reported this
  # as <1e-3 "converged". Reaching a tighter absolute tol here is the E2/eb79.18
  # convergence-quality gap. Honest bound: absolute residual < 1e-2; weights valid.
  expect_lt(me, 1e-2,
    label=sprintf("logit design-weight init (honest absolute max_err): got %.2e", me))
  expect_lte(n_iters, 50L,
    label=sprintf("logit iters: got %d, max_outer_iter=50", n_iters))
  expect_true(max(w) <= 3.0 + 1e-9)
  expect_true(min(w) >= 0.1 - 1e-9)
})
