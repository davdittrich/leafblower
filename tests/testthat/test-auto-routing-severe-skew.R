library(leafblower)

# WH-g: AUTO routing target-skew gate (Epic-H).
# Rule: K>=5 + M_cell/n>0.9 + target_skew>5 -> oris primary (else newton_kl); a NOCONV/BUDGET/BEST_REACHED exit tries newton_kl.
# Fixtures use K=5 with 5-cat margins and n=300 to force M_cell/n ~ 1.0
# (5^5 = 3125 possible cells, ~300 unique tuples in random sample).

make_zero_compress_df <- function(seed = 1L, n = 300L, K = 5L, ncat = 5L) {
  set.seed(seed)
  cats <- letters[seq_len(ncat)]
  df <- as.data.frame(lapply(seq_len(K),
    function(k) factor(sample(cats, n, TRUE))),
    stringsAsFactors = FALSE)
  names(df) <- paste0("m", seq_len(K))
  df
}

test_that("WH-g: AUTO routes severe-skew K>=5 to oris", {
  df <- make_zero_compress_df(seed = 13L)
  # Severe skew per margin: max/min = 0.7/0.075 = 9.33 > 5
  tgt <- lapply(df, function(f) {
    p <- c(0.7, 0.075, 0.075, 0.075, 0.075)
    setNames(p, levels(f))
  })
  # Primary route and retry are asserted separately from the verbose log: plain ORIS
  # misses its criterion here, so the retry runs. AUTO keeps it only when it fits better by
  # the selected metric (GH #1 T4b); here newton_kl fits better.
  r <- NULL
  msgs <- capture.output(type = "output",
    r <- suppressWarnings(
      harvest(df, tgt, method = "auto", max_weight = 130, min_weight = 0,
              max_iterations = 20L, attach_weights = FALSE, verbose = 1L)))
  expect_true(any(grepl("ORIS iter 1:", msgs)),
    label = "WH-g severe-skew K=5: primary route is oris")
  expect_true(any(grepl("retrying with newton_kl", msgs)),
    label = "WH-g severe-skew K=5: a missed criterion triggers the retry")
  o <- suppressWarnings(harvest(df, tgt, method = "oris", max_weight = 130, min_weight = 0,
                                max_iterations = 20L, attach_weights = FALSE))
  expect_lt(gh1_mkl_solver(as.numeric(r), df, tgt), gh1_mkl_solver(as.numeric(o), df, tgt))
  expect_equal(attr(r, "algorithm"), "newton_kl",
    label = "WH-g severe-skew K=5: final algorithm is the better fit's")
})

test_that("WH-g: AUTO keeps moderate-skew K>=5 on newton_kl", {
  df <- make_zero_compress_df(seed = 2L)
  # Moderate skew per margin: max/min = 0.4/0.1 = 4 <= 5
  tgt <- lapply(df, function(f) {
    p <- c(0.4, 0.2, 0.2, 0.1, 0.1)
    setNames(p, levels(f))
  })
  r <- suppressWarnings(harvest(df, tgt, method = "auto",
    max_weight = 10, min_weight = 0,
    max_iterations = 100L, attach_weights = FALSE, verbose = 0L))
  expect_equal(attr(r, "algorithm"), "newton_kl",
    label = sprintf("WH-g moderate-skew K=5: expected newton_kl got %s",
                    attr(r, "algorithm")))
})

# PAR.1 (leafblower-6uhm.1): AUTO routing comparator parity R vs Python.
# c_api.cpp routes with M_cell*10 >= n*9 (>=); r_bridge.cpp historically used
# > and diverged at the EXACT boundary M_cell/n == 0.9. This fixture is
# engineered so estimate_M_cell == 18 over n == 20 rows => 18*10 == 20*9 == 180,
# i.e. M_cell/n == 0.9 exactly. With K>=5 and moderate skew the >= branch must
# select newton_kl (the compressed-ORIS branch only fires when 0.9 is NOT met).
make_boundary_df <- function() {
  cats <- letters[1:5]; K <- 5L
  # 18 distinct 5-tuples (deterministic, no RNG, all 5 levels per margin).
  # Stride 173 (coprime-ish with 5^5=3125) over the full enumeration spreads
  # levels so every margin is feasible against the moderate-skew targets.
  base <- as.matrix(expand.grid(rep(list(seq_len(5L)), K)))
  idx <- ((seq_len(18L) - 1L) * 173L) %% nrow(base) + 1L
  rows <- base[idx, , drop = FALSE]
  # duplicate first 2 tuples -> n=20 rows, 18 distinct cells
  dat <- rbind(rows, rows[1:2, , drop = FALSE])
  df <- as.data.frame(
    lapply(seq_len(K), function(k) factor(cats[dat[, k]], levels = cats)),
    stringsAsFactors = TRUE)
  names(df) <- paste0("m", seq_len(K))
  rownames(df) <- NULL
  df
}

test_that("PAR.1: AUTO at exact M_cell/n==0.9 boundary routes via >= (parity with c_api)", {
  df <- make_boundary_df()
  expect_identical(nrow(df), 20L)
  expect_identical(nrow(unique(df)), 18L)  # M_cell == 18 => 18*10 == 20*9
  # Moderate skew (max/min = 0.4/0.1 = 4 <= 5) => >= branch picks newton_kl.
  tgt <- lapply(df, function(f) {
    p <- c(0.4, 0.2, 0.2, 0.1, 0.1)
    setNames(p, levels(f))
  })
  r <- suppressWarnings(harvest(df, tgt, method = "auto",
    max_weight = 20, min_weight = 0,
    max_iterations = 200L, attach_weights = FALSE, verbose = 0L))
  # >= branch -> K>=5 + moderate skew -> newton_kl. The buggy > branch would
  # fall through to the compressed-ORIS path and return "oris".
  expect_equal(attr(r, "algorithm"), "newton_kl",
    label = sprintf("PAR.1 boundary: expected newton_kl (>= branch) got %s",
                    attr(r, "algorithm")))
})

test_that("WH-g: AUTO with min_target=0 takes severe-skew branch (no div-by-zero)", {
  df <- make_zero_compress_df(seed = 3L)
  # min target == 0: floor at 1e-12 forces target_skew large -> severe-skew
  # branch. oris may NOCONV on infeasible target; auto-fallback -> newton_kl.
  # Either path is acceptable; the test checks NO CRASH and NOT-raking.
  tgt <- lapply(df, function(f) {
    p <- c(0.55, 0.30, 0.10, 0.05, 0.0)
    setNames(p, levels(f))
  })
  r <- suppressWarnings(harvest(df, tgt, method = "auto",
    max_weight = 10, min_weight = 0,
    max_iterations = 300L, attach_weights = FALSE, verbose = 0L))
  alg <- attr(r, "algorithm")
  expect_true(alg %in% c("oris", "newton_kl"),
    label = sprintf("WH-g zero-min-target: must not crash and not route raking; got %s",
                    alg))
})
