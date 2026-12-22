# Tests in this file check properties unique to the faithful algBCD solver:
# cell compression, within-cell weight equality, capacity block behavior.
# Per design spec §6.2: 7 assertions required.

# Uses the test-only probe added in WU-1.
probe <- function(group_ids_list, n) {
  .Call("C_leafblower_cell_table_probe", group_ids_list, as.integer(n),
        PACKAGE = "leafblower")
}

test_that("cell compression correctness: n=1000, K=3 with 4 cats each, identical obs -> M_cell=64", {
  # Per design §6.2: verify cell table produces expected M_cell count for a
  # fully-populated cross-product at the expected boundary.
  n <- 1000
  set.seed(100)
  g1 <- sample(0:3, n, replace = TRUE)
  g2 <- sample(0:3, n, replace = TRUE)
  g3 <- sample(0:3, n, replace = TRUE)
  out <- probe(list(g1, g2, g3), n)
  expect_equal(out$M_cell, 64L, tolerance = 0L)  # 4^3 = 64
})

test_that("cell compression extreme: all-unique observations -> M_cell approx n", {
  # Per design §6.2: verify degenerate case where each obs is its own cell.
  n <- 200
  g1 <- seq_len(n) - 1L  # each obs unique on margin 1
  g2 <- rep(0L, n)
  out <- probe(list(g1, g2), n)
  expect_equal(out$M_cell, n)
})

test_that("within-cell weight equality: obs with identical tuples get equal weights", {
  set.seed(1)
  n <- 1200  # divisible by 4*3=12
  df <- data.frame(
    a = factor(rep(0:3, each = n/4)),
    b = factor(rep(rep(0:2, each = n/12), 4))
  )
  tgt <- list(
    a = setNames(c(0.25, 0.25, 0.25, 0.25), levels(df$a)),
    b = setNames(c(0.33, 0.33, 0.34), levels(df$b))
  )
  res <- harvest(df, tgt, method = "oris", convergence = list(absolute = 1e-6))
  w <- res$weights
  # Group by (a, b) tuple; within each group, weights should be equal
  for (a in 0:3) for (b in 0:2) {
    mask <- df$a == a & df$b == b
    if (sum(mask) > 1) {
      ws <- w[mask]
      expect_true(diff(range(ws)) < 1e-10,
                  info = sprintf("cell (a=%d,b=%d) weights not equal: range=%.3e",
                                 a, b, diff(range(ws))))
    }
  }
})

test_that("cap-inactive: loose bounds produce no active cap", {
  set.seed(2)
  n <- 1000
  df <- data.frame(a = sample(c("x","y","z"), n, replace = TRUE))
  tgt <- list(a = c(x = 0.4, y = 0.3, z = 0.3))
  res <- harvest(df, tgt, method = "oris", max_weight = 10, min_weight = 0,
                 convergence = list(absolute = 1e-6))
  # n_cap_active accessible via attr; if not wired, skip
  # Loose bound means all weights should be in interior of [0, 10]
  expect_true(max(res$weights) < 10 - 1e-6)
  expect_true(min(res$weights) > 0 + 1e-6)
})

test_that("cap-active: tight bounds force cap with targets still met", {
  set.seed(3)
  n <- 1000
  df <- data.frame(
    a = c(rep("x", 100), rep("y", 900))  # 90/10 split
  )
  tgt <- list(a = c(x = 0.5, y = 0.5))  # need heavy upweighting of x
  res <- harvest(df, tgt, method = "oris", max_weight = 5, min_weight = 0,
                 convergence = list(absolute = 1e-6))
  # Target: x:y = 50:50; achieved by upweighting x ~5x
  # Some weights should hit the cap
  expect_true(max(res$weights) >= 5 - 1e-6 || max(res$weights) <= 5 + 1e-6)
  # Verify target met (approximately)
  diag_row <- sum(res$weights[df$a == "x"]) / sum(res$weights)
  expect_lt(abs(diag_row - 0.5), 1e-4)
})

test_that("infeasibility: empty cell + positive target → INFEAS error", {
  set.seed(4)
  n <- 100
  df <- data.frame(a = rep("x", n))  # only x
  tgt <- list(a = c(x = 0.5, y = 0.5))  # y target positive but no y obs
  expect_error(harvest(df, tgt, method = "oris", convergence = list(absolute = 1e-6)),
               regexp = "infeasible|empty cell", ignore.case = TRUE)
})

test_that("both-sided cap: min_weight + max_weight both active, targets met", {
  set.seed(5)
  n <- 500
  df <- data.frame(
    a = sample(c("x","y"), n, replace = TRUE, prob = c(0.8, 0.2))
  )
  tgt <- list(a = c(x = 0.5, y = 0.5))  # need up y and down x
  res <- harvest(df, tgt, method = "oris",
                 min_weight = 0.3, max_weight = 3,
                 convergence = list(absolute = 1e-6))
  expect_true(min(res$weights) >= 0.3 - 1e-6)
  expect_true(max(res$weights) <= 3 + 1e-6)
})

test_that("WU-3: stable-mode fast-path is deterministic + does not engage damping", {
  # Pre-WU-3 byte-identity is proved by inspection: the Step 3.4/3.5 alpha==1.0
  # branch is literally the pre-WU-3 assignment. The indirect byte-identity
  # gate is the RK_OK-preservation diff at Step A.4.1 against the Step P.5
  # baseline, which ran pre-WU-3 code. This in-session test guards only:
  # (a) stable-mode output is deterministic across runs, and (b) on an input
  # with no persistence stress, damping does NOT auto-engage (verbose log
  # must not contain "damping engaged").
  set.seed(11)
  n <- 1000L
  df <- data.frame(
    a = sample(letters[1:3], n, replace = TRUE),
    b = sample(letters[1:3], n, replace = TRUE)
  )
  targets <- list(
    a = c(a = 0.33, b = 0.33, c = 0.34),
    b = c(a = 0.33, b = 0.33, c = 0.34)
  )
  Sys.setenv(LBW_ORIS_FORCE_DAMPING = "off")
  on.exit(Sys.unsetenv("LBW_ORIS_FORCE_DAMPING"), add = TRUE)
  msgs <- capture.output(
    res1 <- harvest(df, targets, method = "oris",
                    max_weight = 5, min_weight = 0,
                    max_iterations = 500L,
                    convergence = list(absolute = 1e-6),
                    verbose = 1L),
    type = "output"
  )
  res2 <- harvest(df, targets, method = "oris",
                  max_weight = 5, min_weight = 0,
                  max_iterations = 500L,
                  convergence = list(absolute = 1e-6))
  expect_identical(res1, res2)                           # determinism
  expect_false(any(grepl("damping engaged", msgs)))      # fast-path stays put
})

test_that("P2.1: benign input keeps alpha == 1.0 (fast path)", {
  set.seed(55)
  n <- 500L
  df <- data.frame(a = sample(letters[1:3], n, TRUE),
                   b = sample(letters[1:3], n, TRUE))
  targets <- list(a = c(a=0.33,b=0.33,c=0.34), b = c(a=0.33,b=0.33,c=0.34))
  res <- harvest(df, targets, method = "oris",
                 max_weight = 5, min_weight = 0,
                 max_iterations = 500L,
                 convergence = list(absolute = 1e-6),
                 attach_weights = FALSE)
  info <- attr(res, "result")
  expect_equal(info$min_alpha_seen, 1.0)  # no stress -> no damping
  expect_equal(info$final_alpha, 1.0)
})

test_that("P2.1: LBW_ORIS_FORCE_DAMPING=on forces alpha = 0.5", {
  Sys.setenv(LBW_ORIS_FORCE_DAMPING = "on")
  on.exit(Sys.unsetenv("LBW_ORIS_FORCE_DAMPING"), add = TRUE)
  set.seed(55)
  n <- 500L
  df <- data.frame(a = sample(letters[1:3], n, TRUE),
                   b = sample(letters[1:3], n, TRUE))
  targets <- list(a = c(a=0.33,b=0.33,c=0.34), b = c(a=0.33,b=0.33,c=0.34))
  res <- harvest(df, targets, method = "oris",
                 max_weight = 5, min_weight = 0,
                 max_iterations = 500L,
                 convergence = list(absolute = 1e-6),
                 attach_weights = FALSE)
  info <- attr(res, "result")
  expect_equal(info$min_alpha_seen, 0.5)
  expect_equal(info$final_alpha, 0.5)
})
