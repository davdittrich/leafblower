# ──────────────────────────────────────────────────────────────────────────────
# CR-C7 (kxna.7): the last step counts for the returned weights, also when the budget ends the run.
# CR-C8 (kxna.8): a step is only taken at a length that the line search evaluated.
# ──────────────────────────────────────────────────────────────────────────────

test_that("logit best-iterate captures the final post-step at BUDGET (CR-C7)", {
  set.seed(7); n <- 800L
  df <- data.frame(
    a = factor(sample(c("A", "B", "C"), n, TRUE, prob = c(.5, .3, .2))),
    b = factor(sample(c("X", "Y"),      n, TRUE, prob = c(.6, .4)))
  )
  tg <- list(a = c(A = .34, B = .33, C = .33), b = c(X = .5, Y = .5))

  # Two Newton steps (BUDGET at step 2): best_error is the error of the returned weights after
  # BOTH steps (3.18e-3), not after one (3.50e-2).
  r2 <- attr(suppressWarnings(harvest(df, tg, method = "logit", max_iterations = 2L,
                                      attach_weights = FALSE)), "result")
  r3 <- attr(suppressWarnings(harvest(df, tg, method = "logit", max_iterations = 3L,
                                      attach_weights = FALSE)), "result")
  expect_equal(r2$best_error, 3.17649064e-03, tolerance = 1e-4)
  expect_lt(r3$best_error, r2$best_error)        # strictly better with one more step
})

test_that("logit still converges cleanly on a well-conditioned problem (CR-C8)", {
  set.seed(11); n <- 1000L
  df <- data.frame(a = factor(sample(c("A", "B", "C"), n, TRUE)),
                   b = factor(sample(c("X", "Y"), n, TRUE)))
  tg <- list(a = c(A = 1/3, B = 1/3, C = 1/3), b = c(X = .5, Y = .5))
  w <- suppressWarnings(harvest(df, tg, method = "logit",
                                max_iterations = 100L, attach_weights = FALSE))
  r <- attr(w, "result")
  expect_identical(r$status, 0L)
  expect_lt(r$max_error, 1e-6)
  expect_equal(sum(w), n, tolerance = 1e-6)
})

test_that("logit enforces Sigma w = n and returned == reported best_error on BUDGET (CR-C7b/dtk8)", {
  # On BUDGET/STALL exit logit returned its cell iterate unscaled (Sigma w = 802 for
  # n=800) and reported the cell-iterate residual, which differs from what the
  # obs-expanded weights realize. Fix routes the best iterate through finalize_weights_buf
  # (Sigma w = n) and computes best_error from the finalized RETURNED weights.
  set.seed(7L); n <- 800L
  df <- data.frame(a = factor(sample(c("x", "y", "z"), n, TRUE, prob = c(.5, .3, .2))),
                   b = factor(sample(c("s", "t"), n, TRUE, prob = c(.6, .4))))
  tg <- list(a = c(x = .34, y = .33, z = .33), b = c(s = .5, t = .5))
  o <- suppressWarnings(harvest(df, tg, method = "logit", max_iterations = 2L,
                                attach_weights = FALSE))
  r <- attr(o, "result"); w <- as.numeric(o)
  expect_equal(r$status, 4L)                       # BUDGET
  expect_equal(sum(w), n, tolerance = 1e-9)        # Sigma w = n enforced (was 802.67)

  # Recompute the max absolute-count margin residual from the RETURNED weights.
  resid <- 0
  for (v in names(tg)) {
    agg <- tapply(w, df[[v]], sum)
    for (lv in names(tg[[v]]))
      resid <- max(resid, abs(tg[[v]][[lv]] * n - agg[[lv]]) / n)
  }
  .expect_resid(r$max_error, resid)   # returned == reported (mxcl.5)
})
