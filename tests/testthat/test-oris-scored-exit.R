# GH #1 S2b: ORIS checks score the weights the exit returns (oris_soft ALM
# projection, obs expansion, finalize_weights_buf), so a status-0 exit meets the
# tolerance on the returned weights and best_error describes best_weights.

max_err <- function(w, df, tg) {
  W <- sum(w)
  max(vapply(names(tg), function(v)
    max(abs(tapply(w, df[[v]], sum)[names(tg[[v]])] / W - tg[[v]])), 0))
}

test_that("oris_soft status-0 exit meets the absolute tolerance on the returned weights", {
  df <- data.frame(v = factor(c("x", "y", "y", "y")))
  tg <- list(v = c(x = .63, y = .37))
  r <- suppressWarnings(harvest(df, tg, method = "oris_soft", max_weight = 2.5,
                                convergence = list(absolute = .002)))
  a <- attr(r, "result")
  ret <- max_err(r$weights, df, tg)
  # x <= 2.5 of n = 4 caps its share at .625: no capped weights reach .002, so
  # the solver must not claim success (before S2b: status 0, returned .005).
  expect_true(a$status != 0L || ret <= .002,
              label = sprintf("status %d with returned max_err %.4g", a$status, ret))
  expect_equal(a$max_error, ret, tolerance = 1e-10)
  expect_equal(a$best_error, max_err(a$best_weights, df, tg), tolerance = 1e-10)
  expect_true(all(a$best_weights <= 2.5 + 1e-12))
})

test_that("unit mode, unequal design weights: reported errors equal the returned ones", {
  a_ <- strsplit("pqrppqpqrppppppppqpqqqppppprprpppppppppp", "")[[1]]
  b_ <- strsplit("tststststssstttssssssstttttsttttstststss", "")[[1]]
  d <- c(0.196, 2.596, 0.778, 0.616, 1.039, 0.273, 0.476, 1.087, 1.937, 1.331,
         1.034, 0.682, 1.764, 1.243, 0.199, 0.326, 0.851, 0.089, 0.866, 0.081,
         0.599, 0.927, 1.016, 2.78, 0.234, 1.926, 1.459, 0.245, 3.173, 0.43,
         0.576, 1.668, 1.855, 3.653, 0.738, 1.269, 5.316, 2.755, 1.013, 1.42)
  df <- data.frame(a = factor(a_), b = factor(b_))
  tg <- list(a = c(p = .3, q = .3, r = .4), b = c(s = .4, t = .6))
  # Second variant: zero design weights (rows the unit fill holds at min_weight).
  variants <- list(list(d = d, lo = 0), list(d = replace(d, c(1L, 6L, 15L), 0), lo = .2))
  for (v in variants) for (m in c("oris_soft", "oris")) {
    r <- suppressWarnings(harvest(df, tg, method = m, design_weights = v$d, max_weight = 4,
                                  min_weight = v$lo, bounds_mode = "unit",
                                  max_iterations = 2000L,
                                  convergence = list(metric = "max_err", absolute = 1e-12)))
    a <- attr(r, "result")
    lab <- paste(m, "min_weight", v$lo)
    # Reported max_error is the returned weights' (T1); best_error is the
    # returned best_weights' (before S2b: the unprojected iterate, 13% to 100% off).
    expect_equal(a$max_error, max_err(r$weights, df, tg), tolerance = 1e-10, label = lab)
    expect_gt(sum(a$best_weights), 0)
    expect_equal(a$best_error, max_err(a$best_weights, df, tg), tolerance = 1e-10, label = lab)
    expect_true(all(a$best_weights >= v$lo - 1e-12 & a$best_weights <= 4 + 1e-12), label = lab)
  }
})

test_that("solvable capped oris_soft still exits on the criterion within tolerance", {
  key <- rep(c("ps", "pt", "qs", "qt", "rs", "rt"), c(60, 40, 30, 70, 20, 80))
  df <- data.frame(a = factor(substr(key, 1, 1)), b = factor(substr(key, 2, 2)))
  tg <- list(a = c(p = .45, q = .30, r = .25), b = c(s = .35, t = .65))
  r <- suppressWarnings(harvest(df, tg, method = "oris_soft", max_weight = 1.48,
                                convergence = list(absolute = 1e-8), max_iterations = 2000L))
  a <- attr(r, "result")
  expect_identical(a$status, 0L)
  expect_identical(a$convergence_used$convergence_reason, "criterion")
  expect_lte(max_err(r$weights, df, tg), 1e-8)
  expect_lte(max(r$weights), 1.48 + 1e-12)
})
