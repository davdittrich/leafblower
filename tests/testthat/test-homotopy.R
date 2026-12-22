test_that("P-A homotopy reduces the returned errRp vs baseline (tight-clamp synthetic)", {
  set.seed(31415)
  n <- 5000
  K <- 5
  data <- data.frame(
    v1 = factor(sample(1:4, n, replace = TRUE)),
    v2 = factor(sample(1:3, n, replace = TRUE)),
    v3 = factor(sample(1:5, n, replace = TRUE)),
    v4 = factor(sample(1:2, n, replace = TRUE)),
    v5 = factor(sample(1:6, n, replace = TRUE))
  )
  target <- list(
    v1 = c("1"=0.1, "2"=0.4, "3"=0.4, "4"=0.1),
    v2 = c("1"=0.5, "2"=0.3, "3"=0.2),
    v3 = c("1"=0.1, "2"=0.1, "3"=0.4, "4"=0.3, "5"=0.1),
    v4 = c("1"=0.7, "2"=0.3),
    v5 = c("1"=0.05, "2"=0.05, "3"=0.5, "4"=0.2, "5"=0.15, "6"=0.05)
  )
  max_w <- 2  # tight clamp — many cells saturate, slow-rate regime

  tmp_base <- tempfile(fileext = ".csv")
  tmp_homo <- tempfile(fileext = ".csv")
  probe_iters <- "50,100,200,500"

  base <- withr::with_envvar(
    c(LBW_TRAJECTORY_AT = probe_iters, LBW_TRAJECTORY_OUT = tmp_base),
    leafblower::harvest(data, target, max_weight = max_w,
                        method = "oris",
                        max_iterations = 500,
                        convergence = list(absolute = 1e-12),
                        attach_weights = FALSE))

  homo <- withr::with_envvar(
    c(LBW_TRAJECTORY_AT = probe_iters, LBW_TRAJECTORY_OUT = tmp_homo),
    leafblower::harvest(data, target, max_weight = max_w,
                        method = "oris",
                        max_iterations = 500,
                        convergence = list(absolute = 1e-12),
                        homotopy_levels = 5,
                        homotopy_start_factor = 10,
                        homotopy_budget_p = 0.5,
                        attach_weights = FALSE))

  base_err <- attr(base, "result")$max_error
  homo_err <- attr(homo, "result")$max_error

  # A2: homotopy must reduce the returned errRp at identical iteration budget.
  # GH #1 T4a: the >=30% bound (probe tails .150 vs .065) held only while cell mode
  # returned weights above the cap (2.44 and 2.41 at cap 2). Capped, the returned
  # errors are .1815 (base) and .1640 (homotopy).
  expect_lt(homo_err, base_err)
})

# GH #1 F18: homotopy_end_factor is removed; the last level is exactly max_weight, and
# the preentry capacity check reads max_weight (no start/end lift).
.f18_data <- function(n = 300L, seed = 5L) {
  set.seed(seed)
  list(df = data.frame(a  = factor(sample(c("x", "y"), n, TRUE)),
                       b  = factor(sample(c("p", "q"), n, TRUE)),
                       cc = factor(sample(c("m", "o"), n, TRUE))),
       tg = list(a = c(x = .5, y = .5), b = c(p = .5, q = .5), cc = c(m = .5, o = .5)))
}

test_that("F18 capacity below n at max_weight stops at preentry under homotopy", {
  d <- .f18_data()
  for (m in c("oris", "oris_soft")) {
    expect_error(
      suppressWarnings(harvest(d$df, d$tg, method = m, max_weight = 0.8,
        homotopy_levels = 3L, homotopy_start_factor = 2, attach_weights = FALSE)),
      "sum\\(U_c\\)=240 < n=300")
  }
  set.seed(5); n <- 2000L
  df <- data.frame(a = factor(sample(c("p", "q", "r"), n, TRUE, prob = c(.5, .4, .1))))
  tg <- list(a = c(p = 1/3, q = 1/3, r = 1/3))
  for (m in c("oris", "oris_soft")) {
    expect_error(
      suppressWarnings(harvest(df, tg, method = m, max_weight = 0.6, min_weight = 0.1,
        homotopy_levels = 4L, homotopy_start_factor = 2, max_iterations = 300L,
        attach_weights = FALSE)),
      "sum\\(U_c\\)=1199\\.9999999999998 < n=2000")
  }
  # feasible control: capacity 1.2 n at max_weight runs
  r <- attr(suppressWarnings(harvest(d$df, d$tg, method = "oris", max_weight = 1.2,
        homotopy_levels = 3L, homotopy_start_factor = 2, attach_weights = FALSE)), "result")
  expect_equal(r$status, 0L)
})

test_that("F18 last homotopy level is exactly max_weight for every start factor", {
  d <- .f18_data()
  r <- attr(suppressWarnings(harvest(d$df, d$tg, method = "oris", max_weight = 3,
        homotopy_levels = 3L, homotopy_start_factor = 49, attach_weights = FALSE)), "result")
  expect_identical(r$homotopy_final_factor, 1)
})

test_that("F18 homotopy_end_factor is removed (unknown argument warning)", {
  d <- .f18_data()
  expect_warning(
    harvest(d$df, d$tg, method = "oris", max_weight = 3, homotopy_levels = 3L,
            homotopy_end_factor = 1.5, attach_weights = FALSE),
    "unknown argument\\(s\\) ignored: homotopy_end_factor")
})

test_that("F18 min_weight above the tightest level is still rejected", {
  d <- .f18_data()
  expect_error(
    harvest(d$df, d$tg, method = "oris", min_weight = 0.9, max_weight = 3,
            homotopy_levels = 3L, homotopy_start_factor = 0.2, attach_weights = FALSE),
    "invalid arguments")
})
