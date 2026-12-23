library(leafblower)

# GH1-F116: auto runs oris first on every problem. It then tries newton_kl after status 1 or 4,
# and after status 6 when the metric is not marginal_kl.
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

test_that("WH-g: AUTO runs oris first on severe-skew targets", {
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

test_that("GH1-F116: auto starts with oris at moderate targets too", {
  # No weights within the cap meet the targets. newton_kl alone stops at a higher margin KL.
  p <- withr::with_seed(1, {
    d <- as.data.frame(setNames(lapply(1:5, function(k)
      factor(sample(letters[1:5], 300, TRUE, prob = c(.1, .15, .2, .25, .3)), levels = letters[1:5])), paste0("m", 1:5)))
    list(d = d, tg = lapply(d, function(f) setNames(c(.32, .26, .2, .14, .08), levels(f)))) })
  run <- function(m) .br_run(p$d, p$tg, m, 500L, max_weight = 1.5)
  a <- run("auto"); n <- run("newton_kl")
  expect_identical(a$alg, "oris"); expect_identical(a$status, 6L)
  expect_identical(a$w, run("oris")$w)
  expect_lt(gh1_mkl_solver(a$w, p$d, p$tg), .995 * gh1_mkl_solver(n$w, p$d, p$tg))
})

test_that("WH-g: AUTO with a target of 0 does not crash", {
  df <- make_zero_compress_df(seed = 3L)
  tgt <- lapply(df, function(f) {
    p <- c(0.55, 0.30, 0.10, 0.05, 0.0)
    setNames(p, levels(f))
  })
  r <- suppressWarnings(harvest(df, tgt, method = "auto",
    max_weight = 10, min_weight = 0,
    max_iterations = 300L, attach_weights = FALSE, verbose = 0L))
  alg <- attr(r, "algorithm")
  expect_true(alg %in% c("oris", "newton_kl"),
    label = sprintf("WH-g zero-min-target: got %s",
                    alg))
})
