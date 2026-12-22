## GH1-N1 (leafblower-v0jp): an NA row of margin k is not a category of any
## margin. The cell table once stored NA as category cat_counts[k]; the
## normal-equation fill (greg, logit, chebyshev) then read it as category 0 of
## margin k+1, or one past the end of its buffer when margin k was the last.

## N1a (K = 3, packed cell keys) or N1b (K = 9, general cell keys), with the
## NA margin first, in the middle or last.
.n1_fixture <- function(K) {
  if (K == 3) {
    set.seed(3); n <- 200
    d <- data.frame(a = sample(c("p", "q"), n, TRUE),
                    b = sample(c("s", "t", "u"), n, TRUE),
                    c = sample(c("x", "y"), n, TRUE))
    d$b[sample(n, 20)] <- NA
    tg <- list(a = c(p = .55, q = .45), b = c(s = .3, t = .3, u = .4),
               c = c(x = .5, y = .5))
    orders <- list(first = c("b", "a", "c"), middle = c("a", "b", "c"),
                   last = c("a", "c", "b"))
  } else {
    set.seed(9); n <- 400
    v <- paste0("m", 1:9)
    d <- as.data.frame(setNames(lapply(v, function(x) sample(c("l", "h"), n, TRUE)), v))
    d$m5[sample(n, 40)] <- NA
    tg <- setNames(rep(list(c(l = .45, h = .55)), 9), v)
    rest <- setdiff(v, "m5")
    orders <- list(first = c("m5", rest), middle = v, last = c(rest, "m5"))
  }
  list(d = d, tg = tg, orders = orders, n = n)
}

.n1_run <- function(f, m, o) {
  cols <- f$orders[[o]]
  as.numeric(suppressWarnings(
    harvest(f$d[cols], f$tg[cols], method = m, attach_weights = FALSE)))
}

## Named-category weight sums over every margin, in the fixed order of f$tg.
.n1_sums <- function(f, w) {
  unlist(lapply(names(f$tg), function(v) tapply(w, f$d[[v]], sum)))
}

test_that("greg and logit category sums do not depend on where the NA margin sits", {
  for (K in c(3, 9)) {
    f <- .n1_fixture(K)
    for (m in c("greg", "logit")) {
      gap <- max(abs(.n1_sums(f, .n1_run(f, m, "first")) -
                     .n1_sums(f, .n1_run(f, m, "middle"))))
      expect_lt(gap, 1e-9, label = sprintf("K=%d %s first vs middle gap %.3g", K, m, gap))
    }
  }
})

test_that("NA margin first, in the middle or last: every method returns finite weights summing to n", {
  f <- .n1_fixture(3)
  for (m in c("raking", "greenkhorn", "sinkhorn", "chebyshev", "newton_kl",
              "oris", "oris_soft", "greg", "logit")) {
    ref <- .n1_sums(f, .n1_run(f, m, "middle"))
    for (o in names(f$orders)) {
      w <- .n1_run(f, m, o)
      lab <- sprintf("%s %s", m, o)
      expect_true(all(is.finite(w)), label = paste(lab, "finite"))
      expect_equal(sum(w), f$n, tolerance = 1e-10, label = paste(lab, "sum(w)"))
      if (m %in% c("greg", "logit"))
        expect_lt(max(abs(.n1_sums(f, w) - ref)), 1e-9,
                  label = paste(lab, "category-sum gap to middle"))
    }
  }
})

test_that("oris with NA rows keeps its iterate when the T1.B renorm fires", {
  ## N1c: the T1.B renorm fires on 22 iterations; NA cells must move by the
  ## same K * lf_correction as every other cell.
  set.seed(42); n <- 20000; K <- 20
  v <- paste0("v", seq_len(K))
  d <- as.data.frame(setNames(lapply(v, function(x) sample(1:5, n, TRUE)), v))
  d$v1[sample(n, 2000)] <- NA
  d$v11[sample(n, 2000)] <- NA
  tg <- setNames(rep(list(c(`1` = .3, `2` = .175, `3` = .175, `4` = .175, `5` = .175)), K), v)
  ## GH #1 T4b: two properties instead of a stored float. The reported best is the metric of
  ## the returned weights, and a larger budget is never worse.
  prev <- Inf
  for (b in c(10L, 20L, 50L)) {
    r <- suppressWarnings(harvest(d, tg, method = "oris", min_weight = .2, max_weight = 3,
                                  max_iterations = b, attach_weights = FALSE))
    kl <- gh1_mkl_solver(as.numeric(r), as.data.frame(lapply(d, factor)), tg)
    expect_lte(abs(kl - attr(r, "result")$best_error), gh1_slack(n, K), label = paste("best_error at", b))
    expect_lte(kl, prev + gh1_slack(n, K), label = paste("marginal_kl at", b))
    prev <- kl
  }
})
