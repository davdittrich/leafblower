# GH1-F108: what a run does with its tolerance: when a history rule has fired, when no weights can meet it, and
# which value the result names.
.f108_run <- function(d, tg, method, conv, cap, budget = 500L)
  attr(suppressWarnings(harvest(d, tg, method = method, max_weight = cap, min_weight = 0, max_iterations = budget,
                                convergence = conv, attach_weights = FALSE)), "result")
# A solvable problem with a slow mode: after 60 sweeps the max error falls by about 1% per 10 sweeps, near 1e-13.
.f108_slow <- function() withr::with_seed(3, {
  n <- 60L
  d <- data.frame(a = factor(sample(letters[1:2], n, TRUE)), b = factor(sample(letters[1:5], n, TRUE)),
                  c = factor(sample(letters[1:5], n, TRUE)))
  d$b[sample(n, 15)] <- NA
  w <- exp(rnorm(2)[d$a] + rnorm(5)[d$c])
  for (i in 1:300) w <- pmin(w * n / sum(w), 1.6)
  list(d = d, tg = lapply(d, function(x) { t <- c(tapply(w, x, sum)); t / sum(t) }))
})
# No weights within the cap reach a = y: its 2 rows hold at most .3 of the total.
.f108_far <- function() list(d = data.frame(a = factor(rep(c("x", "y"), c(18, 2))), b = factor(rep(c("p", "q"), 10))),
                             tg = list(a = c(x = .2, y = .8), b = c(p = .5, q = .5)))

test_that("a history rule fires on an exact fit for every metric", {
  f <- .f108_slow()
  for (metric in c("max_err", "mean_err", "grake_norm", "l1_weight", "chi2"))
    for (rule in c("improvement", "plateau")) {
      r <- .f108_run(f$d, f$tg, "oris", list(metric = metric, rule = rule), 1.6)
      expect_identical(r$status, 0L, label = paste(metric, rule))
      expect_lt(r$max_error, 1e-6, label = paste(metric, rule, "max error"))
    }
})

test_that("a tolerance below the floor of the history rules still counts", {
  f <- .f108_slow()
  for (both in c("all", "any")) {
    r <- .f108_run(f$d, f$tg, "oris", list(metric = "max_err", rule = "improvement", tol = 1e-3, absolute = 1e-12,
                                           stop_when = both), 1.6)
    expect_identical(r$status, 0L, label = both)
    expect_lt(r$max_error, 1e-12, label = both)
  }
})

test_that("a tolerance below 1e-15 is met, and a missed one still ends the run", {
  f <- .f108_slow()
  for (both in c("all", "any")) for (rule in c("improvement", "plateau")) {
    run <- function(metric, absolute, budget) .f108_run(f$d, f$tg, "oris", list(metric = metric, rule = rule,
      tol = 1e-3, absolute = absolute, stop_when = both), 1.6, budget)
    lab <- paste(both, rule)
    expect_identical(run("kl", 1e-20, 2000L)$status, 0L, label = lab)
    if (both == "any") expect_identical(run("max_err", 1e-18, 5000L)$status, 6L, label = lab)  # below the last bit
  }
})

test_that("a tolerance alone ends the run when no weights can meet it", {
  f <- .f108_far()
  for (m in c("oris", "sinkhorn"))
    for (metric in c("max_err", "mean_err", "kl", "chi2", "grake_norm")) {
      r <- .f108_run(f$d, f$tg, m, list(metric = metric, absolute = 1e-6), 3)
      expect_identical(r$status, if (m == "oris") 6L else 5L, label = paste(m, metric))
      expect_lt(r$iterations, 100L, label = paste(m, metric, "iterations"))
    }
})

test_that("a tolerance that weights can meet is met, although the exact targets are out of reach", {
  # The fit is flat and the exact targets are proven out of reach before the tolerance is met.
  d <- withr::with_seed(127, {
    n <- 40L
    d <- data.frame(a = factor(sample(letters[1:3], n, TRUE)), b = factor(sample(letters[1:3], n, TRUE)),
                    c = factor(sample(letters[1:2], n, TRUE)))
    list(d = d, tg = lapply(d, function(x) { t <- rexp(nlevels(x)) + .05; setNames(t / sum(t), levels(x)) }))
  })
  # .14615 is the smallest max error of 2,000 sweeps, .14825 the one at the exact proof (sweep 30).
  expect_identical(.f108_run(d$d, d$tg, "oris", list(metric = "max_err", absolute = .1476), 2, 2000L)$status, 0L)
})

test_that("the proof counts the weight that a tolerance allows in a category with target 0", {
  # Weights with a quarter of the total in x have the smallest max error, .25. The sweeps keep x empty (.5).
  d <- data.frame(a = factor(rep(c("x", "y"), each = 10)), b = factor(rep(c("p", "q"), each = 10)))
  tg <- list(a = c(x = 0, y = 1), b = c(p = .5, q = .5))
  st <- function(m, tol) .f108_run(d, tg, m, list(metric = "max_err", absolute = tol), 3)$status
  for (m in c("oris", "sinkhorn")) {
    expect_identical(st(m, .24), if (m == "oris") 6L else 5L, label = m)
    expect_identical(st(m, .26), 4L, label = m)  # no proof: the budget ends the run
  }
})

test_that("the proof counts the bins that chi2 leaves out", {
  # chi2 has no term for a category with an expected weight of 1e-10 or less. The weights below meet every chi2
  # tolerance, although x and y miss their targets.
  d <- data.frame(a = factor(rep(c("x", "y", "z"), c(1, 1, 18))))
  t <- c(x = 2.5e-12, y = 4.5e-12, z = 1 - 7e-12)
  w <- c(7e-11, 7e-11, rep((20 - 1.4e-10) / 18, 18))
  expect_lt((sum(w[3:20]) - 20 * t[["z"]])^2 / 20, 1e-28)
  for (m in c("oris", "sinkhorn"))
    expect_identical(attr(suppressWarnings(harvest(d, list(a = t), method = m, min_weight = 7e-11, max_weight = 3,
      convergence = list(metric = "chi2", absolute = 1e-28), attach_weights = FALSE)), "result")$status, 4L, label = m)
})

test_that("a run with two tolerances reports the one that ended it or that it misses", {
  f <- .f108_far(); near <- list(a = c(x = .8, y = .2), b = c(p = .5, q = .5))
  for (m in c("oris", "raking", "sinkhorn", "greenkhorn")) {
    tol <- function(tg, rule, both, rel, abs, budget = 500L)
      .f108_run(f$d, tg, m, list(metric = "max_err", rule = rule, improvement = rel, absolute = abs, stop_when = both),
                3, budget)$convergence_used$tol
    # two thresholds: "all" needs the smaller one, "any" the larger one
    for (tg in list(f$tg, near)) for (x in list(c(.1, .001), c(.001, .1))) {
      expect_identical(tol(tg, "threshold", "all", x[1], x[2]), .001, label = paste(m, "all"))
      expect_identical(tol(tg, "threshold", "any", x[1], x[2]), .1, label = paste(m, "any"))
    }
    # a history rule and a threshold: max error .5 at best on f, 0 on near
    expect_identical(tol(f$tg, "improvement", "all", .01, .1), .1, label = paste(m, "all, threshold missed"))
    expect_identical(tol(near, "improvement", "all", .01, .1), .1, label = paste(m, "all, both met"))
    expect_identical(tol(f$tg, "improvement", "all", .01, .9, 1L), .01, label = paste(m, "all, rule missed"))
    expect_identical(tol(f$tg, "improvement", "any", .01, .1), .01, label = paste(m, "any, rule fired"))
    expect_identical(tol(near, "improvement", "any", .01, .1), .1, label = paste(m, "any, threshold met"))
  }
})

test_that("every method reports the tolerance and the rule of the run, met or not", {
  far <- .f108_far(); near <- list(d = far$d, tg = list(a = c(x = .8, y = .2), b = c(p = .5, q = .5)))
  sweeps <- c("oris", "raking", "sinkhorn", "greenkhorn"); direct <- c("newton_kl", "logit", "greg", "chebyshev")
  for (m in c(sweeps, direct)) for (f in list(far, near)) {
    used <- function(conv) .f108_run(f$d, f$tg, m, conv, 3)$convergence_used[c("rule", "tol")]
    lab <- paste(m, if (identical(f, far)) "missed" else "met")
    expect_identical(used(list(metric = "max_err", absolute = 1e-8)), list(rule = "threshold", tol = 1e-8), label = lab)
    # no tolerance: the fallback 1e-6
    expect_identical(used(list(metric = "max_err", rule = "threshold", tol = 0)), list(rule = "threshold", tol = 1e-6), label = lab)
    # The direct methods test the absolute tolerance only.
    expect_identical(used(list(metric = "max_err")),
                     if (m %in% sweeps) list(rule = "improvement", tol = 1e-3) else list(rule = "threshold", tol = 1e-6),
                     label = paste(lab, "default rule"))
  }
})

test_that("status 0 when the returned weights meet the tolerance, whatever the last iterate did (GH1-F119)", {
  # raking: one category cannot reach its exact target. sinkhorn: only an earlier sweep meets the tolerance.
  for (m in c("raking", "sinkhorn", "greenkhorn", "oris")) for (s in c(10, 12, 13)) {
    set.seed(s)
    K <- sample(2:4, 1); J <- sample(2:5, 1)
    d <- as.data.frame(lapply(setNames(1:K, paste0("v", 1:K)),
                              function(k) sample(letters[1:J], 300, TRUE, prob = rexp(J) + .05)))
    tg <- lapply(d, function(x) { p <- rexp(J) + .1; setNames(p / sum(p), letters[1:J]) })
    run <- function(tol) attr(suppressWarnings(harvest(d, tg, method = m, max_weight = 2, attach_weights = FALSE,
      convergence = list(metric = "mean_err", absolute = tol))), "result")
    best <- run(1e-9)$mean_error
    r <- run(1.02 * best)
    expect_lt(r$mean_error, 1.02 * best)
    expect_identical(r$status, 0L, label = paste(m, s))
  }
})
