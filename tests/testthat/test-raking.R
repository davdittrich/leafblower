test_that("raking converges: 1 margin, 2 cats, no bounds", {
  set.seed(42)
  n   <- 100L
  df  <- data.frame(x = factor(sample(c("a","b"), n, replace=TRUE, prob=c(0.7,0.3))))
  tgt <- list(x = c(a=0.5, b=0.5))
  result <- leafblower::harvest(df, tgt, method = "raking", convergence = list(metric = "max_err", absolute = 1e-6))
  expect_true(attr(result, "algorithm") == "raking")
  diag <- diagnose_weights(result, tgt, result$weights)
  expect_true(all(abs(diag$error_weighted) < 1e-6))
})

test_that("raking respects max_weight=2 on tight bounds", {
  set.seed(7)
  n   <- 10000L
  df  <- data.frame(
    age = factor(sample(c("Y","M","O"), n, replace=TRUE, prob=c(0.40,0.33,0.27))),
    sex = factor(sample(c("M","F"), n, replace=TRUE, prob=c(0.55,0.45))),
    edu = factor(sample(c("HS","Col","Grad"), n, replace=TRUE, prob=c(0.4,0.4,0.2)))
  )
  tgt <- list(
    age = c(Y=0.33, M=0.34, O=0.33),
    sex = c(M=0.50, F=0.50),
    edu = c(HS=0.35, Col=0.45, Grad=0.20)
  )
  result <- leafblower::harvest(df, tgt, method = "raking", max_weight=2, convergence = list(metric = "max_err", absolute = 1e-6))
  expect_true(max(result$weights) <= 2.0 + 1e-10)
  diag <- diagnose_weights(result, tgt, result$weights)
  expect_true(all(abs(diag$error_weighted) < 1e-6))
})

test_that("raking respects min_weight=0.5", {
  set.seed(3)
  n   <- 10000L
  df  <- data.frame(
    x = factor(sample(c("a","b","c","d","e"), n, replace=TRUE))
  )
  tgt <- list(x = c(a=0.2, b=0.2, c=0.2, d=0.2, e=0.2))
  result <- leafblower::harvest(df, tgt, method = "raking", min_weight=0.5, max_weight=5, convergence = list(metric = "max_err", absolute = 1e-6))
  expect_true(min(result$weights) >= 0.5 - 1e-10)
  diag <- diagnose_weights(result, tgt, result$weights)
  expect_true(all(abs(diag$error_weighted) < 1e-6))
})

test_that("raking output weights have mean=1 and respect bounds", {
  set.seed(5L)
  n   <- 1000L
  df  <- data.frame(x = factor(sample(c("a", "b", "c"), n, replace = TRUE)))
  tgt <- list(x = c(a = 0.5, b = 0.3, c = 0.2))
  res <- leafblower::harvest(df, tgt, method = "raking",
                              max_weight = 2.0, min_weight = 0.2,
                              convergence = list(metric = "max_err", absolute = 1e-6),
                              attach_weights = FALSE)
  # mean=1 is guaranteed by both the old fixup loop and the new Dykstra projection;
  # this test guards against regressions in the P2 refactor.
  expect_equal(mean(res), 1.0, tolerance = 1e-10)
  expect_true(max(res) <= 2.0 + 1e-10)
  expect_true(min(res) >= 0.2 - 1e-10)
})

test_that("raking stops early on a stalled fit", {
  # Two correlated margins with conflicting targets force cells to the bounds: no solution exists.
  set.seed(99)
  n <- 1000
  x <- factor(sample(c("H", "L"), n, replace = TRUE, prob = c(0.7, 0.3)))
  y <- factor(sample(c("P", "Q"), n, replace = TRUE, prob = c(0.3, 0.7)))
  tgt <- list(x = c(H = 0.4, L = 0.6), y = c(P = 0.7, Q = 0.3))
  r <- attr(suppressWarnings(leafblower::harvest(data.frame(x = x, y = y), tgt, method = "raking",
                                                 max_weight = 1.5, min_weight = 0.5, max_iterations = 500,
                                                 convergence = list(metric = "max_err", absolute = 1e-6), attach_weights = FALSE)), "result")
  expect_identical(r$status, 5L)
  expect_lt(r$iterations, 100L)
})

test_that("raking with binding capacity constraints returns best achievable result (not INFEAS)", {
  # n=20, 2 obs in cat "a", 18 in cat "b".
  # Target: 90% in "a" → requires average weight 9 per obs in "a".
  # max_weight=1.5 caps this: cell mass for "a" is at most 1.5*2=3 << 18.
  # This is a binding capacity constraint, NOT structural infeasibility.
  # Correct behavior: return the best weights within the caps (STALL or BUDGET),
  # not INFEAS. INFEAS is reserved for lower-bound violations (min_weight sum > target).
  result <- suppressWarnings(
    leafblower::harvest(data.frame(x = factor(c(rep("a", 2L), rep("b", 18L)))),
            target = list(x = c(a=0.9, b=0.1)),
            method = "raking",
            min_weight = 0.5, max_weight = 1.5,
            max_iterations = 200L,
            convergence = list(metric = "max_err", absolute = 1e-4),
            attach_weights = FALSE)
  )
  s <- attr(result, "result")$status
  # Must NOT be INFEAS (2) — capacity capping is normal bounded calibration.
  expect_false(s == 2L, info = paste("raking returned INFEAS on a capacity-constrained (not infeasible) problem; status:", s))
  # Must be STALL (5) or BUDGET (4) — best achievable constrained result.
  expect_true(s %in% c(4L, 5L), info = paste("expected STALL(5) or BUDGET(4), got:", s))
})

test_that("B16: SQUAREM stall detection does not fire spuriously after fallback", {
  result <- leafblower::harvest(
    data.frame(x = rep(c("A","B"), 50), w=1),
    target = list(x = c(A=0.5, B=0.5)),
    method = "raking",
    convergence = list(rule="improvement", pct=1e-4),
    accelerate = TRUE,
    max_iterations = 200L
  )
  # A uniform problem with target=empirical proportion converges quickly.
  expect_lt(attr(result,"result")$iterations, 20L)
})

test_that("R8: accelerate=TRUE with greedy scheduler runs without error", {
  expect_no_error({
    result <- leafblower::harvest(
      data.frame(x = rep(c("A","B"), 25)),
      target = list(x = c(A=0.5, B=0.5)),
      method = "raking",
      convergence = list(rule="improvement", pct=1e-4),
      accelerate = TRUE,
      scheduler  = "greedy",
      max_iterations = 50L
    )
    expect_gt(attr(result,"result")$iterations, 0L)
  })
})

test_that("GH1-F123: accelerate takes TRUE, FALSE or NULL only", {
  d <- data.frame(x = rep(c("A", "B"), 25))
  for (a in list(1, "TRUE", c(TRUE, TRUE), NA))
    expect_error(harvest(d, list(x = c(A = .5, B = .5)), method = "raking", accelerate = a), "accelerate")
})

# GH1-F45: scale-and-trim sweeps with a guarded SQUAREM between them (mirror: test_raking_accelerate.py).
.f45 <- function(d, tg, ..., min_weight = 0, method = "raking") {
  warns <- character()
  z <- withCallingHandlers(
    harvest(d, tg, method = method, min_weight = min_weight, attach_weights = FALSE, ...),
    warning = function(c) { warns <<- c(warns, conditionMessage(c)); invokeRestart("muffleWarning") })
  c(attr(z, "result"), list(w = as.numeric(z), warns = warns))
}
.f45_g  <- gh1_gen_capped(2)
.f45_un <- list(a = setNames(c(.1, .1, .1, .1, .6), 0:4), b = setNames(c(.6, .1, .1, .1, .1), 0:4), c = .f45_g$tg$c)
.f45_R20 <- list(d = data.frame(a = factor(0:19 %% 5), b = factor(0:19 %/% 5)),
                 tg = list(a = setNames(c(.6, .1, .1, .1, .1), 0:4), b = setNames(rep(.25, 4), 0:3)))

test_that("GH1-F45: raking runs accelerated and stops on the margin KL by default", {
  expect_null(formals(harvest)$accelerate)
  def <- .f45(.f45_g$d, .f45_g$tg, max_weight = 2)
  on  <- .f45(.f45_g$d, .f45_g$tg, max_weight = 2, accelerate = TRUE)
  off <- .f45(.f45_g$d, .f45_g$tg, max_weight = 2, accelerate = FALSE)
  expect_identical(def$convergence_used$metric, "marginal_kl")
  expect_identical(c(def$status, on$status, off$status), c(0L, 0L, 0L))
  expect_identical(def$w, on$w)
  expect_identical(def$iterations, on$iterations)
  expect_lt(def$iterations, off$iterations / 2)
})

test_that("GH1-F45: accelerate = FALSE keeps the weights of classical raking", {
  z <- .f45(.f45_g$d, .f45_g$tg, max_weight = 2, accelerate = FALSE, convergence = .br_thr("marginal_kl"))
  expect_equal(mean(z$w * log(z$w)), .242713, tolerance = 1e-5)
})

test_that("GH1-F45: both forms fit better than before when the targets are out of reach", {
  expect_lt(.f45(.f45_g$d, .f45_un, max_weight = 2)$margin_kl, .5320)
  expect_lt(.f45(.f45_g$d, .f45_un, max_weight = 2, accelerate = FALSE)$margin_kl, .5306)
})

test_that("GH1-F45: an extrapolation that raises the margin KL does not count", {
  p <- withr::with_seed(301, {
    d <- as.data.frame(lapply(setNames(1:4, letters[1:4]),
                              function(k) factor(sample(5, 300, TRUE, prob = rexp(5) + .05), levels = 1:5)))
    list(d = d, tg = lapply(d, function(v) setNames(prop.table(rexp(5) + .05), 1:5))) })
  expect_lt(.f45(p$d, p$tg, max_weight = 5)$margin_kl, .85)  # 1.08 before, 1.01 when every jump counts
})

test_that("GH1-F45: the scheduler also orders the accelerated sweeps", {
  it <- function(s) .f45(.f45_g$d, .f45_un, max_weight = 2, accelerate = TRUE, scheduler = s)$iterations
  expect_false(it("greedy") == it("round_robin"))
})

test_that("GH1-F45: sor is gone", {
  expect_false("sor" %in% names(formals(harvest)))
  expect_match(.f45(.f45_g$d, .f45_g$tg, max_weight = 2, sor = list(omega = 1.3))$warns, "ignored: sor", all = FALSE)
})

test_that("GH1-F45: a run without a solution ends when its fit is flat", {
  r <- .f45_R20
  for (a in list(NULL, FALSE)) {
    z <- .f45(r$d, r$tg, max_weight = 1.5, accelerate = a, max_iterations = 50)
    expect_identical(c(z$status, z$iterations), c(5L, 10L))
  }
  z <- .f45(.f45_g$d, .f45_un, max_weight = 2, convergence = list(absolute = 1e-8, metric = "marginal_kl"))
  expect_identical(z$status, 5L)
  expect_lt(z$iterations, 50)
  z <- .f45(r$d, r$tg, max_weight = 1.5, accelerate = FALSE, convergence = list(metric = "max_err", pct = .01))
  expect_identical(z$status, 5L)
  expect_match(z$warns, "stopped without progress", all = FALSE)
  expect_no_match(z$warns, "PCT convergence stall")
})

test_that("GH1-F116: auto gives the weights of oris where raking stops at a worse fit", {
  p <- withr::with_seed(41005, {
    d <- as.data.frame(lapply(c(a = 18, b = 19, c = 20), function(m) factor(sample(m, 200, TRUE), levels = 1:m)))
    list(d = d, tg = lapply(d, function(x) { t <- rexp(nlevels(x)) + .1; setNames(t / sum(t), levels(x)) })) })
  a <- .f45(p$d, p$tg, max_weight = 2, method = "auto")
  expect_identical(c(a$algorithm_used, a$status), c("oris", "6"))
  expect_identical(a$w, .f45(p$d, p$tg, max_weight = 2, method = "oris")$w)
  expect_lt(gh1_mkl_solver(a$w, p$d, p$tg), .9 * gh1_mkl_solver(.f45(p$d, p$tg, max_weight = 2)$w, p$d, p$tg))
})

# The step by its definition: clamp(g v, lo, hi) with total S, g by bisection. With prior, entries
# without a mass take what the others cannot hold.
.f45_fill <- function(v, lo, hi, S, prior = NULL) {
  top <- ifelse(v > 0, hi, lo)
  if (S <= sum(lo)) return(lo)
  if (S >= sum(top)) {
    z <- v == 0
    if (!is.null(prior) && any(z)) top[z] <- .f45_fill(prior[z], lo[z], hi[z], S - sum(top[!z]))
    return(top)
  }
  at <- function(g) pmin(pmax(g * v, lo), hi)
  a <- 0; b <- 1
  while (sum(at(b)) < S) b <- 2 * b
  for (i in 1:200) { m <- (a + b) / 2; if (sum(at(m)) < S) a <- m else b <- m }
  at(b)
}
.f45_sweep <- function(d, tg, lo, hi) {
  n <- nrow(d); x <- rep(1, n)
  for (v in names(tg)) {
    g <- as.character(d[[v]]); t <- tg[[v]]; na <- is.na(g)
    if (!any(na)) S <- t * n else {
      m <- tapply(x[!na], g[!na], sum)[names(t)]; k <- t > 0
      split <- function(u) c(t * n * plogis(u), n * plogis(-u))
      slope <- function(u) {  # the sum of t log(factor), less that of the missing rows
        S <- split(u); f <- function(i, S) { y <- .f45_fill(x[i], rep(lo, sum(i)), rep(hi, sum(i)), S)
          r <- y / x[i]; free <- y > lo & y < hi; if (any(free)) r[free][1] else if (S <= lo * sum(i)) min(r) else max(r) }
        sum(t[k] * log(sapply(names(t)[k], function(j) f(!na & g == j, S[[j]])))) - log(f(na, S[[length(S)]])) }
      s <- m[k] / t[k]; u <- sum(t[k] * log(s)) - log(sum(x[na]))
      l <- lo * c(table(g)[names(t)], sum(na)); h <- hi * c(table(g)[names(t)], sum(na))
      rng <- c(max(n - h[length(h)], l[-length(l)][k] / t[k]), min(n - l[length(l)], h[-length(h)][k] / t[k]))
      share <- any(l[-length(l)][!k] > 0) || (rng[1] > rng[2] && any(!k))
      if (rng[1] <= rng[2] && !share) {
        q <- qlogis(rng / n); u <- min(max(u, q[1]), q[2])
        if (abs(slope(u)) > 1e-12) for (i in 1:200) { u <- mean(q); if (slope(u) > 0) q[2] <- u else q[1] <- u }
      }
      S <- split(u)
      if (share) S <- .f45_fill(S, l, h, n, c(m, sum(x[na])))
    }
    for (j in names(t)) { i <- !na & g == j; x[i] <- .f45_fill(x[i], rep(lo, sum(i)), rep(hi, sum(i)), S[[j]]) }
    if (any(na)) x[na] <- .f45_fill(x[na], rep(lo, sum(na)), rep(hi, sum(na)), S[[length(S)]])
  }
  .f45_fill(x, rep(lo, n), rep(hi, n), n)
}

test_that("GH1-F45: one sweep is the scale-and-trim step of its definition", {
  p <- withr::with_seed(5, list(
    d  = data.frame(a = sample(c("u", "v", "w"), 60, TRUE), b = sample(c("p", "q"), 60, TRUE)),
    na = sample(60, 15)))
  dn <- p$d; dn$a[p$na] <- NA
  tg <- list(a = c(u = .5, v = .3, w = .2), b = c(p = .7, q = .3))
  z0 <- list(a = c(u = 0, v = .7, w = .3), b = tg$b)
  cases <- list(plain = list(p$d, tg, 0, 1.3), floor = list(p$d, tg, .4, 2), missing = list(dn, tg, 0, 3),
                missing_cap = list(dn, tg, .3, 1.4), zero_floor = list(dn, z0, .3, 2), zero_tight = list(dn, z0, .3, 1.2),
                zero_open = list(dn, z0, 0, 1.2))
  for (nm in names(cases)) for (mode in c("cell", "unit")) {
    q <- cases[[nm]]
    z <- .f45(q[[1]], q[[2]], min_weight = q[[3]], max_weight = q[[4]], max_iterations = 1, bounds_mode = mode)
    expect_identical(z$best_iter, 1L, label = nm)
    expect_equal(z$w, .f45_sweep(q[[1]], q[[2]], q[[3]], q[[4]]), tolerance = 1e-10, label = paste(nm, mode))
    expect_equal(sum(z$w), 60, tolerance = 1e-12, label = nm)
    expect_lte(max(z$w), q[[4]] * (1 + 1e-12), label = nm)
  }
})

test_that("GH1-F45: a sweep keeps the total when only a category with target 0 has room", {
  d  <- data.frame(g = c("A", "A", "B", "B", NA, NA), h = c("x", "y"))
  tg <- list(g = c(A = 0, B = 1), h = c(x = .7, y = .3))
  # g: B and the missing rows at 1.2, A takes the other 1.2. h: scale to 4.2 and 1.8. Then to total 6.
  for (lo in c(0, .2)) expect_equal(.f45(d, tg, min_weight = lo, max_weight = 1.2, max_iterations = 1)$w,
                                    c(1.2, .48, 1.2, .96, 1.2, .96), tolerance = 1e-12, label = paste("min", lo))
})

test_that("GH1-F45: a run out of reach goes on while its margin KL falls", {
  # The minimum weight keeps the targets of 0 out of reach. The KL rises until sweep 10 and then falls from 1.7e-3 to 4e-9.
  N <- c(15, 5, 21, 3, 1, 1, 9, 3, 6, 0, 0, 1, 2, 1, 6, 29, 1, 28, 5, 4, 4, 0, 0, 0, 2, 0, 1, 0, 0, 1,
         3, 2, 4, 6, 3, 5, 28, 2, 22, 2, 0, 3, 4, 0, 3, 1, 0, 0, 4, 2, 2, 24, 5, 26)
  g <- expand.grid(a = c("1", "2", NA), b = c(1:5, NA), c = c("1", "2", NA), stringsAsFactors = FALSE)
  tg <- list(a = c("1" = 0, "2" = 1), b = c("1" = .65, "2" = .11, "3" = 0, "4" = .01, "5" = .23), c = c("1" = 0, "2" = 1))
  for (a in c(TRUE, FALSE))
    expect_lt(.f45(g[rep(seq_along(N), N), ], tg, min_weight = 1e-9, max_weight = 5, max_iterations = 3000, accelerate = a)$margin_kl, 1e-8)
})

test_that("GH1-F45: a cycle with a factor that is not finite makes no jump", {
  # Category 0 of a starts at 1e-310: its first factor overflows. The first cycle is then sweeps 2 and 3.
  run <- function(w, a) .f45(.f45_g$d, .f45_g$tg, max_weight = 2, design_weights = w, max_iterations = 3, accelerate = a)$w
  tiny <- ifelse(.f45_g$d$a == "0", 1e-310, 1)
  expect_identical(run(tiny, TRUE), run(tiny, FALSE))
  expect_false(identical(run(NULL, TRUE), run(NULL, FALSE)))  # control: here sweep 3 follows a jump
})

test_that("GH1-F45: a jump leaves mass in every cell that has some", {
  d <- data.frame(a = c("2", "3", "3", "3", "2", "2", "2", "2", "3", "2", "1", "3"),
                  b = c("2", "2", "2", "2", "2", "2", "1", "2", "2", "1", "1", "1"))
  w <- 10^-c(0, 5.5, 128.4, 0, 252.4, 1.2, 228, 160, 302.8, 46.3, 19.2, 167.5)
  z <- .f45(d, list(a = c("1" = .01, "2" = .71, "3" = .28), b = c("1" = .59, "2" = .41)), design_weights = w, max_weight = 8)
  expect_identical(z$status, 0L)
})

test_that("GH1-F45: after a rejected jump greedy orders the margins by the errors before it", {
  d  <- expand.grid(a = c("1", "2", "3"), b = c("1", "2", "3"))[rep(1:9, c(5, 3, 2, 8, 9, 5, 2, 2, 4)), ]
  tg <- list(a = c("1" = .08, "2" = .03, "3" = .89), b = c("1" = .71, "2" = .17, "3" = .12))
  run <- function(B, a) .f45(d, tg, max_weight = 1.8, max_iterations = B, scheduler = "greedy", accelerate = a)$w
  expect_identical(run(3, TRUE), run(2, TRUE))  # sweep 3 is rejected
  expect_identical(run(4, TRUE), run(3, FALSE))
})

test_that("GH1-F45: a jump does not undo the growth of a cell with a tiny mass", {
  # Rows 2 and 10 need weights of .8 and 5.6. The margin KL alone accepts jumps that shrink them again:
  # such a run spends its 500 sweeps, plain sweeps need 410.
  d <- data.frame(a = c(4, 2, 2, 5, 5, 2, 5, 3, 1, 2, 5, 6), b = c(5, 2, 3, 3, 1, 2, 4, 3, 6, 5, 6, 4),
                  c = c(2, 3, 1, 1, 1, 1, 2, 3, 1, 1, 1, 3))
  y <- c(.2, .8, 1, .5, .2, .6, .5, .4, .7, 5.6, .6, .7)
  z <- .f45(d, lapply(d, function(v) tapply(y, v, sum) / sum(y)), max_weight = 20,
            design_weights = c(.9, 1e-37, 1, 1, 1, 1, 2, 1, 1, 1e-187, .8, .8))
  expect_identical(z$status, 0L)
})

test_that("GH1-F45: a shorter jump replaces one that could move away from the solutions", {
  # Without shorter jumps this run spends its 500 sweeps, as plain sweeps do.
  d <- data.frame(a = c(1, 4, 1, 3, 2, 6, 5, 5, 1, 2, 5, 5), b = c(3, 3, 3, 3, 5, 5, 4, 6, 1, 4, 5, 1))
  z <- .f45(d, list(a = c("1" = .32, "2" = .28, "3" = .04, "4" = .01, "5" = .29, "6" = .06),
                    b = c("1" = .16, "3" = .31, "4" = .39, "5" = .11, "6" = .03)), max_weight = 3,
            design_weights = c(.8, 3, .6, 1, .7, .9, .9, 2, 2, 1e-89, .9, 1e-157))
  expect_identical(z$status, 0L)
})
