test_that("method='rake' emits deprecation warning routing to raking", {
  set.seed(1)
  df  <- data.frame(x = factor(sample(c("a","b"), 200, replace=TRUE)))
  tgt <- list(x = c(a=0.5, b=0.5))
  expect_warning(leafblower::harvest(df, tgt, method="rake", convergence = list(metric = "max_err", absolute = 1e-6)), regexp = "IPF.*using raking")
})

test_that("method='nr' emits deprecation warning routing to newton_kl", {
  set.seed(1)
  df  <- data.frame(x = factor(sample(c("a","b"), 200, replace=TRUE)))
  tgt <- list(x = c(a=0.5, b=0.5))
  expect_warning(leafblower::harvest(df, tgt, method="nr", convergence = list(metric = "max_err", absolute = 1e-6)), regexp = "Newton-Raphson.*newton_kl")
})

test_that("default routing selects ORIS for large complexity", {
  set.seed(1)
  n   <- 200000L
  df  <- data.frame(x = factor(sample(c("a","b","c"), n, replace=TRUE)))
  tgt <- list(x = c(a=0.33, b=0.34, c=0.33))
  # oris is the default; no method arg needed
  result <- harvest(df, tgt, convergence = list(metric = "max_err", absolute = 1e-6))
  expect_identical(attr(result, "algorithm"), "oris")
  # Without a cap and with an explicit metric too.
  result <- harvest(df, tgt, max_weight = Inf, min_weight = 0,
                    convergence = list(metric = "max_err", absolute = 1e-3))
  expect_identical(attr(result, "algorithm"), "oris")
})

test_that("convergence$absolute is forwarded to solver", {
  set.seed(42)
  n <- 10000L
  df <- data.frame(
    age = factor(sample(c("Y","M","O"), n, replace=TRUE,
                        prob=c(0.60, 0.30, 0.10))),
    sex = factor(sample(c("M","F"),     n, replace=TRUE,
                        prob=c(0.70, 0.30)))
  )
  tgt <- list(
    age = c(Y=0.33, M=0.40, O=0.27),
    sex = c(M=0.49, F=0.51)
  )
  # 2 iterations with default tol (1e-6): competing margins cannot converge -> warning
  # BUDGET(4) is emitted when iterations exhaust but metric improved at some point.
  expect_warning(
    harvest(df, tgt, method="oris", max_iterations=2, convergence = list(metric = "max_err", absolute = 1e-6)),
    regexp="budget exhausted"
  )
  # 2 iterations with loose tol (0.3): error after 2 iters < 0.3 -> no warning
  # Before fix: tol_abs ignored, tol=1e-6 used, warning fires -> test fails
  # After fix:  tol_abs=0.3 forwarded, error < 0.3 accepted -> no warning
  expect_no_warning(
    harvest(df, tgt, method="oris", max_iterations=2,
            convergence=list(metric = "max_err", absolute=0.3))
  )
})

test_that("start_weights: all-zero vector is rejected", {
  df  <- data.frame(x = factor(c("a","b","a")))
  tgt <- list(x = c(a=0.5, b=0.5))
  expect_error(
    harvest(df, tgt, start_weights = c(0, 0, 0), convergence = list(metric = "max_err", absolute = 1e-6)),
    regexp = "total weight is zero or negative"
  )
})

test_that("parse_target stops on unnamed 3-column data frame", {
  tgt_df <- data.frame(v = c("x","x"), l = c("a","b"), p = c(0.5, 0.5))
  df     <- data.frame(x = factor(c("a","b")))
  expect_error(
    harvest(df, tgt_df, convergence = list(metric = "max_err", absolute = 1e-6)),
    regexp = "no 'variable'/'level'/'proportion' names"
  )
})

test_that("infeasible problem (empty cell with positive target) stops with infeasible error", {
  # All 3 observations are in group "a"; no observation is in group "b".
  # Target for "b" = 0.4 > 0 → empty cell with positive target → infeasible.
  df  <- data.frame(x = factor(c("a", "a", "a"), levels = c("a", "b")))
  tgt <- list(x = c(a = 0.6, b = 0.4))
  expect_error(
    harvest(df, tgt, method = "oris", convergence = list(metric = "max_err", absolute = 1e-6)),
    regexp = "infeasible problem"
  )
})

test_that("K > 64 rejected with informative error", {
  # 65 margin columns — should fail validation
  n <- 100
  data <- as.data.frame(matrix("0", nrow = n, ncol = 65))
  names(data) <- paste0("v", 1:65)
  for (i in seq_len(65)) data[[i]] <- factor(data[[i]])
  # Targets: each column has 1 category, target = 1
  tgt <- lapply(seq_len(65), function(k) setNames(1.0, "0"))
  names(tgt) <- names(data)
  expect_error(harvest(data, tgt, method = "oris", convergence = list(metric = "max_err", absolute = 1e-6)),
               regexp = "K.*64|too many margin", ignore.case = TRUE)
})

test_that("a margin without a target is rejected", {
  n <- 100
  data <- data.frame(a = sample(c("x", "y"), n, replace = TRUE))
  tgt <- list(a = setNames(numeric(0), character(0)))
  expect_error(harvest(data, tgt, method = "oris", convergence = list(metric = "max_err", absolute = 1e-6)),
               regexp = "value without a target")
})

test_that("zero-sum input weights rejected", {
  n <- 100
  data <- data.frame(a = sample(c("x", "y"), n, replace = TRUE))
  tgt <- list(a = c(x = 0.5, y = 0.5))
  sw <- rep(0.0, n)
  expect_error(harvest(data, tgt, method = "oris", start_weights = sw,
                       convergence = list(metric = "max_err", absolute = 1e-6)),
               regexp = "total weight is zero or negative")
})

test_that("B3: target sum 1.0 + 5e-7 accepted after tolerance unification", {
  set.seed(1)
  n  <- 500L
  df <- data.frame(x = factor(sample(c("a", "b"), n, replace = TRUE)))
  tgt <- list(x = c(a = 0.5 + 5e-7, b = 0.5))  # sum = 1.0000005
  expect_no_error(
    harvest(df, tgt, method = "raking", convergence = list(metric = "max_err", absolute = 1e-4))
  )
})
test_that("B3: target sum 1.0 + 2e-6 still rejected", {
  set.seed(1)
  n  <- 500L
  df <- data.frame(x = factor(sample(c("a", "b"), n, replace = TRUE)))
  tgt <- list(x = c(a = 0.5 + 2e-6, b = 0.5))  # sum = 1.000002
  expect_error(
    harvest(df, tgt, method = "raking", convergence = list(metric = "max_err", absolute = 1e-4)),
    regexp = "does not sum to 1"
  )
})

test_that("B13: NA-only category with positive target returns INFEAS error", {
  n  <- 100L
  df <- data.frame(
    x = factor(c(rep(NA, 50L), rep("b", 50L)), levels = c("a", "b")),
    y = factor(sample(c("p", "q"), n, replace = TRUE))
  )
  tgt <- list(
    x = c(a = 0.3, b = 0.7),
    y = c(p = 0.5, q = 0.5)
  )
  expect_error(
    harvest(df, tgt, method = "raking", convergence = list(metric = "max_err", absolute = 1e-4)),
    regexp = "infeasible|INFEAS",
    ignore.case = TRUE
  )
})
test_that("B13: partial NA (some obs assigned) does not trigger INFEAS", {
  n  <- 100L
  df <- data.frame(
    x = factor(c(rep("a", 10L), rep(NA, 40L), rep("b", 50L)), levels = c("a", "b"))
  )
  tgt <- list(x = c(a = 0.3, b = 0.7))
  expect_no_error(
    harvest(df, tgt, method = "raking", convergence = list(metric = "max_err", absolute = 1e-3))
  )
})

test_that("R4: AUTO on 9 margins with 2 categories returns oris", {
  set.seed(42)
  n <- 10000L
  cats <- paste0("m", 1:9)
  df_list <- lapply(cats, function(nm) factor(sample(c("a","b"), n, replace=TRUE)))
  names(df_list) <- cats
  df  <- as.data.frame(df_list)
  tgt <- setNames(lapply(cats, function(nm) c(a=0.5, b=0.5)), cats)
  result <- harvest(df, tgt, method="auto", convergence=list(metric = "max_err", absolute=1e-3))
  alg <- attr(result, "algorithm")
  expect_true(grepl("oris", alg, ignore.case=TRUE),
    info = paste("Expected oris but got", alg))
})

test_that("a target with NA stops with the name of its variable", {
  d <- data.frame(a = c("x", "y"))
  for (t in list(c(x = NA, y = 1), c(x = NaN, y = 1)))
    expect_error(harvest(d, list(a = t)), "target of variable 'a' must have numbers of 0 or more")
})

test_that("a tolerance that is negative or not finite is an error", {
  d <- data.frame(a = c("x", "y"))
  for (bad in c(-1, NA, NaN, Inf))
    for (cv in list(list(absolute = bad), list(improvement = bad), list(tol = bad, rule = "threshold"), list(tol = bad)))
      expect_error(suppressWarnings(harvest(d, list(a = c(x = .5, y = .5)), convergence = cv)),
                   "convergence tolerances must be finite and >= 0")
})

test_that("an infeasible problem stops with a condition of its own class", {
  d <- data.frame(a = c("x", "y"))
  expect_error(suppressWarnings(harvest(d, list(a = c(x = .5, y = .4, z = .1)))), "variable 'a', level 'z' has the target 0.1, but no rows",
               class = "leafblower_infeasible")
  e <- tryCatch(suppressWarnings(harvest(d, list(a = c(x = .5, y = .5)), max_weight = -1)), error = identity)
  expect_false(inherits(e, "leafblower_infeasible"))
})

test_that("a run that meets its absolute tolerance gives no warning about its error", {
  d <- data.frame(a = rep(c("x", "y"), c(80, 40)))
  expect_no_warning(r <- harvest(d, list(a = c(x = .4, y = .6)), max_weight = 1.2, attach_weights = FALSE,
    convergence = list(metric = "max_err", improvement = .001, absolute = .3, stop_when = "any")))
  expect_identical(attr(r, "result")$status, 0L)
  expect_gt(attr(r, "result")$max_error, .1)
})

test_that("a ridge_lambda that is negative or not finite is an error", {
  d <- data.frame(a = c("x", "y"))
  for (bad in c(-1, NA, NaN, Inf))
    expect_error(suppressWarnings(harvest(d, list(a = c(x = .5, y = .5)), method = "newton_kl", ridge_lambda = bad)),
                 "ridge_lambda must be finite and >= 0")
})
