library(leafblower)

# CXX.1 (leafblower-5fm8.1): r_bridge length checks vs K.
# K is derived from LENGTH(group_ids). A direct .Call with cat_counts /
# targets shorter than K (or a target vector shorter than its cat_count)
# previously OOB-read. The bridge must now raise a graceful R error.

test_that("CXX.1: baseline .Call payload calibrates without error (sanity)", {
  expect_no_error(.rk_call())
})

test_that("CXX.1: a length that does not fit K errors gracefully (no OOB)", {
  expect_error(.rk_call(cat_counts = rep(3L, 2)), "cat_counts length")
  third <- rep(1 / 3, 3)
  expect_error(.rk_call(targets = list(third, third)), "targets must be a list")
  expect_error(.rk_call(targets = list(third, c(.5, .5), third)), "length != cat_counts")
})

# eb79.4: TYPEOF guards on group_ids/method/start_weights. Pre-fix, a wrong
# TYPEOF here (e.g. LENGTH()/VECTOR_ELT() on a non-VECSXP, or REAL() on an
# INTSXP) can segfault the R process rather than raise a graceful error, so
# the check runs in a subprocess.
test_that("CXX.1: an argument of the wrong type errors gracefully (no crash)", {
  expect_error(.rk_call_isolated(group_ids = rep(0L, 12)), "group_ids must be a list")
  expect_error(.rk_call_isolated(method = 1L), "method must be a length-1 character string")
  expect_error(.rk_call_isolated(start_weights = rep(1L, 12)), "start_weights must be numeric")
})

test_that("a margin without categories is rejected by the core", {
  expect_error(.rk_call(group_ids = list(rep(-1L, 12)), cat_counts = 0L, targets = list(numeric(0))),
               "cat_counts[k] must be > 0", fixed = TRUE)
})

# CR-D10 (j7x8.10): direct .Call bypasses R's match.arg(). An unrecognized
# method string previously validated as RAKING but executed ORIS (silent
# contract mismatch). The bridge must now reject it, naming the bad string.
test_that("CR-D10: unrecognized method string errors gracefully naming it", {
  expect_error(.rk_call(method = "grg"), "unrecognized algorithm.*grg")
})

test_that("CR-D10: recognized method strings still calibrate (regression)", {
  for (m in c("auto", "oris", "raking", "sinkhorn", "greg",
              "greenkhorn", "logit", "newton_kl", "chebyshev"))
    expect_no_error(.rk_call(method = m))
})

# CR-D9 (j7x8.9): bad scalar args (wrong type / length) now route through the
# deferred-throw path (scalar_real/scalar_int set pre_error, the single throw ->
# catch -> Rf_error site fires AFTER the RAII scope unwinds) instead of calling
# Rf_error directly mid-parse (which longjmp-leaked live std::vectors). Verify
# the graceful error still fires and names the offending parameter.
test_that("CR-D9: bad scalar arg errors gracefully via deferred throw", {
  expect_error(.rk_call(min_weight = "x"), "min_weight.*must be a length-1 numeric")
  expect_error(.rk_call(max_weight = c(1, 2)), "max_weight.*must be a length-1 numeric")
  expect_error(.rk_call(verbose = 50), "verbose.*must be a length-1 integer")
})
