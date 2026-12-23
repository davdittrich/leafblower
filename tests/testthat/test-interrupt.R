# A run can be stopped: BestExit::score polls the bridge at most every .1 s (rk_params_t$poll_fn).
.slow <- function(method, budget, ...) {
  # The targets need a share of 1e-6 in two cells of design share 1e-8: each sweep gains about 1e-6 of the way.
  d <- expand.grid(a = c("x", "y"), b = c("s", "t"), z = paste0("z", 1:20), stringsAsFactors = FALSE)
  harvest(d, list(a = c(x = .5, y = .5), b = c(s = .5 + 1e-6, t = .5 - 1e-6), z = stats::setNames(rep(.05, 20), paste0("z", 1:20))),
          method = method, design_weights = ifelse((d$a == "x") == (d$b == "s"), 1, 1e-8), max_weight = Inf,
          max_iterations = budget, convergence = list(metric = "max_err", absolute = 1e-14), attach_weights = FALSE, ...)
}

test_that("a time limit stops a run, and the next run works", {
  skip_on_cran()  # a full run takes seconds
  for (m in c("raking", "sinkhorn", "greenkhorn")) {
    limited <- function() {
      on.exit(setTimeLimit(elapsed = Inf))
      setTimeLimit(elapsed = .3, transient = TRUE)
      suppressWarnings(.slow(m, 2e7, accelerate = if (m == "raking") FALSE))
    }
    took <- system.time(expect_error(limited(), "time limit", label = m))[["elapsed"]]
    expect_lt(took, 2, label = paste(m, "seconds"))
    expect_equal(sum(suppressWarnings(.slow(m, 5))), 80, label = m)
  }
})

test_that("a run with a log stops as well", {
  skip_on_cran()
  limited <- function() {
    on.exit(setTimeLimit(elapsed = Inf))
    setTimeLimit(elapsed = .3, transient = TRUE)
    suppressWarnings(.slow("raking", 2e7, accelerate = FALSE, verbose = 2))
  }
  took <- system.time(utils::capture.output(expect_error(limited(), "time limit")))[["elapsed"]]
  expect_lt(took, 2)
})
