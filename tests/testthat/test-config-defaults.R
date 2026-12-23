test_that("the default scheduler is round_robin", {
  # After 3 sweeps, round_robin and greedy give different weights here.
  f <- gh1_k5(4)
  run <- function(...) as.numeric(suppressWarnings(harvest(f$d, f$tg, method = "raking", max_iterations = 3,
                                                           attach_weights = FALSE, ...)))
  expect_identical(run(), run(scheduler = "round_robin"))
  expect_gt(max(abs(run() - run(scheduler = "greedy"))), 1)
})
