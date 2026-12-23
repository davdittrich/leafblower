df <- function(a) data.frame(a = a)
status <- function(...) attr(suppressWarnings(harvest(...)), "result")$status

test_that("a numeric column matches its target by number, not by the text of R", {
  withr::local_options(scipen = 0)  # the default: as.character(1e5) is "1e+05"
  dbl <- rep(c(1e5, 2e5, NA, 1), 40)
  for (a in list(dbl, as.integer(dbl))) {
    expect_equal(status(df(a), list(a = c("100000" = .4, "200000" = .4, "1" = .2))), 0L)
    expect_equal(status(df(a), list(a = c("1e+05" = .4, "2e+05" = .4, "1" = .2))), 0L)
    expect_equal(status(df(a), data.frame(variable = "a", level = c(1e5, 2e5, 1), proportion = c(.4, .4, .2))), 0L)
  }
  expect_equal(status(df(rep(c(.1 + .2, 1), 50)), list(a = c("0.3" = .4, "1" = .6))), 0L)
  expect_error(harvest(df(dbl), list(a = c("100000" = .4, "1e+05" = .4, "1" = .2))), "names a level twice")
  expect_error(harvest(df(dbl), list(a = c(x = .4, y = .6))), "120 row\\(s\\) have a value without a target")
})

test_that("a switch must be TRUE or FALSE", {
  for (arg in c("attach_weights", "auto_collapse", "add_na_proportion")) for (bad in list(1, NA, "TRUE", NULL)) {
    args <- list(df(rep(c("x", "y"), 50)), list(a = c(x = .4, y = .6)))
    args[arg] <- list(bad)
    expect_error(do.call(harvest, args), paste(arg, "must be TRUE or FALSE"))
  }
})

test_that("max_iterations and verbose reject values that are no usable integer", {
  d <- df(rep(c("x", "y"), 50)); t <- list(a = c(x = .4, y = .6))
  for (bad in list(1e10, 2.5, TRUE, NA, 0)) expect_error(harvest(d, t, max_iterations = bad), "from 1 to 2147483647")
  expect_error(harvest(d, t, verbose = NA), "'verbose' must be an integer, not NA")
})

test_that("weighted_pct joins numbers with the same text", {
  expect_equal(weighted_pct(c(.1 + .2, .3, 1), c(1, 1, 2)), c("0.3" = .5, "1" = .5))
})
