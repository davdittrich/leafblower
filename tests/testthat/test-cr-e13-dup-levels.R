# CR-E13 (leafblower-5ye4.13): a long-format target with a duplicated (variable,
# level) row, or a list target that names a level twice, is ambiguous. R and Python stop.

test_that("harvest rejects duplicate (variable, level) rows (CR-E13)", {
  set.seed(1); n <- 100
  df <- data.frame(a = factor(sample(c("x", "y"), n, TRUE)))
  tdf <- data.frame(variable = c("a", "a", "a"),
                    level = c("x", "y", "x"),
                    proportion = c(0.5, 0.5, 0.3))
  expect_error(
    suppressWarnings(harvest(df, tdf, attach_weights = FALSE)),
    "names a level twice")
})

test_that("harvest rejects a list target that names a level twice", {
  expect_error(harvest(data.frame(a = c("x", "y")), list(a = c(x = .5, y = .4, x = .1))),
               "the target of variable 'a' names a level twice")
})

test_that("harvest rejects NaN-level duplicates (CR-E13)", {
  set.seed(1); n <- 100
  df <- data.frame(a = factor(sample(c("x", "y"), n, TRUE)))
  tdf <- data.frame(variable = c("a", "a"), level = c(NA, NA),
                    proportion = c(0.5, 0.5))
  expect_error(
    suppressWarnings(harvest(df, tdf, attach_weights = FALSE)),
    "names a level twice")
})

test_that("harvest accepts unique levels (CR-E13)", {
  set.seed(1); n <- 100
  df <- data.frame(a = factor(sample(c("x", "y"), n, TRUE)))
  tdf <- data.frame(variable = c("a", "a"), level = c("x", "y"),
                    proportion = c(0.5, 0.5))
  w <- suppressWarnings(harvest(df, tdf, attach_weights = FALSE))
  expect_length(w, n)
})
