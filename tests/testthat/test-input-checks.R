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

test_that("every column type gets the category of its value, and -1 where it is missing", {
  ids <- function(x, t) { d <- data.frame(row = seq_along(x)); d$v <- x; .level_ids(d, list(v = t))$v }
  n3 <- c("1" = .4, "2" = .4, "0.3" = .2)
  labelled <- function(x) structure(x, labels = c(yes = x[1]), class = c("haven_labelled", "vctrs_vctr", typeof(x)))
  expect_identical(ids(c(1, 2, NA, NaN, .1 + .2, 2), n3), c(0L, 1L, -1L, -1L, 2L, 1L))
  expect_identical(ids(c(2L, NA, 1L), n3), c(1L, -1L, 0L))
  expect_identical(ids(labelled(c(2, 1, NA)), n3), c(1L, 0L, -1L))
  expect_identical(ids(labelled(c(1e5, 1)), c("100000" = .5, "1" = .5)), 0:1)  # as text it was "1e+05"
  ab <- c(a = .5, b = .5)
  expect_identical(ids(labelled(c("b", "a", NA)), ab), c(1L, 0L, -1L))
  expect_identical(ids(addNA(factor(c("a", NA, "b"))), ab), c(0L, -1L, 1L))
  expect_identical(ids(factor(c("a", "b"), c("b", "unused", "a")), ab), 0:1)
  expect_error(ids(c(1, 9, NaN, 9, 8), n3), "3 row(s) have a value without a target: '9', '8'", fixed = TRUE)
  expect_error(ids(addNA(factor(c("a", "q", NA, "q"))), ab), "2 row(s) have a value without a target: 'q'", fixed = TRUE)
})

test_that("a corrupt factor stops the call", {
  for (bad in c(0L, 3L, -1L)) {
    f <- structure(c(1L, bad, 2L, NA), levels = c("a", "b"), class = "factor")
    expect_error(.level_ids(data.frame(row = 1:4, v = I(f)), list(v = c(a = .5, b = .5))),
                 sprintf("row 2 has the factor code %d, but the factor has 2 levels", bad))
  }
})

test_that("a column of any type gives the ids that a lookup of every row gives", {
  each_row <- function(col, levs) {  # the rule, one lookup per row
    x <- if (inherits(col, "haven_labelled")) unclass(col) else col
    i <- if (is.numeric(x) && !is.object(x)) match(signif(x, 15), suppressWarnings(as.numeric(levs)), incomparables = NA)
         else match(as.character(x), levs)
    ifelse(is.na(i), -1L, i - 1L)
  }
  latin <- "M\xfcnchen"; Encoding(latin) <- "latin1"
  day <- as.Date("2024-02-28") + 0:3
  cols <- list(
    text = c(latin, enc2utf8(latin), "", "b", NA), number = c(0, -0, 1e5, 1e15, .1 + .2, NA, NaN), whole = c(3L, -1L, NA),
    logical = c(TRUE, FALSE, NA), day = c(day, NA), time = as.POSIXct(c(day, NA)) + .5, factor = addNA(factor(c("u", "v", NA))),
    labelled = structure(c(1e5, 2, NA), labels = c(yes = 2), class = c("haven_labelled", "vctrs_vctr", "double")),
    list = list("u", "v"), many = as.character(1:3000)  # more values than the first table holds
  )
  set.seed(1)
  for (type in names(cols)) {
    x <- cols[[type]]
    levs <- unique(if (is.numeric(x) && !is.object(x)) format(x[!is.na(x)], digits = 15, trim = TRUE, scientific = FALSE)
                   else as.character(unclass(x)[!is.na(x)]))
    if (inherits(x, c("Date", "POSIXct", "factor"))) levs <- unique(as.character(x[!is.na(as.character(x))]))
    if (type == "labelled") levs <- c("100000", "2")
    d <- data.frame(row = 1:5000)
    d$v <- x[c(seq_along(x), sample.int(length(x), 5000 - length(x), TRUE))]
    if (type == "labelled") class(d$v) <- class(x)
    levs <- rev(levs)
    got <- .level_ids(d, list(v = stats::setNames(rep(1 / length(levs), length(levs)), levs)))$v
    expect_identical(got, as.integer(each_row(d$v, levs)), label = type)
    expect_true(length(unique(got)) >= length(levs), label = type)
  }
})

test_that("SPSS missing codes count as missing", {
  # The package haven has such a method for its class haven_labelled_spss.
  registerS3method("is.na", "lbw_test_spss", function(x) is.na(unclass(x)) | unclass(x) == 9)
  d <- data.frame(row = 1:3)
  d$v <- structure(c(1, 2, 9), class = c("lbw_test_spss", "haven_labelled"))
  expect_identical(.level_ids(d, list(v = c("1" = .5, "2" = .5)))$v, c(0L, 1L, -1L))
})

test_that("weight_column must be one name", {
  d <- data.frame(a = c("x", "y")); tg <- list(a = c(x = .5, y = .5))
  for (bad in list(1, c("u", "v"), NA_character_, "", character(0)))
    expect_error(harvest(d, tg, weight_column = bad), "weight_column must be one non-empty string", label = deparse(bad))
  expect_named(suppressWarnings(harvest(d, tg, weight_column = "w")), c("a", "w"))
  expect_named(suppressWarnings(harvest(d, tg, weight_column = NULL)), c("a", "weights"))
})

test_that("an input mistake stops with the name of the variable, the level or the argument", {
  d <- data.frame(a = rep(c("x", "y"), 50), b = c(rep("p", 98), "q", "r")); t <- list(a = c(x = .5, y = .5))
  says <- function(text, ...) expect_error(suppressWarnings(harvest(d, ...)), text, fixed = TRUE)
  says("the target list has no variable names", list(c(x = .5, y = .5)))
  says("the target of variable 'a' has no level names", list(a = c(.5, .5)))
  says("the target of variable 'a' does not sum to 1 (within 1e-6): the sum is 100", list(a = c(x = 50, y = 50)))
  says("design_weights has length 3, expected 100 (one per row of data)", t, design_weights = 1:3)
  says("start_weights has length 3, expected 100 (one per row of data)", t, start_weights = 1:3)
  says("the weights sum to n=100, but max_weight=0.5 allows a sum of at most 50", t, max_weight = .5)
  says("the weights sum to n=100, but min_weight=2 forces a sum of at least 200", t, min_weight = 2)
  # The levels q and r become "__other__": the names are those of the solved margins.
  says("variable 'b', level '__other__' has the target 0.01, but all its rows have the design weight 0",
       c(t, list(b = c(p = .99, q = .005, r = .005))), collapse_vars = "b", design_weights = rep(1:0, c(98, 2)))
})
