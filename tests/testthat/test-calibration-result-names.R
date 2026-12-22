test_that("3qtd: sinkhorn result message contains algorithm name", {
  skip_if_not_installed("leafblower")
  library(leafblower)
  set.seed(42)
  n <- 200
  data <- data.frame(
    a = factor(sample(c("1","2","3"), n, replace=TRUE)),
    b = factor(sample(c("x","y"), n, replace=TRUE))
  )
  target <- list(a=c("1"=1/3,"2"=1/3,"3"=1/3), b=c(x=0.5,y=0.5))
  w <- harvest(data, target, method="sinkhorn", max_iterations=100L, attach_weights=FALSE)
  r <- attr(w, "result")
  expect_true(grepl("sinkhorn", r$message, ignore.case=TRUE),
    info=paste("message was:", r$message))
})

test_that("3qtd: greg result message contains algorithm name", {
  skip_if_not_installed("leafblower")
  library(leafblower)
  set.seed(42)
  n <- 200
  data <- data.frame(a=factor(sample(c("1","2","3"), n, replace=TRUE)))
  target <- list(a=c("1"=1/3,"2"=1/3,"3"=1/3))
  w <- harvest(data, target, method="greg", max_iterations=100L, attach_weights=FALSE)
  r <- attr(w, "result")
  expect_true(grepl("greg", r$message, ignore.case=TRUE),
    info=paste("message was:", r$message))
})

test_that("3qtd: chebyshev result message contains algorithm name", {
  skip_if_not_installed("leafblower")
  library(leafblower)
  set.seed(42)
  n <- 200
  data <- data.frame(a=factor(sample(c("1","2","3"), n, replace=TRUE)))
  target <- list(a=c("1"=1/3,"2"=1/3,"3"=1/3))
  w <- harvest(data, target, method="chebyshev", max_iterations=100L, attach_weights=FALSE)
  r <- attr(w, "result")
  expect_true(grepl("chebyshev", r$message, ignore.case=TRUE),
    info=paste("message was:", r$message))
})

# GH1-F31: no solver ever filled aa_accepted_count, so the result has no such slot.
test_that("result list has no aa_accepted_count slot and no gap (GH1-F31)", {
  set.seed(1)
  df <- data.frame(a = factor(sample(c("1", "2", "3"), 500, TRUE)),
                   b = factor(sample(c("x", "y"), 500, TRUE)))
  tg <- list(a = c("1" = .5, "2" = .3, "3" = .2), b = c(x = .6, y = .4))
  for (m in c("raking", "greenkhorn")) {
    r <- attr(suppressWarnings(harvest(df, tg, method = m, accelerate = TRUE,
                                       max_weight = 5, attach_weights = FALSE)), "result")
    expect_false("aa_accepted_count" %in% names(r), info = m)
    expect_false(anyNA(names(r)) || any(names(r) == ""), info = m)
    expect_type(r$sraa_demoted, "logical")
    expect_type(r$n_projected_dims, "integer")
  }
})
