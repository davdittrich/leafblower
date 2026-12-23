# GH #1 T4b: the status 4, 5 and 6 warnings state facts and name no other method. CR-F3
# (dtkn.3): the text once suggested method='oris+accel', which map_method rejects.
test_that("the status 4, 5 and 6 warnings name no other method", {
  methods <- c("oris", "raking", "sinkhorn", "greenkhorn", "chebyshev", "greg", "logit", "newton_kl")
  f <- gh1_R20()
  seen <- integer()
  for (m in methods) for (budget in c(1L, 500L)) {
    text <- character()
    w <- withCallingHandlers(
      harvest(f$df, f$tg, method = m, max_weight = 1.5, max_iterations = budget, attach_weights = FALSE),
      warning = function(w) { text <<- c(text, conditionMessage(w)); invokeRestart("muffleWarning") })
    st <- attr(w, "result")$status
    seen <- c(seen, st)
    # The warning of the status itself: the sparseness warning also starts with "leafblower".
    expect_match(text, c("4" = "budget exhausted", "5" = "stopped without progress", "6" = "best reached")[[as.character(st)]],
                 all = FALSE, label = paste(m, budget, "warnings"))
    expect_no_match(text, paste0("\\b(", paste(setdiff(methods, m), collapse = "|"), ")\\b|method ?=|accel"))
  }
  expect_setequal(seen, 4:6)
})

test_that("map_method accepts only valid names (dtkn.3)", {
  expect_identical(leafblower:::map_method("oris"), "oris")
  expect_identical(leafblower:::map_method("newton_kl"), "newton_kl")
  expect_error(leafblower:::map_method("oris+accel"), "must be exactly one of")
})
