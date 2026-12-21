library(leafblower)

# GH1-S1b: a category with a positive target and no positive start mass can never
# be reached by a multiplicative solver. It must raise structural INFEAS, not
# return status 0 with the start weights unchanged.
zs_df <- data.frame(x = factor(c("x", "y", "y", "y")))
zs_tg <- list(x = c(x = 0.1, y = 0.9))
zs_methods <- c("oris", "oris_soft", "auto", "raking", "sinkhorn", "greg",
                "chebyshev", "greenkhorn", "logit", "newton_kl")

test_that("zero-start category with positive target errors on every method (S1b)", {
  for (m in zs_methods) {
    expect_error(
      suppressWarnings(harvest(zs_df, zs_tg, method = m, min_weight = 0,
                               design_weights = c(0, 4 / 3, 4 / 3, 4 / 3),
                               attach_weights = FALSE)),
      "^leafblower: ", info = m)
    # sinkhorn/greg/chebyshev/greenkhorn/logit/newton_kl surface the preentry message
    # (ORIS and raking carry no message field and keep the generic status text).
    if (!m %in% c("oris", "oris_soft", "auto", "raking"))
      expect_error(
        suppressWarnings(harvest(zs_df, zs_tg, method = m, min_weight = 0,
                                 design_weights = c(0, 4 / 3, 4 / 3, 4 / 3),
                                 attach_weights = FALSE)),
        "structural zero", info = m)
  }
})

test_that("positive start mass in every target category runs without error (S1b)", {
  for (m in zs_methods) {
    expect_no_error(
      suppressWarnings(harvest(zs_df, zs_tg, method = m, min_weight = 0,
                               design_weights = c(0.1, 4 / 3, 4 / 3, 4 / 3),
                               attach_weights = FALSE)))
  }
})

test_that("zero-start category with zero target stays allowed (S1b)", {
  expect_no_error(
    suppressWarnings(harvest(zs_df, list(x = c(x = 0, y = 1)), method = "oris",
                             min_weight = 0,
                             design_weights = c(0, 4 / 3, 4 / 3, 4 / 3),
                             attach_weights = FALSE)))
})
