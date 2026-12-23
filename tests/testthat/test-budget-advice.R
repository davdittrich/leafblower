library(leafblower)

# GH #1 T4b: the status 4, 5 and 6 warnings state facts and name no other method. CR-F3
# (dtkn.3): the text once suggested method='oris+accel', which map_method rejects.
test_that("harvest() warnings advise no method; map_method accepts only valid names (dtkn.3)", {
  src <- paste(deparse(body(harvest)), collapse = "\n")
  expect_false(grepl("oris\\+accel", src))          # rejected token gone
  expect_false(grepl("Try: method=", src, fixed = TRUE))
  expect_identical(leafblower:::map_method("oris"), "oris")
  expect_identical(leafblower:::map_method("newton_kl"), "newton_kl")
  expect_error(leafblower:::map_method("oris+accel"), "must be exactly one of")
})
