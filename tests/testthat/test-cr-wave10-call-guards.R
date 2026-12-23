# CR-D17 (j7x8.17): group_ids = list() (K = 0) must give an R error, not reach weights(n) outside the
# try and std::terminate. In a subprocess: a regression is a crash.

test_that("group_ids=list() (K=0) errors gracefully, no crash (CR-D17)", {
  expect_error(.rk_call_isolated(group_ids = list(), cat_counts = integer(0), targets = list()), "at least one margin")
})
