# GH1-F71 (leafblower-5gyp.71): a given omega runs at that fixed factor, an sor without omega
# adapts, and list() or FALSE means off. The Python twin is python/leafblower/test_sor_args.py.

sa_df <- data.frame(a = factor(rep(c("x", "x", "y", "y"), c(40, 25, 20, 15))),
                    b = factor(rep(c("p", "q", "p", "q"), c(40, 25, 20, 15))))
sa_tg <- list(a = c(x = .7, y = .3), b = c(p = .6, q = .4))
sa_fit <- function(method, sor) {
  w <- harvest(sa_df, sa_tg, method = method, sor = sor,
               convergence = list(absolute = 1e-10), attach_weights = FALSE)
  list(w = as.numeric(w), iters = attr(w, "result")$iterations)
}

test_that("F71: raking runs a given omega, with or without auto = TRUE", {
  none <- sa_fit("raking", NULL)
  for (omega in c(.5, 1.5)) {
    fixed <- sa_fit("raking", list(omega = omega))
    expect_false(fixed$iters == none$iters)
    expect_identical(sa_fit("raking", list(omega = omega, auto = TRUE)), fixed)
  }
})

test_that("F71: raking adapts for an sor without omega; list() and FALSE are off", {
  expect_identical(sa_fit("raking", list(omega_min = .4)), sa_fit("raking", list(auto = TRUE, omega_min = .4)))
  none <- sa_fit("raking", NULL)
  expect_identical(sa_fit("raking", list()), none)
  expect_identical(sa_fit("raking", FALSE), none)
})

test_that("GH1-F78: sor stops for oris and auto, and the removed keys are unknown", {
  for (m in c("oris", "auto")) {
    expect_error(sa_fit(m, list(auto = TRUE)), "sor is not an option of method .*only \"raking\" uses it", label = m)
    expect_error(sa_fit(m, list(omega = 1.5)), "only \"raking\" uses it", label = m)
    expect_identical(sa_fit(m, FALSE), sa_fit(m, NULL), label = m)
  }
  for (key in c("omega_max", "burnin", "omega_mode_id"))
    expect_error(sa_fit("raking", setNames(list(1), key)), "Unknown sor key", label = key)
})
