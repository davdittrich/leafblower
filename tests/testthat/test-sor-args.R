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

for (method in c("oris", "oris_soft", "raking")) {
  test_that(paste("F71:", method, "runs a given omega, with or without auto = TRUE"), {
    none <- sa_fit(method, NULL)
    for (omega in c(.5, 1.5)) {
      fixed <- sa_fit(method, list(omega = omega))
      expect_false(fixed$iters == none$iters)
      expect_identical(sa_fit(method, list(omega = omega, auto = TRUE)), fixed)
    }
  })

  test_that(paste("F71:", method, "adapts for an sor without omega; list() and FALSE are off"), {
    expect_identical(sa_fit(method, list(omega_max = 1.5)),
                     sa_fit(method, list(auto = TRUE, omega_max = 1.5)))
    none <- sa_fit(method, NULL)
    expect_identical(sa_fit(method, list()), none)
    expect_identical(sa_fit(method, FALSE), none)
  })
}
