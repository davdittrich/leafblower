# Edge-case validation for design_effect() R wrapper + C++ core.
# Corresponds to validation guards in lbw::design_effect_compute().

test_that("design_effect errors on NA in weights", {
  expect_error(design_effect(c(1, NA, 3)), regexp = "NA|finite", ignore.case = TRUE)
})

test_that("design_effect errors on Inf in weights", {
  expect_error(design_effect(c(1, Inf, 3)), regexp = "NA|finite", ignore.case = TRUE)
})

test_that("design_effect errors when sum(weights) <= 0", {
  expect_error(design_effect(c(0, 0, 0)), regexp = "positive|sum", ignore.case = TRUE)
})

# RVAL.5 / GH1-F16: design_effect_compute (C++) owns the value checks; R keeps the type gate.

test_that("RVAL.5: 1-arg design_effect: the core rejects NA weights", {
  expect_error(design_effect(c(NA, 1, 3)), regexp = "weights\\[0\\] not finite")
})

test_that("RVAL.5: 1-arg design_effect: the core rejects Inf weights", {
  expect_error(design_effect(c(1, Inf, 3)), regexp = "weights\\[1\\] not finite")
})

test_that("RVAL.5: 1-arg design_effect: the core rejects zero-sum weights", {
  expect_error(design_effect(c(0, 0, 0)), regexp = "sum\\(weights\\) must be positive")
})

test_that("RVAL.5: 1-arg design_effect R-level guard catches non-numeric weights", {
  expect_error(
    design_effect(c("a", "b")),
    regexp = "numeric|weights",
    ignore.case = TRUE
  )
})

test_that("RVAL.5: valid weights pass R-level guard and return finite result", {
  expect_true(is.finite(design_effect(c(1, 2, 3))))
})

test_that("design_effect 4-arg errors on NA in outcome", {
  w <- c(1, 2, 3); y <- c(10, NA, 30)
  data <- data.frame(g = c("A", "B", "A"), stringsAsFactors = FALSE)
  target <- list(g = c(A = 0.5, B = 0.5))
  expect_error(design_effect(w, outcome = y, data = data, target = target),
               regexp = "NA|finite", ignore.case = TRUE)
})

test_that("design_effect 4-arg errors when outcome length mismatches weights", {
  expect_error(
    design_effect(c(1, 2, 3), outcome = c(10, 20),
                  data = data.frame(g = c("A", "B", "A"), stringsAsFactors = FALSE),
                  target = list(g = c(A = 0.5, B = 0.5))),
    regexp = "length|equal", ignore.case = TRUE
  )
})

test_that("design_effect 4-arg errors when nrow(data) mismatches weights", {
  expect_error(
    design_effect(c(1, 2, 3), outcome = c(10, 20, 30),
                  data = data.frame(g = c("A", "B"), stringsAsFactors = FALSE),
                  target = list(g = c(A = 0.5, B = 0.5))),
    regexp = "nrow|length|equal", ignore.case = TRUE
  )
})

test_that("design_effect 4-arg errors on NA in data column", {
  w <- c(1, 2, 3); y <- c(10, 20, 30)
  data <- data.frame(g = c("A", NA, "B"), stringsAsFactors = FALSE)
  target <- list(g = c(A = 0.5, B = 0.5))
  expect_error(design_effect(w, outcome = y, data = data, target = target),
               regexp = "NA", ignore.case = TRUE)
})

test_that("design_effect 4-arg errors on level not in target", {
  w <- c(1, 2, 3); y <- c(10, 20, 30)
  data <- data.frame(g = c("A", "B", "Z"), stringsAsFactors = FALSE)
  target <- list(g = c(A = 0.5, B = 0.5))
  expect_error(design_effect(w, outcome = y, data = data, target = target),
               regexp = "Z|level|target", ignore.case = TRUE)
})

test_that("design_effect 4-arg collinear margins returns finite deff_H", {
  # Two perfectly-collinear margins. The C++ core uses Gill-Murray-Wright pre-perturbation
  # so dpotrf never fails; result is finite (no crash, no warning from rank_def path).
  set.seed(42)
  n <- 20L; w <- rep(1.0, n); y <- rnorm(n)
  data <- data.frame(
    g1 = rep(c("A", "B"), each = n / 2L),
    g2 = rep(c("A", "B"), each = n / 2L),
    stringsAsFactors = FALSE
  )
  target <- list(g1 = c(A = 0.5, B = 0.5), g2 = c(A = 0.5, B = 0.5))
  d <- design_effect(w, outcome = y, data = data, target = target)
  expect_true(is.finite(d))
  expect_gt(d, 0)
})


test_that("dtkn.7: 4-arg design_effect enforces the weight contract like 1-arg (CR-F7)", {
  set.seed(2L); n <- 100L
  y <- rnorm(n); data <- data.frame(g = factor(sample(c("a", "b"), n, TRUE)))
  target <- list(g = c(a = 0.5, b = 0.5))
  good <- rep(1.0, n)
  # 4-arg path (outcome+data+target) previously bypassed these checks -> silent to C.
  expect_error(design_effect(c(good[-1], NA),   outcome = y, data = data, target = target), "not finite")
  expect_error(design_effect(c(good[-1], Inf),  outcome = y, data = data, target = target), "finite")
  expect_error(design_effect(rep(0, n),         outcome = y, data = data, target = target), "positive")
  expect_error(design_effect(as.character(good), outcome = y, data = data, target = target), "numeric")
  # valid weights still work on both paths
  expect_true(is.finite(design_effect(good)))
  expect_true(is.finite(design_effect(good, outcome = y, data = data, target = target)))
})
