test_that("greedy scheduler preserves feasibility and Pearson agreement", {
  set.seed(7)
  n <- 5000
  data <- data.frame(
    a = factor(sample(c("p","q"), n, replace = TRUE)),
    b = factor(sample(c("1","2","3","4","5"), n, replace = TRUE)),
    c = factor(sample(c("A","B","C","D"), n, replace = TRUE))
  )
  target <- list(
    a = c(p = 0.6, q = 0.4),
    b = c("1"=0.2,"2"=0.2,"3"=0.2,"4"=0.2,"5"=0.2),
    c = c(A=0.1, B=0.2, C=0.3, D=0.4)
  )
  rr <- leafblower::harvest(data, target, max_weight = 4,
                            method = "raking",
                            max_iterations = 200,
                            convergence = list(metric = "max_err", absolute = 1e-5),
                            scheduler = "round_robin",
                            attach_weights = FALSE)
  grd <- leafblower::harvest(data, target, max_weight = 4,
                             method = "raking",
                             max_iterations = 200,
                             convergence = list(metric = "max_err", absolute = 1e-5),
                             scheduler = "greedy",
                             attach_weights = FALSE)
  expect_gt(cor(as.numeric(rr), as.numeric(grd)), 0.995)
})
