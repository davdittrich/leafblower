# GH #1 fixtures (issue plan, "Fixture code"). Reporter-like synthetic data: 8 margins,
# zero-target 4-way cells that hold rows. gh1_gen(2): n = 200000; gh1_gen(3): n = 400000.
gh1_gen <- function(v) withr::with_seed(1000 + v, {
  P <- list(NULL, list(n = 200000, sk = 1.5, pz = 0.10, R = 24), list(n = 400000, sk = 1.5, pz = 0.10, R = 40))[[v]]
  J <- expand.grid(reg = seq_len(P$R), wt = 1:3, age = 1:6, gen = 1:2, edu = 1:5)
  pop <- exp(rnorm(nrow(J), 0, 0.8)) * (1 + J$reg / P$R)
  k4 <- paste(J$reg, J$wt, J$age, J$gen); u4 <- unique(k4)
  pop[k4 %in% sample(u4, round(P$pz * length(u4)))] <- 0; pop <- pop / sum(pop)
  q <- exp(rnorm(nrow(J), 0, P$sk)) * (pop + 0.3 / nrow(J)); q <- q / sum(q)
  idx <- sample.int(nrow(J), P$n, TRUE, prob = q)
  add <- function(x, f = identity) { x[] <- lapply(x, f)
    x$m_rwag <- interaction(x$reg, x$wt, x$age, x$gen, sep = "_")
    x$m_reg_edu_gen <- interaction(x$reg, x$edu, x$gen, sep = "_")
    x$m_age_edu <- interaction(x$age, x$edu, sep = "_"); x }
  d <- add(J[idx, ], factor); JJ <- add(J, factor); rownames(d) <- NULL
  # Population targets: some categories need more than 4 per row, so no capped solution exists at cap 4.
  tg_pop <- lapply(setNames(names(d), names(d)), function(v) { t <- tapply(pop, JJ[[v]], sum); t[is.na(t)] <- 0
    t <- t[levels(d[[v]])]; setNames(as.numeric(t), levels(d[[v]])) })
  list(d = d, tg_pop = tg_pop, w_tilt = (pop / q)[idx])
})
gh1_waterfill <- function(w, U, N) { for (i in 1:500) { w <- pmin(w, U); if (abs(sum(w) - N) < 1e-10 * N) break
  f <- w < U & w > 0; w[f] <- w[f] * (N - sum(w[!f])) / sum(w[f]) }; w }
# Solvable capped targets: margins of a known weight vector with max weight `cap`.
gh1_targets_capped <- function(g, cap = 4) { n <- nrow(g$d); ws <- gh1_waterfill(g$w_tilt / mean(g$w_tilt), cap, n)
  lapply(g$d, function(f) { t <- tapply(ws, f, sum) / n; t[is.na(t)] <- 0; setNames(as.numeric(t), levels(f)) }) }
gh1_margins <- function(w, d, tg) lapply(names(tg), function(v) { a <- as.numeric(tapply(w, d[[v]], sum))[match(names(tg[[v]]), levels(d[[v]]))]
  a[is.na(a)] <- 0; list(a = a / sum(w), t = tg[[v]]) })
gh1_mkl <- function(w, d, tg) sum(sapply(gh1_margins(w, d, tg), function(m) { i <- m$t > 0; sum(m$t[i] * log(m$t[i] / m$a[i])) }))
gh1_mxe <- function(w, d, tg) max(sapply(gh1_margins(w, d, tg), function(m) max(abs(m$a - m$t))))
