#!/usr/bin/env Rscript
# benchmarks/study/common/test_metrics.R
#
# Hand-computed golden for benchmarks/study/common/metrics.R (ticket leafblower-2ouc.2).
# Golden values are computed by an INDEPENDENT scratch derivation (fractions
# for exact cases; log() as an arithmetic oracle for KL terms, applied to
# hand-derived exact p/T vectors) -- not by re-invoking the code under test.
#
# Run: Rscript benchmarks/study/common/test_metrics.R

.args <- commandArgs(trailingOnly = FALSE)
.script <- sub("^--file=", "", .args[grep("^--file=", .args)])
.script_dir <- if (length(.script)) dirname(.script) else "benchmarks/study/common"
source(file.path(.script_dir, "metrics.R"))

fail_count <- 0L
check <- function(desc, got, want, tol = 1e-9) {
  ok <- if (is.infinite(want)) is.infinite(got) && sign(got) == sign(want)
        else isTRUE(all.equal(got, want, tolerance = tol))
  cat(sprintf("[%s] %-60s got=%s want=%s\n", if (ok) "PASS" else "FAIL",
              desc, format(got, digits = 12), format(want, digits = 12)))
  if (!ok) fail_count <<- fail_count + 1L
  invisible(ok)
}
check_true <- function(desc, got) {
  ok <- isTRUE(got)
  cat(sprintf("[%s] %-60s got=%s\n", if (ok) "PASS" else "FAIL", desc, got))
  if (!ok) fail_count <<- fail_count + 1L
  invisible(ok)
}

## ---------------------------------------------------------------------------
## Toy: 3x4 -- margin A (3 levels) x margin B (4 levels), n=6 observations.
## ---------------------------------------------------------------------------
groupA <- c("a1", "a1", "a2", "a2", "a3", "a3")
groupB <- c("b1", "b2", "b3", "b4", "b1", "b2")
TA <- c(a1 = 0.3, a2 = 0.3, a3 = 0.4)
TB <- c(b1 = 0.25, b2 = 0.25, b3 = 0.25, b4 = 0.25)
groups  <- list(A = groupA, B = groupB)
targets <- list(A = TA, B = TB)

## ---------------------------------------------------------------------------
## Case 0: baseline (uniform w, d_i=1) -- sanity
## ---------------------------------------------------------------------------
cat("== Case 0: baseline uniform toy ==\n")
w0 <- c(1, 1, 1, 1, 1, 1)
m0 <- compute_metrics(w0, groups, targets, family = "kl")

check("marg_kl_mean (base)", m0$marg_kl_mean, 0.03430191557553895)
check("marg_kl_max (base)",  m0$marg_kl_max,  0.05889151782819174)
check("margin_linf (base)",  m0$margin_linf,  0.08333333333333334)
check("margin_l1 (base)",    m0$margin_l1,    0.4666666666666667)
check("ESS (base, uniform)", m0$ESS, 6)
check("DEFF_kish (base, uniform)", m0$DEFF_kish, 1)
check("weight_kl (base, d=1, uniform)", m0$weight_kl, 0)
check_true("g_weighted FALSE when d all 1", !m0$g_weighted)

# The mean over 2 margins, doubled, is the independently derived total.
total_kl_base <- 0.009712313322886162 + 0.05889151782819174
check("new impl total (marg_kl_mean*2) matches independent total (base)",
      m0$marg_kl_mean * 2, total_kl_base)

## ---------------------------------------------------------------------------
## Case (a): starved category -- assert marg_kl -> +Inf, divergent=TRUE.
## ---------------------------------------------------------------------------
cat("\n== Case (a): starved category (b4 starved to w=0) ==\n")
w_starved <- c(1, 1, 1, 0, 1, 2)   # Sum(w)=6=n; b4's sole member (obs4) starved
m_starved <- compute_metrics(w_starved, groups, targets, family = "kl")

check("marg_kl_max is +Inf on starved category", m_starved$marg_kl_max, Inf)
check("marg_kl_mean is +Inf on starved category (propagates, not averaged away)",
      m_starved$marg_kl_mean, Inf)
check_true("divergent flag set TRUE", m_starved$marg_kl_divergent)
check_true("divergent_margins == 'B' (the starved margin)",
           identical(m_starved$marg_kl_divergent_margins, "B"))
ms_starved <- margin_stats(w_starved, groups, targets)
check_true("margin A stays finite (only B starved)", is.finite(ms_starved$per_margin$A$kl))
check("margin A KL value (starved case, still finite)", ms_starved$per_margin$A$kl, 0.05547042424760395)

## ---------------------------------------------------------------------------
## Case (b): d_i != 1 -- assert g-weight DEFF != Kish DEFF, and weight_kl
## against the real d_i, free of the scale of w.
## ---------------------------------------------------------------------------
cat("\n== Case (b): non-uniform design weights d_i != 1 ==\n")
w_b <- c(1, 1, 1, 1, 2, 2)
d_b <- c(1, 1, 3, 3, 1, 1)
m_b <- compute_metrics(w_b, groups, targets, d = d_b, family = "kl")

check("ESS (case b)", m_b$ESS, 16 / 3)
check("DEFF_kish (case b, raw w)", m_b$DEFF_kish, 1.125)
check("DEFF_g (case b, g=w/d)", m_b$DEFF_g, 1.38)
check_true("g-weight DEFF != Kish DEFF (Gap D)", abs(m_b$DEFF_g - m_b$DEFF_kish) > 1e-6)
check_true("g_weighted TRUE when d_i != 1", m_b$g_weighted)
# Sum(w)=8, Sum(d)=10, so u = 1.25 w = (1.25, 1.25, 1.25, 1.25, 2.5, 2.5):
# Sum u log(u/d) = 2.5 log(1.25) + 2.5 log(1.25/3) + 5 log(2.5).
check("weight_kl (case b, real d_i)", m_b$weight_kl, 2.95064069427155)
check("weight_kl(2w) == weight_kl(w)", weight_kl(2 * w_b, d_b)$weight_kl, m_b$weight_kl, tol = 1e-14)
check("weight_kl(d/10, d) == 0", weight_kl(d_b / 10, d_b)$weight_kl, 0)
# w = d (1 + e), e = +-1e-7 with Sum(d e) = 0: Sum d e^2 / 2 = 5e-14 to first order in e.
e_b <- 1e-7 * c(1, -1, 1, -1, 1, -1)
kl_near <- weight_kl(d_b * (1 + e_b), d_b)$weight_kl
check("weight_kl near d keeps its digits", kl_near / 5e-14, 1, tol = 1e-6)

## bound violation on case-b weights, L=0, U=1.5
bv <- compute_metrics(w_b, groups, targets, d = d_b, bounds = list(L = 0, U = 1.5), family = "kl")
check("bound_viol_count", bv$bound_viol_count, 2)
check("bound_viol_max", bv$bound_viol_max, 0.5)
check("bound_viol_mean", bv$bound_viol_mean, 1 / 6)

## ---------------------------------------------------------------------------
## Case (c): minimax objective-value agreement (Blocker G) -- weight-vector
## correlation must NOT be computed for the minimax family.
## ---------------------------------------------------------------------------
cat("\n== Case (c): minimax objective-value agreement (Blocker G) ==\n")
w_mm     <- c(0.8, 1.1, 0.9, 1.3, 0.95, 0.95)
w_mm_ref <- c(0.7, 1.2, 1.0, 1.2, 0.95, 0.95)   # deliberately different vector, same L-inf optimum face
ag <- agreement(w_mm, w_mm_ref, family = "minimax",
                obj_val = 0.123456, obj_val_ref = 0.123457, obj_tol = 1e-5)
check_true("minimax agreement mode == 'objective_value' (not weight_vector)",
           identical(ag$mode, "objective_value"))
check("minimax abs_diff", ag$abs_diff, 1.000000000001e-06, tol = 1e-12)
check_true("minimax agree TRUE within obj_tol", ag$agree)
check_true("minimax agreement record has NO pearson/spearman fields (Blocker G)",
           is.null(ag$pearson) && is.null(ag$spearman))

ag_disagree <- agreement(w_mm, w_mm_ref, family = "minimax",
                          obj_val = 0.05, obj_val_ref = 0.20, obj_tol = 1e-6)
check_true("minimax agree FALSE when objective values differ beyond tol", !ag_disagree$agree)

# Strictly-convex family (kl) DOES get weight-vector stats (non-degenerate
# vectors -- w0 is uniform, sd=0, which would make cor() emit an NaN warning):
ag_kl <- agreement(w_b, c(1.1, 0.9, 1.0, 1.0, 2.05, 1.95), family = "kl")
check_true("kl-family agreement mode == 'weight_vector'", identical(ag_kl$mode, "weight_vector"))
check_true("kl-family agreement has pearson field", !is.null(ag_kl$pearson))

## ---- peak RSS above 2^31 - 1 bytes ----
f <- study_peak_rss_bytes
environment(f) <- list2env(list(readLines = function(...) "VmHWM:\t 3000000 kB"), parent = environment(f))
check("peak RSS of 3000000 kB", f(), 3072000000)

## ---------------------------------------------------------------------------
cat(sprintf("\n%s: %d assertion(s) failed.\n", if (fail_count == 0) "GOLDEN PASS" else "GOLDEN FAIL", fail_count))
quit(status = if (fail_count == 0) 0L else 1L, save = "no")
