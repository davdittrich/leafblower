#!/usr/bin/env Rscript
# Reference stepstone run matching the ORIGINAL Rmd
# (Salary-Data/code/22-weighting-create-weights-2025-firmsize.Rmd lines 468-476):
#   harvest(data = stepstone_imputed, target = target_anes,
#           max_iterations = 3000, max_weight = 5,
#           select_function = "all", error_function = "mean",
#           convergence = c(pct=1e-15, absolute=1e-10, time=NULL, single_weight=NULL))
#
# Writes the autumn weights, wall time, DEFF and ESS that the bench gate
# (test-bench-gate.R) reads. Loads from the already-saved parquet;
# does NOT rebuild from /home/dd/stepstone/.
#
# Rmd expected (lines 484, 494 comments):
#   n = 1,248,521  ESS = 760,219.5  →  DEFF ≈ 1.64

Sys.setenv(OMP_NUM_THREADS = "1")
suppressPackageStartupMessages({
  library(arrow); library(jsonlite); library(autumn)
})

DATA_PATH    <- "benchmarks/stepstone_fulldata_bench_data.parquet"
TARGETS_PATH <- "benchmarks/stepstone_fulldata_bench_targets.json"
OUT_DIR      <- "tests/testthat/fixtures"
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)

stopifnot(file.exists(DATA_PATH), file.exists(TARGETS_PATH))

df  <- read_parquet(DATA_PATH)
tgt <- fromJSON(TARGETS_PATH)
tgt <- lapply(tgt, function(t) unlist(t))

# Verify margin order matches original Rmd line 457-466
expected_order <- c(
  "rk_i_loc_time_age10_gender", "rk_i_loc_wz", "rk_age10_gender",
  "rk_i_loc_time_gender", "rk_i_loc_fsize", "rk_i_loc_Abschluss_gender",
  "rk_gender_time", "rk_time", "rk_gender"
)
cat("=== Margin verification vs Rmd line 456-466 ===\n")
if (!identical(names(tgt), expected_order)) {
  cat("MISMATCH:\n  got:      ", paste(names(tgt), collapse=", "), "\n")
  cat("  expected: ", paste(expected_order, collapse=", "), "\n")
  stop("margin order diverges from original Rmd")
}
cat("  OK (9 margins, correct order)\n")

if ("uuid" %in% names(df)) df$uuid <- NULL

# Drop target cells absent in survey + renormalize per margin
for (nm in names(tgt)) {
  sv <- table(df[[nm]])
  present <- names(sv)[sv > 0]
  t_ <- tgt[[nm]]
  keep <- names(t_) %in% present
  if (sum(!keep) > 0) t_ <- t_[keep]
  n_per_cat <- as.integer(sv[names(t_)])
  zero_obs <- which(n_per_cat == 0 & t_ > 0)
  if (length(zero_obs) > 0) t_ <- t_[-zero_obs]
  tgt[[nm]] <- t_ / sum(t_)
}

margin_counts <- sapply(tgt, length)
cat(sprintf("\n=== Final margin sizes ===\nn=%s K=%d total_cats=%d\n",
    format(nrow(df), big.mark=","), length(tgt), sum(margin_counts)))
for (nm in names(tgt)) cat(sprintf("  %s: %d cats\n", nm, length(tgt[[nm]])))

# Original Rmd parameters
MAX_ITER    <- 3000L
MAX_WEIGHT  <- 5
AUTUMN_CONV <- c(pct=1e-15, absolute=1e-10, time=NULL, single_weight=NULL)

# =============================================================
# 1. autumn::harvest — the ORIGINAL reference (matches Rmd exactly)
# =============================================================
cat("\n=== autumn::harvest (ORIGINAL Rmd params, max_iter=3000 abs=1e-10, accelerate=TRUE) ===\n")
t0 <- Sys.time()
r_autumn <- suppressWarnings(
  autumn::harvest(df, tgt,
                  max_iterations = MAX_ITER,
                  max_weight = MAX_WEIGHT,
                  select_function = "all",
                  error_function = "mean",
                  convergence = AUTUMN_CONV,
                  accelerate = TRUE)
)
autumn_wall_s <- as.numeric(Sys.time() - t0, units="secs")
w_autumn <- r_autumn$weights
cat(sprintf("  wall:      %.1fs\n", autumn_wall_s))
cat(sprintf("  n:         %s\n", format(length(w_autumn), big.mark=",")))
cat(sprintf("  w:         min=%.4f med=%.4f max=%.4f\n",
    min(w_autumn), median(w_autumn), max(w_autumn)))
cat(sprintf("  w > 5:     %d (%.2f%%)  [autumn: no strict box]\n",
    sum(w_autumn > 5), 100*mean(w_autumn > 5)))
autumn_deff <- autumn::design_effect(r_autumn)
autumn_ess  <- autumn::effective_sample_size(r_autumn)
cat(sprintf("  DEFF:      %.3f\n", autumn_deff))
cat(sprintf("  ESS:       %s  (Rmd comment: 760,219.5 → delta = %.1f)\n",
    format(round(autumn_ess), big.mark=","),
    autumn_ess - 760219.5))

saveRDS(list(autumn_wall_s = autumn_wall_s, autumn_weights = w_autumn,
             autumn_deff = autumn_deff, autumn_ess = autumn_ess),
        file.path(OUT_DIR, "stepstone_reference_autumn_only.rds"))
cat("\nDone.\n")
