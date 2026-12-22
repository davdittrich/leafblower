#!/usr/bin/env Rscript
# benchmarks/stepstone_fulldata_gate.R
#
# Default oris against autumn on the full stepstone data (GH1-F52). Run it from the repo root.
# Gate (tests/testthat/test-bench-gate.R): the margin KL of oris is not above that of autumn, and the
# correlation of the two weight vectors is at least .99.
#
# autumn: the stored weights of tests/testthat/fixtures.
# The data file is private. The report holds one summary row per method and nothing of a respondent.

suppressPackageStartupMessages(library(leafblower))

data   <- as.data.frame(arrow::read_parquet("benchmarks/stepstone_fulldata_bench_data.parquet"))
target <- lapply(jsonlite::fromJSON("benchmarks/stepstone_fulldata_bench_targets.json"),
                 function(x) { v <- unlist(x); v / sum(v) })

shares  <- function(w, v) { s <- tapply(w, data[[v]], sum); (s / sum(s))[names(target[[v]])] }
fit_row <- function(config, w, w_autumn, elapsed_s) {
  kl  <- function(v) { t <- target[[v]]; p <- t > 0; sum(t[p] * log(t[p] / shares(w, v)[p])) }
  err <- function(v) max(abs(shares(w, v) - target[[v]]))
  data.frame(config, margin_kl = sum(sapply(names(target), kl)), max_err = max(sapply(names(target), err)),
             cor_autumn = cor(w, w_autumn), elapsed_s)
}

autumn  <- readRDS("tests/testthat/fixtures/stepstone_reference_autumn_only.rds")
elapsed <- system.time(
  w <- suppressWarnings(harvest(data, target, method = "oris", max_weight = 5, attach_weights = FALSE))
)[["elapsed"]]

report <- rbind(fit_row("oris", as.numeric(w), autumn$autumn_weights, elapsed),
                fit_row("autumn", autumn$autumn_weights, autumn$autumn_weights, autumn$autumn_wall_s))
print(report, row.names = FALSE, digits = 5)
pass <- report$margin_kl[1] <= report$margin_kl[2] && report$cor_autumn[1] >= .99
cat("GATE:", if (pass) "PASS" else "FAIL", "\n")
saveRDS(report, "benchmarks/stepstone_fulldata_gate_report.rds")
