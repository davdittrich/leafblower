#!/usr/bin/env Rscript
# Generates tests/testthat/fixtures/unit_box_guard_af49888.rds (leafblower-1yck).
# Run it against an UNCHANGED build of af49888, never against the fix:
#   Rscript data-raw/unit-box-guard.R <lib-with-af49888-build> [out.rds]
# The case list and the runner are the top-level definitions of the test file; the
# test_that() blocks are skipped here.
args <- commandArgs(TRUE)
library(leafblower, lib.loc = args[1])
out <- if (length(args) >= 2) args[2] else "tests/testthat/fixtures/unit_box_guard_af49888.rds"
env <- new.env()
for (e in parse("tests/testthat/test-returned-residual-per-solver.R"))
  if (!(is.call(e) && identical(e[[1]], as.name("test_that")))) eval(e, env)
env$harvest <- leafblower::harvest
cases <- env$.guard_cases()
ref <- lapply(cases, function(cs) {
  r <- lapply(cs$methods, function(m) env$.guard_run(cs, m)); names(r) <- cs$methods; r
})
saveRDS(ref, out, version = 2)
cat("wrote", out, "with", length(ref), "cases\n")
