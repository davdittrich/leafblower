#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

# Single-thread BLAS envelope (CLAUDE.md Build & Test) plus the opt-in gate
# switch — exported once here, not repeated per step below, so there is
# exactly one place a future reader can weaken the determinism envelope and
# exactly one place to audit it.
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export LBW_BENCH_GATE=1
# testthat::test_dir() does not set NOT_CRAN itself (only devtools::test()'s
# pkgload/test_check machinery does); every bench-gate test opens with
# skip_on_cran(), so without this every assertion below silently reports
# SKIP ("On CRAN") instead of actually asserting, regardless of
# LBW_BENCH_GATE. Exporting it here is what makes this an executed gate
# rather than a no-op.
export NOT_CRAN=true

# Judge this checkout, not the build in the user library.
lib=$(mktemp -d)
trap 'rm -rf "$lib"' EXIT
echo '=== install this checkout ===' && R CMD INSTALL --preclean --clean --library="$lib" .
export R_LIBS="$lib"

echo '=== oris vs survey::calibrate (medium_100k_5margins) ===' && Rscript benchmarks/oris_vs_competitors.R
# The bench-gate tests read the CSV of the step above, so they run after it.
echo '=== stepstone regression gate ===' && Rscript -e "cat(find.package('leafblower'), '\\n'); testthat::test_dir('tests/testthat', filter='bench-gate', stop_on_failure=TRUE)"
echo '=== greenkhorn/sinkhorn vs POT (k2_margin_pot_equiv) ===' && python/.venv/bin/python benchmarks/greenkhorn_sinkhorn_vs_pot.py

echo "Wrote benchmarks/results/oris_vs_competitors.csv and benchmarks/results/oris_vs_competitors_env.txt"
echo "Wrote benchmarks/results/greenkhorn_sinkhorn_vs_pot.csv and benchmarks/results/greenkhorn_sinkhorn_vs_pot_env.txt"
