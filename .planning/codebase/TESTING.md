# Testing Patterns

**Analysis Date:** 2026-12-23

## Test Framework

**R:** testthat edition 3.

```bash
R CMD INSTALL --preclean .
Rscript -e "devtools::test()"
```

**Python:** pytest. `python/conftest.py` sets the thread variables to 1 and imports the installed package.

```bash
cd python && uv pip install -e . --reinstall-package leafblower
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python -m pytest
```

Do not use bare `python` or `pytest`: they can load an old `.so` from `~/.local`.

## Test File Organization

**Location:** `tests/testthat/test-*.R` and `python/leafblower/test_*.py`.

**Naming Convention:** one file per feature or finding (`test-zero-target.R`, `test_cr_e13_dup_levels.py`).

**Structure:** shared R helpers in `tests/testthat/helper-gh1-fixtures.R` and `helper-bench-path.R`; data in `tests/testthat/fixtures/`.

## Test Structure

- One `test_that()` block or `def test_*` per behaviour.
- Seed every random draw.
- Python parity files embed their data as constants.

## Mocking

No mocks. Tests run the real core. R reaches internals through registered test-only entry points (`C_lbw_metric_probe`, `C_kl_box_project_probe` and others in `src/r_bridge.cpp`).

## Fixtures and Factories

- `.rds` references and `stepstone_small.parquet` in `tests/testthat/fixtures/`. `data-raw/` holds generator scripts.
- R factories: `gh1_gen`, `gh1_targets_capped`, `gh1_margins`.
- Fixtures are not in the built R tarball. Guard their use with `skip_if`.

## Coverage

No line-coverage target and no covr or pytest-cov. The gate is behavioural (`.coverage-thresholds.json`): install, R tests, Python tests, all with 0 failures.

## Test Types

- **Behaviour and regression tests** in R and Python through `harvest()`.
- **Parity tests:** Python runs `Rscript` and compares weights, mostly `rtol=1e-6`. The `current_r_package` fixture skips when R or the package is absent and fails when the installed R package is older than the source.
- **Source gates** (Python, text scans): `test_core_sources_sync.py`, `test_version_sync.py`, `test_single_dispatch_site.py`, `test_finalize_weights_sync.py`.
- **Published numbers:** `test_published_numbers.py` checks `docs/performance.md` and `README.md` against `benchmarks/results/`.
- **Benchmark gate:** `tests/testthat/test-bench-gate.R`, only with `LBW_BENCH_GATE=1`. Full command: `benchmarks/run_honest_gate.sh`. The full-data test needs the private file.

## Common Patterns

**Async Testing:** none.

**Error Testing:** `expect_error(..., regexp)`; `pytest.raises(..., match=)`.

**Determinism:** all three thread variables set to 1 before R starts or `numpy` is imported.

**Rounding bounds:** assert proven bounds, not loose relative tolerances (`.expect_total_n`, `.expect_resid`, `gh1_slack`).

**Red first:** a regression test fails on the old code.

---

*Testing analysis: 2026-12-23*
