# Codebase Structure

**Analysis Date:** 2026-12-23

## Directory Layout

```
leafblower/
├── src/                  # C++17 core, C API, R bridge, Makevars.in
├── R/                    # current_miss, design_effect, diagnose_weights, harvest, weighted_pct
├── man/                  # roxygen2 output
├── python/               # CMakeLists.txt, pyproject.toml, conftest.py, lbw_config.h.in
│   └── leafblower/       # package, _bindings.cpp, test_*.py
├── tests/
│   ├── testthat/         # R tests, helper-*.R, fixtures/
│   └── parity/           # R helper scripts for parity runs
├── benchmarks/           # benchmark scripts, gate script, results/, study/
├── data-raw/             # scripts that generate test reference data
├── docs/                 # methods/, performance.md, investigations/, benchmark/
├── .github/workflows/    # r-check.yml, python-wheels.yml
├── .planning/            # GSD artifacts (this directory is .planning/codebase)
├── configure, configure.win, cleanup
├── DESCRIPTION, NAMESPACE, LICENSE, NEWS.md, README.md
├── CLAUDE.md, cran-comments.md
```

## Directory Purposes

**`src/`:** The only core. R compiles every `src/*.cpp`. Python compiles the `CORE_SOURCES` list in `python/CMakeLists.txt`, which holds every one of them except `r_bridge.cpp`.

**`R/`:** R wrappers. roxygen2 writes `NAMESPACE` and `man/`.

**`python/`:** scikit-build-core and pybind11 build. `python/README.md` is a symlink to `README.md`.

**`tests/`:** testthat suite for R. The Python tests are in `python/leafblower/`.

**`benchmarks/`:** `run_honest_gate.sh` runs the opt-in gate. `study/` holds the comparison study.

## Key File Locations

**Entry Points:**
- `src/leafblower.h`, `src/c_api.cpp`
- `src/r_bridge.cpp` (`C_rk_calibrate`, `C_rk_design_effect`)
- `python/leafblower/_bindings.cpp`, `python/leafblower/_harvest.py`
- `R/harvest.R`

**Configuration:**
- `DESCRIPTION`, `python/pyproject.toml` (both hold the version)
- `configure`, `configure.win`, `src/Makevars.in` (R build)
- `python/CMakeLists.txt` (Python build)
- `.coverage-thresholds.json` (local quality gate)

**Core Logic:**
- `src/calib_dispatch.hpp` (shared helpers and dispatch)
- `src/oris.cpp`, `src/dual_sweep.hpp`, `src/oris_finalize.cpp`
- `src/cell_table.hpp`, `src/cell_table.cpp`

**Testing:**
- `tests/testthat/test-*.R`, `tests/testthat/helper-gh1-fixtures.R`
- `python/leafblower/test_*.py`

## Naming Conventions

- Solvers: `src/<name>.cpp` and `.hpp`; logit is `logit_calib`, newton_kl is `newton_calib`.
- Tests: `test-<area>.R` and `test_<area>.py`.
- C API: `rk_` prefix. C++ internals: namespace `lbw`.

## Where to Add New Code

**New Solver Algorithm** (all eight steps of `CLAUDE.md`):
1. `src/<name>.cpp` and `.hpp`; add the `.cpp` to `CORE_SOURCES`.
2. Add the value to `rk_algorithm_t` (`src/leafblower.h`) and the name to `kAlgNames` (`src/types.hpp`). Do not reuse slots 2, 7, 8.
3. Add the case to `dispatch_solver` and share logic through `src/calib_dispatch.hpp`.
4. R: `map_method` in `R/harvest.R` and roxygen2 text.
5. Python: `_METHODS` in `_harvest.py`.
6. R test fixture.
7. Python parity test.
8. Benchmark fixture for the stepstone gate.

**New Calibration Metric:** `CalibMetric` and `kMetricNames` (`src/types.hpp`), `select_metric` and `CellMetrics` (`src/calib_dispatch.hpp`), range check in `src/validation.cpp`, `.METRICS` (R) and `_METRICS` (Python).

**New Configuration Parameter:** `rk_params_t`, `rk_params_init`, `init_calib_state`, `C_rk_calibrate` and its registered argument count, `_bindings.cpp`, both `harvest()` functions, `.rk_args` in `tests/testthat/helper-gh1-fixtures.R`.

**New Utility:** shared: `src/calib_dispatch.hpp`, `src/lbw_math.hpp`, `src/calib_linalg.cpp`. Cell-table code: `src/cell_table.hpp`.

## Special Directories

- `tests/testthat/fixtures/`: committed reference data. `.Rbuildignore` leaves it out of the R tarball.
- `benchmarks/results/`: committed CSV results that `test_published_numbers.py` compares with `docs/performance.md`.
- `benchmarks/stepstone_fulldata_bench_data.parquet`: survey respondents. Git ignores it. Never publish it.
- `.beads/`: issue tracker data (`bd`), which Git ignores.
- `python/.venv/`: uv-managed, not committed.

---

*Structure analysis: 2026-12-23*
