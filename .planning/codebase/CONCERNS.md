# Codebase Concerns

**Analysis Date:** 2026-12-23

Each entry was confirmed in the source on this date. Open work is in `bd list --status=open` and `bd list --status=in_progress`.

## Tech Debt

**Two wrapper layers:**
- Issue: level matching, `convergence` parsing, NA pinning and rare-category collapse exist in R and again in Python.
- Files: `R/harvest.R` (`.level_ids`, `parse_convergence`, `.pin_missing`, `.collapse_rare`), `python/leafblower/_harvest.py`.
- Impact: every change needs two edits; only parity tests find a difference.
- Fix approach: move a rule into the core when it does not need the host language.

## Known Bugs

None confirmed in this audit. This is not a search for bugs.

## Security Considerations

No network or credential surface. The publish job uses trusted publishing, not a stored token (`.github/workflows/python-wheels.yml`).

**Publish does not wait for the R check:**
- Files: `.github/workflows/python-wheels.yml` (`publish-to-pypi` needs `python-wheels` and `build-sdist` only).
- Impact: a tag can publish while `r-check` fails (`leafblower-ited`).

## Performance Bottlenecks

None confirmed by measurement in this audit. Measured times are in `docs/performance.md`.

## Fragile Areas

**Binaries depend on the build machine:**
- Files: `configure` (libmvec probe, then `-mavx2`), `python/CMakeLists.txt` (`check_cxx_source_runs`), `python/leafblower/_bindings.cpp` (`PYBIND11_MODULE`), `src/r_bridge.cpp` (`R_init_leafblower`).
- Why fragile: the probe runs on the build host. The Python module stops at import on a CPU without AVX2. The R package has no such check, so an R binary built with AVX2 can crash on an older CPU.
- Safe modification: keep any new instruction-set code behind a runtime check in both builds.

**Exit order:**
- Files: `src/calib_dispatch.hpp` (`return_best`, `finalize_weights_buf`, `bound_cell_mass`).
- Why fragile: scale to n, then bounds, then one expansion. A later scale breaks the bounds.
- Test coverage: `test_returned_weights_invariant.py`, `test-returned-total.R`, `test_finalize_weights_sync.py`.

**Best-iterate choice:**
- Files: `src/calib_dispatch.hpp` (`BestExit`).
- Why fragile: it must rank by `select_metric`, not `errRp`. `CLAUDE.md` records that this bug came back twice.

**Formulas that look wrong but are right:**
- Files: `src/chebyshev.cpp` (corrector terms scaled by `std::min(ap, ad)`), `src/dual_sweep.hpp` (`dual_move` tests the slope, not a difference of dual values).
- Safe modification: check the derivation before a change (`CLAUDE.md`).

**Long `.Call` signature:**
- Files: `src/r_bridge.cpp` (`C_rk_calibrate`, positional arguments), `R/harvest.R`.
- Why fragile: a new parameter changes the signature, the registered count and `.rk_args` in the test helper.

**One large header:**
- Files: `src/calib_dispatch.hpp` (1764 lines by `wc -l`).
- Why fragile: it holds metrics, projection, exit and AUTO; a change rebuilds every solver.

## Scaling Limits

- At most 64 margins (`K_MAX`, `src/cell_table.hpp`).
- At most 2048 categories (`kNCatsTotalMax`, `src/calib_validate.hpp`) in every solver but oris and raking (`solver_setup_cells`); dense matrices grow with the square.
- Row counts are `int`.

**Known solver limits** (`shortcut:` comments):
- oris, unit mode (`src/dual_sweep.hpp`): a row far lighter than its cell can leave weights that meet targets and caps but are not the closest ones.
- sinkhorn (`src/sinkhorn.cpp`) and greg (`src/greg.cpp`) treat very light rows or cells as heavier than they are.
- greg with missing rows (`src/greg.hpp`): the infeasible case is not convex, so the result is a local point.
- AUTO with missing rows (`auto_solve`): an oris status 6 is not proven to be the best fit.

## Dependencies at Risk

None confirmed.

## Missing Critical Features

- R binary safety on CPUs without AVX2 (see Fragile Areas, `leafblower-b38w`).

Open tickets on this date:
- `leafblower-v3ux`: publish 0.1.2 to PyPI.
- `leafblower-juc1`: fix the findings of the repository audit. Its children `leafblower-31nh` (pytest on wheels) and `leafblower-347v` (cp314) were not closed. `python/pyproject.toml` already runs pytest and builds cp314.
- `leafblower-2ouc`: benchmark study.

## Test Coverage Gaps

**R against Python in CI:**
- What's not tested: parity tests skip without the installed R package (`python/conftest.py`, `current_r_package`), and `python-wheels.yml` installs no R package.
- Priority: High (`leafblower-kl73`). Run parity locally before a release.

**Platforms:**
- `r-check.yml` has no macOS; `python-wheels.yml` has no Windows.

**Benchmark gate:**
- `test-bench-gate.R` runs only with `LBW_BENCH_GATE=1`; the full-data case needs a private file. CI does not run it.

**Optimization level:**
- The R build uses the user's `-O`; Python uses `-O3`. Parity tolerances bound the difference; other flag sets are untested.

---

*Concerns audit: 2026-12-23*
