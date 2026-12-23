The project's philosophy is SOTA + cutting edge + absolute statistical correctness, proven if possible, being the most efficient and fastest.
Do: numeric stability.
Stop: cancelations.

# Project Instructions for AI Agents

This file provides instructions and context for AI coding agents working on this project.

<!-- BEGIN BEADS INTEGRATION v:1 profile:minimal hash:ca08a54f -->
## Beads Issue Tracker

This project uses **bd (beads)** for issue tracking. Run `bd prime` to see full workflow context and commands.

### Quick Reference

```bash
bd ready              # Find available work
bd show <id>          # View issue details
bd update <id> --claim  # Claim work
bd close <id>         # Complete work
```

### Rules

- Use `bd` for ALL task tracking — do NOT use TodoWrite, TaskCreate, or markdown TODO lists
- Run `bd prime` for detailed command reference and session close protocol
- Use `bd remember` for persistent knowledge — do NOT use MEMORY.md files

## Session Completion

**When ending a work session**, complete the steps below. This project has a GitHub remote (origin). Work is complete when committed locally and all quality gates pass. Push (git or bd dolt push) only when the owner asks.

**MANDATORY WORKFLOW:**

1. **File issues for remaining work** - Create issues for anything that needs follow-up
2. **Run quality gates** (if code changed) - Tests, linters, builds
3. **Update issue status** - Close finished work, update in-progress items
4. **Commit locally** - Atomic per-ticket commits with explicit pathspec (`git commit <path1> <path2> -m ...`) to keep `.beads/issues.jsonl` and stray build artifacts out of the commit. Push only when the owner asks.
5. **Clean up** - Clear stashes; remove stray build artifacts (e.g. a regenerated `man/dot-*.Rd`)
6. **Verify** - All changes committed locally; working tree clean
7. **Hand off** - Provide context for next session

**CRITICAL RULES:**
- Complete = committed locally + quality gates green. Push only when the owner asks. A tag push publishes to PyPI. `benchmarks/stepstone_fulldata_bench_data.parquet` holds survey respondents and must never be public.
- Commit with explicit pathspec, NEVER `git add -A` (a bd/graphify hook re-stages `.beads/issues.jsonl` into the index; pathspec commits only the named paths).
- When two tickets touch one file, split-commit (reverse one ticket's edits to a backup, commit the other, restore, commit the first).
<!-- END BEADS INTEGRATION -->


## Build & Test

```bash
R CMD INSTALL --preclean .                     # R build gate — use this, NOT devtools::install
Rscript -e "devtools::test()"                  # R tests (testthat v3)
cd python && uv pip install -e . --reinstall-package leafblower   # venv is uv-managed — NO pip
cd python && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python -m pytest  # parity (rtol=1e-6); bare python/pytest loads a STALE ~/.local shadow .so
```

**Definition of Done:** R tests pass + Python parity tests pass + stepstone benchmark shows no regression.

## Architecture

- Single C++17 core (`src/`). C API in `leafblower.h`. R bridge in `r_bridge.cpp`. Python via scikit-build + CMake.
- `calib_dispatch.hpp` = canonical home for shared solver helpers. Do NOT add shared logic to individual solver files. CellTable-specific helpers → `cell_table.hpp`. Both use `lbw` namespace.
- `CalibResult` fields live at `res.base.*` (not `res.*`) since ztid.4 — direct field access breaks silently.
- Algorithm slots 2, 7 and 8 are reserved (LBFGSB, GRAKE and oris_soft removed). Do not reuse them in the `rk_algorithm_t` enum.
- **R build sets no `-O` optimization level** of its own (`configure` and `Makevars.in` both note this intentionally): R supplies the user/site `-O` via `$(CXXFLAGS)` in `$(ALL_CXXFLAGS)`. CRAN portability check (`tools:::.check_make_vars`) rejects `-O` flags in `PKG_CXXFLAGS`, so a user wanting `-O3` sets it in `~/.R/Makevars`. The Python build has no such constraint and hard-sets `-O3` unconditionally (`target_compile_options` in `python/CMakeLists.txt`) — this asymmetry is deliberate and documented, not equalized (phase-02 SC2, `leafblower-qzto`); R↔Python parity tests (`python/leafblower/test_solver_parity.py`) treat their tolerances as the bound on how much it may move a result.
- **Two build sites for `src/*.cpp`:** R auto-globs `src/*.cpp` (the `PKG_SOURCES` list in `Makevars.in` is decorative — R ignores it). The Python build does NOT glob: `python/CMakeLists.txt` has an explicit `CORE_SOURCES` list. A new `src/*.cpp` MUST be added to `CORE_SOURCES` or the pybind11 link fails with undefined symbols.
- **No LTO** (`-flto` absent from `configure`/`Makevars`). A TU split only stays perf-neutral if HOT code (per-iteration loops, `static inline` kernels) stays co-located with its caller — cross-TU calls don't inline. Move only COLD (once-per-solve) code to new TUs. `oris.cpp` is split this way (`oris_finalize.cpp`, `oris_trajectory.cpp`, `oris_internal.hpp`); the hot `oris_solve` stays in `oris.cpp`; its per-sweep kernels are inline in `src/dual_sweep.hpp`.

## Conventions & Footguns

**Adding a new solver — all 8 steps required:**
1. `src/<name>.cpp` + `src/<name>.hpp` in `lbw` namespace — add the `.cpp` to `python/CMakeLists.txt` `CORE_SOURCES` (R auto-globs; Python does NOT)
2. Add enum value to `rk_algorithm_t` in `leafblower.h`
3. Wire shared helpers through `calib_dispatch.hpp`
4. R wrapper function + roxygen2 docs
5. Python binding
6. R test fixture (`.rds`)
7. Python parity test in `python/leafblower/test_*_parity.py` (e.g. `test_solver_parity.py`)
8. Benchmark fixture for stepstone regression gate

- **Version sync:** bump `DESCRIPTION` AND `python/pyproject.toml` manually — `python/leafblower/test_version_sync.py` fails when they differ.
- **`docs/` is an OKF v0.3 bundle:** each page has frontmatter (`type`, `title`, `description`). A new page also needs a line in the `index.md` of its directory.
- **Output weights:** `lbw::return_best` is the exit of every solver. One scale to n, THEN `bound_cell_mass` in both bounds modes, THEN `expand_obs` (cell) or the fill per cell (unit). `dispatch_solver` checks the total within `sum_n_slack`; otherwise status 2. FORBIDDEN: a scale after the bounds step. A total below `kMinSafeTotalWeight` stays unscaled and stops with status 2. Non-finite weights end with status 1 (`check_returned_weights`).
- **Missing rows:** a target is a share of the non-missing weight of its margin. Only `margin_total`, `named_mass`, `row_multipliers`, `normal_rows` and `targets_over_sum` (`calib_dispatch.hpp`) apply this rule.
- **`bounds_mode`:** `"cell"` = cell-aggregate (default). `"unit"` = a strict cap per row, applied inside the loop of every solver.
- Best iterate: every solver offers its candidates to `BestExit` (`calib_dispatch.hpp`), which scores them with `select_metric(metric, cm)`, NOT the `errRp` fast proxy. Bug has been re-introduced twice.
- `oris` returns the best sweep by the selected metric. Status 6 = best reached; it never returns 5.
- Do NOT "fix" these formulas. chebyshev corrector: the target of each pair is `sigma mu - ds_aff dy_aff`, and both corrector terms are scaled by `min(ap, ad)` of the first step. oris: the guard in `dual_move` tests the slope of the dual at the far end; a difference of two dual values cancels. Verify a claim against the generator before touching solver math.
- **`design_weights=`** is the `harvest()` argument for per-observation design weights (the `d_i` in `Z=Σ d_i exp(u_i)`). `weights=` stops with an error.
- **Deterministic tests/parity require single-thread BLAS:** export `OMP_NUM_THREADS`/`OPENBLAS_NUM_THREADS`/`MKL_NUM_THREADS`=1 TOGETHER (in Python, before `import numpy`), else R↔Python parity and benchmarks drift.
- **No cancellations (project philosophy):** compute variances/covariances cancellation-free — e.g. the diagonal `p(1-p)` as `p*(1-p)`, NOT `p - p*p`. Exclude zero-design-weight rows from LSE sums (a `0*inf` on a divergent shift).
- **Module-side file writes MUST use C stdio** (`fopen`/`fprintf`/`fclose`), NOT `std::ofstream`/`iostream`. If a toolchain links libstdc++ statically into the Python `_leafblower.so`, C++ stream I/O from the module SIGSEGVs in `std::codecvt do_unshift` (`oris_trajectory.cpp write_trajectory_csv`, leafblower-9nuo). The current wheels link it dynamically.

# Metaswarm

Configured via `/metaswarm:setup` (profile: `.metaswarm/project-profile.json`). Minimal scaffolding — the repo's existing `CLAUDE.md`, `.beads` and `model-routing` conventions remain authoritative.

- **Quality gate is BEHAVIORAL, not line-coverage.** The orchestrated-execution VALIDATE phase reads `.coverage-thresholds.json` → `enforcement.command`, which runs the real Definition of Done: `R CMD INSTALL --preclean .` + R testthat (0 FAIL) + Python `pytest` (0 FAIL), single-thread BLAS. Stepstone no-regression is opt-in via `LBW_BENCH_GATE=1` (heavy, local-only). Do NOT add a `--cov-fail-under` gate — no `covr`/`pytest-cov` is wired and it would only cover the Python layer.
- **External tools:** `.metaswarm/external-tools.yaml` — `gemini` enabled (CLI present), `codex` disabled. Delegated implementer = Gemini, consistent with the `model-routing` skill (Tier-2 → Gemini, Tier-3 → Opus; route web research to `agy-delegate`).
- **Orchestrated execution:** the 4-phase loop (implement → orchestrator independently validates → FRESH adversarial reviewer → commit) is the standing methodology; pair with `planning-with-beads` for 3+-file work. Commit with explicit pathspec to avoid `.beads/issues.jsonl` hook-leak; push only when the owner asks.
