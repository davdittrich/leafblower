<!-- refreshed: 2026-12-23 -->
# Architecture

**Analysis Date:** 2026-12-23

## System Overview

```text
  R: harvest()  (R/harvest.R)          Python: harvest()  (python/leafblower/_harvest.py)
        │                                      │
  C_rk_calibrate  (src/r_bridge.cpp)     calibrate  (python/leafblower/_bindings.cpp)
        │                                      │
        └──────────────┬───────────────────────┘
                       ▼          C callers: rk_calibrate  (src/leafblower.h)
             lbw::calibrate()  (src/c_api.cpp)  ◄──────────────┘
        check inputs, scale weights, build one cell table
                       ▼
             lbw::dispatch_solver()  (src/calib_dispatch.hpp)   AUTO goes to auto_solve()
                       ▼
   oris  raking  sinkhorn  greenkhorn  greg  chebyshev  logit  newton_kl
                       ▼
             BestExit / return_best  (src/calib_dispatch.hpp)
```

`CLAUDE.md` holds the architecture rules. This file does not replace them.

## Component Responsibilities

| Component | Responsibility | File |
|-----------|----------------|------|
| Public C API | `rk_calibrate`, `rk_design_effect`, `rk_params_init`, `rk_result_init` | `src/leafblower.h`, `src/c_api.cpp` |
| Shared path of both bridges | `lbw::calibrate()`: checks, cell table, dispatch, result text | `src/c_api.cpp` |
| R bridge | SEXP conversion, interrupt and log callbacks, test-only probes | `src/r_bridge.cpp` |
| Python bridge | NumPy conversion, GIL release, AVX2 check at import | `python/leafblower/_bindings.cpp` |
| Dispatch and shared helpers | Metrics, stop rules, box projection, best iterate, exit, AUTO | `src/calib_dispatch.hpp` |
| Input validation | `validate_calibrate_inputs` | `src/validation.cpp` |
| Pre-entry check of the cell boxes | `calib_validate_preentry`, `sum_n_slack` | `src/calib_validate.cpp`, `src/calib_validate.hpp` |
| Cell table | One cell per distinct category tuple; `RowBounds` for unit mode | `src/cell_table.cpp`, `src/cell_table.hpp` |
| Linear algebra | `MarginGroups`, Cholesky, QR | `src/calib_linalg.cpp`, `src/calib_linalg.hpp` |
| Math kernels | Vector log and exp, cancellation-free helpers | `src/lbw_math.hpp` |
| Dual sweeps | Margin steps of oris under the caps | `src/dual_sweep.hpp` |
| Anderson acceleration | Used by greenkhorn | `src/sraa.hpp` |
| Design effect | Kish (1965) and Henry-Valliant (2015) | `src/design_effect.cpp` |

## Pattern Overview

**Overall:** one C++17 core with two thin bridges, one dispatch function and a shared exit for every solver.

**Key Characteristics:**
- Eight solvers plus AUTO. `rk_algorithm_t` slots 2, 7 and 8 stay reserved; `lbw::kAlgNames` (`src/types.hpp`) is the one name table.
- Every solver result embeds `CalibResult base` (`src/types.hpp`).
- The solve does not depend on the scale of the design weights: `lbw::calibrate` scales them to sum n.
- Two bounds modes: `RK_BOUNDS_CELL` (default, bounds the cell mean) and `RK_BOUNDS_UNIT` (strict cap per row).
- One cell table per run (`CalibState::cells`), shared by all solvers of that run.

## Layers

**C API Layer:**
- `src/leafblower.h` is the public header.
- `rk_params_t` holds the bounds, the step cap `inner_max_iter` and the tolerances.
- It also holds the method options (`algorithm`, `bounds_mode`, `scheduler`, `accelerate`, `ridge_lambda`).
- The stop rule is `metric`, `rule` and `stop_when`; `poll_fn` is the interrupt callback.
- `rk_result_t` holds status, message, quality metrics of the returned weights, `design_effect` and `effective_observations`.

**R Bridge Layer:**
- `C_rk_calibrate` keeps every C++ object in `run_core`, because `Rf_error` jumps over destructors.
- `R_UnwindProtect` handles jumps out of the log and interrupt calls.
- `harvest()` in `R/harvest.R` matches level names to category IDs, parses `convergence`, and turns the status into a warning or an error.

**Python Binding Layer:**
- `_harvest.py` mirrors `R/harvest.R`. `_bindings.cpp` calls `lbw::calibrate()`.

**Algorithm Dispatch Layer:**
- `dispatch_solver` sets `default_metric(alg)`, runs the solver, then `check_returned_weights`.
- `auto_solve` runs oris, then newton_kl when oris ends with status 1, 4 or 6 and can still improve. It keeps the second run only when that run is usable and better.
- chebyshev starts from a short oris run.

**Solver Layer:**
- Each solver is `src/<name>.cpp` plus `<name>.hpp` in namespace `lbw`.
- oris is split: hot loop in `oris.cpp`, cold code in `oris_finalize.cpp` and `oris_trajectory.cpp`.

## Data Flow

### Primary Solver Path

1. `harvest()` builds 0-based category IDs (-1 for a missing value) and target shares.
2. The bridge fills `rk_params_t` and calls `lbw::calibrate()`.
3. `validate_calibrate_inputs` rejects bad input.
4. `targets_over_sum`, `normalize_to_sum_n` and `build_cell_table` prepare the problem. A positive target without design weight gives `RK_ERR_INFEAS`.
5. `init_calib_state` and `dispatch_solver` run the solver.
6. The solver offers candidates to `BestExit`. `return_best` scales to n, applies the bounds (`bound_cell_mass`) and expands cells to rows.
7. `regate_on_selected_metric` sets the status from the returned weights (oris classifies in `oris_finalize`).
8. `pack_dispatch_result_c` and `weight_quality` fill `rk_result_t`.

### Algorithm Selection (AUTO Routing)

`method="auto"` runs `auto_solve`. There is no size threshold. The R and Python default method is `oris`; the C default is `RK_ALG_AUTO`.

### Convergence Check Flow

`check_convergence` reads the metric with `select_metric` and applies `apply_rule` (threshold, improvement or plateau) and `absolute_tol`. `stop_when` selects ANY or ALL. A sweep method does not stop on a history rule while `still_moving` holds.

## Key Abstractions

- `CalibState`: the input of every solver (`src/types.hpp`).
- `CalibResult`, `DispatchResult`: the shared result fields.
- `CellTable`: `cell_of`, `n_per_cell`, `g_per_cell`, `has_na`, `mass`.
- `BestExit`: the one best-iterate rule and exit.

## Entry Points

- C: `rk_calibrate`, `rk_design_effect`.
- R: `harvest`, `diagnose_weights`, `design_effect`, `effective_sample_size`, `get_current_miss`, `weighted_pct` (`NAMESPACE`).
- Python: `harvest`, `diagnose_weights`, `design_effect`, `effective_sample_size` (`python/leafblower/__init__.py`).

## Architectural Constraints

- The core starts no threads of its own. It uses `#pragma omp simd` hints only. BLAS can use threads; see `README.md`.
- At most 64 margins (`K_MAX`).
- At most 2048 categories (`kNCatsTotalMax`), except in oris and raking, which factor no matrix.
- No LTO. Keep hot code in the translation unit of its caller.
- A missing category does not count: a target is a share of the non-missing weight of its margin (`margin_total` and related helpers).
- No cancellation in variance, KL or covariance terms.

## Anti-Patterns

- A second copy of a shared rule in a solver. Put it in `calib_dispatch.hpp`.
- A per-method branch in `r_bridge.cpp`. `python/leafblower/test_single_dispatch_site.py` guards this.
- A scale of the weights after the bounds step. It breaks `bounds_mode="unit"`.
- Best-iterate choice on a proxy such as `errRp` in place of `select_metric`.

## Error Handling

Status codes (`src/leafblower.h`):

| Code | Meaning |
|------|---------|
| 0 `RK_OK` | criterion met |
| 1 `RK_ERR_NOCONV` | numerical failure or rejected result |
| 2 `RK_ERR_INFEAS` | infeasible problem, or returned total is not n |
| 3 `RK_ERR_BADARG` | invalid argument |
| 4 `RK_ERR_BUDGET` | `max_iterations` spent |
| 5 `RK_ERR_STALL` | stopped early without progress |
| 6 `RK_ERR_BEST_REACHED` | oris: best candidate, misses the tolerance |
| 7 `RK_ERR_INTERRUPTED` | `poll_fn` asked for a stop |

`pack_dispatch_result_c` owns the message text. `harvest()` warns on 1, 4, 5, 6 and stops on 2 and 3. No C++ exception crosses a bridge.

## Cross-Cutting Concerns

**Logging:** `log_fn` callback, else `REprintf` or `stderr` (`CalibState::log`).

**Interrupts:** `CalibState::poll` throws `Interrupted`; only `lbw::calibrate` catches it.

**Validation:** `src/validation.cpp` for arguments, `src/calib_validate.cpp` for cell boxes.

---

*Architecture analysis: 2026-12-23*
