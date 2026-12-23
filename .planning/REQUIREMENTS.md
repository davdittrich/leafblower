# Requirements: leafblower

**Defined:** 2026-08-15 (derived from `.planning/intel/requirements.md`, which extracted them
from the single PRD `tasks/prd-leafblower-core.md`, Draft v3, 2026-04-18)
**Core Value:** Calibrated weights that are numerically correct, bound-respecting, and
identical from R and from Python.

## How to read this file

**This is a brownfield project.** Requirements are recorded with their **current status
against the shipped code**, not as work to be scheduled. Only requirements with a residual
gap map to a roadmap phase.

IDs keep the PRD's own `US-xxx` identifiers because the 32-document SPEC corpus cites them
verbatim (`2026-04-23-ieppa-faithful-design.md` §3.1/§4.3/§10 cite "PRD § US-001 AC",
"§ US-005", "§ US-005b"). No new numbering scheme is introduced. Defects are referenced by
their existing **beads** ticket ID — `bd` is the authoritative task tracker.

Status values: `Implemented` · `Partial` · `Superseded` · `Withdrawn`

## v1 Requirements

### Compatibility surface

- [x] **US-001**: An R survey analyst replaces `library(autumn)` with `library(leafblower)`
      and calls `harvest(data, target)` identically, with no other script change.
      *Status: **Implemented**.* All 7 autumn functions exported (`NAMESPACE`); the
      honour / silently-ignore / deprecate parameter matrix is in `R/harvest.R`; FR-30…FR-35
      shipped. The `rake`/`nrake`/`nr` synonyms — which the PRD mapped to the now-removed
      `lbfgsb` — have live destinations: `rake`/`nrake` → `raking`, `nr` → `newton_kl`,
      both with a named warning (`harvest()` in `R/harvest.R`). The `auto_collapse` /
      `add_na_proportion` acceptance criterion ("raises an informative error") is stale —
      both have since shipped, which is superseded scope, not a violated requirement.

- [x] **US-009**: `diagnose_weights()`, `design_effect()` (Kish 1992 and Henry & Valliant
      2015), `effective_sample_size()`, `get_current_miss()`, `weighted_pct()` behave as in
      `autumn`; R implementations are pure R.
      *Status: **Implemented**.* `R/diagnose_weights.R`, `R/design_effect.R`,
      `R/current_miss.R`, `R/weighted_pct.R` + Python equivalents.

### Bounds and numerics

- [x] **US-002**: A survey methodologist specifies `min_weight` so calibrated weights never
      fall below a floor. The package's headline addition over `autumn`.
      *Status: **Implemented**.* `rk_params_t.min_weight`, R and Python surfaces,
      `min_weight >= max_weight` → `RK_ERR_BADARG`. The AC "`min_weight > 0` forces iEPPA"
      is superseded — every solver applies the bounds.

- [x] **US-005**: Capacity-constrained solver with cell-compressed `O(M_cell·K)` inner
      cost: sort-based cell table, log-space Sinkhorn factors with the 700 clip, capacity
      clamp `X[c] = clamp(X̃[c]·W[c], L_c, U_c)`, `errRp < tol_abs` convergence, the
      `S_j < 1e-15·W` empty-category test, NA/OOV skip, and the every-inner-step bounds
      **invariant**.
      *Status: **Implemented** as `oris` (`src/oris.cpp`, enum value 1 unchanged).*
      FR-11 / FR-12 / FR-14 (the outer entropic-proximal-point loop) are **historical**: not
      implemented, mathematically inert at `C = 0`, and the stated reason for the
      `ieppa` → `oris` rename. Citing arXiv:2011.14312 over-claims.

- [x] **US-005b**: `method="raking"` provides classical cyclic IPF with box and hyperplane
      projection as an alternative to ORIS; `RK_ALG_RAKING` in the enum; pre-rev2 tests act
      as a regression guard.
      *Status: **Implemented**.* Projection geometry moved from additive Boyle-Dykstra to
      multiplicative KL-Bregman Dykstra at cell level
      (`2026-04-27-raking-bregman-dykstra-design.md`); existence and routing unaffected.

### Engine contract

- [x] **US-004**: A stable C API (`leafblower.h`) lets any language with C FFI call the
      engine without duplicating algorithm code — **both the R `.Call()` bridge and the
      Python pybind11 module route through the same shared dispatch table.**
      *Status: **Implemented** (leafblower-rywn, closed; Phase 2 plans 01-08 — SC1 now defended by `test_single_dispatch_site.py`).* FR-1…FR-10 shipped: C99-valid header, the full FR-4 validation
      set checked before any weight is modified, `snprintf`-only messages, the `log_fn` /
      Python GIL trampoline contract, caller-owned memory, reentrancy, and the
      `max_error` reporting formula. Base status codes are EXTENDED (not replaced) by
      `RK_ERR_BUDGET=4` / `RK_ERR_STALL=5`.
      **The one-symbol clause is satisfied via a shared dispatch table, not a literal shared
      `rk_calibrate()` call** — a deliberate architectural decision recorded during Phase 2
      research: `rk_result_t` (the C-ABI struct `rk_calibrate()` fills) is missing 4 fields
      R's `harvest()` result exposes and existing tests assert on (`n_projected_dims`,
      `lm_mu_final`, `sraa_demoted`, `convergence_stall_kind`), so a literal shared-symbol
      call would silently drop them. Since then the shared path grew: `lbw::calibrate()`
      (`src/c_api.cpp`) validates, scales, solves and checks a run for both bridges and for
      `rk_calibrate()`. It calls `lbw::dispatch_solver()` or, for `auto`, `lbw::auto_solve()`
      (`src/calib_dispatch.hpp`). Each bridge only turns the result into its own output.

- [x] **US-008**: A Python survey analyst calls `leafblower.harvest(df, targets)` with a
      pandas DataFrame over the same compiled core as R.
      *Status: **Implemented** (Phase 5, 05-04/05-05).* FR-36…FR-40 shipped, including the
      copy-never-view contract, the `float64` + C-contiguity enforcement, and the
      `convergence` dict semantics. `.github/workflows/python-wheels.yml` ran for real on
      GitHub Actions (`https://github.com/davdittrich/leafblower/actions/runs/31908234870`):
      wheels build, pass `twine check`, and `import leafblower; leafblower.harvest` succeeds
      after installing into a clean environment on `ubuntu-latest` (manylinux) and `macos-14`
      (arm64), across Python 3.9–3.13. **Residual, stated honestly:** the `macos-13` (x86_64
      macOS) runner never scheduled across 25+ minutes on every CI run on this account (a
      GitHub-side Intel-macOS-runner phase-out, not a package defect) and was dropped from
      the matrix — x86_64 macOS wheel coverage is unproven by CI, though the underlying
      build/repair mechanics were proven once locally without Docker in 05-04. US-008's PRD
      text does not name a specific macOS architecture, so this residual does not block
      closing US-008, but it is the one platform this phase cannot claim to have proven.
      *Note:* FR-38's stated mechanism (CMake EXCLUDES `r_bridge.cpp`) is the inverse of the
      live one (CMake does not glob; `CORE_SOURCES` is an explicit include list). Same
      outcome, different mechanism.

### Performance

- [ ] **US-003**: 1M+ observations across 20+ margins calibrate in under 30 seconds,
      single-threaded, so a census microsimulation researcher can iterate on synthetic
      population models. `verbose = 1` prints the selected algorithm and routing reason.
      *Status: **Partial**.* `verbose = 1` reports the method and the retry of `auto`. The time
      budget holds on every measured shape (`docs/performance.md`): `oris` takes 1.0039 s on
      1,582,732 rows with 9 margins and 1.1451 s on 500,000 rows with 20 margins. No stored
      measurement combines 1M+ rows with 20+ margins, as the PRD states it. The composite gate
      "<30 s AND <1e-6" was dropped (`leafblower-kk1.20.4`): on 20 uniform-random margins every
      row is its own cell (`m_cell/n = 1.0000`), and `oris` ends at a max error of 6.995e-04.
      `docs/performance.md` § Known limit gives the reason. Artefacts:
      `benchmarks/oris_vs_competitors.R` (measurement) and the `honest gate:` block of
      `tests/testthat/test-bench-gate.R` (regression gate, `LBW_BENCH_GATE=1`).

### Distribution

- [x] **US-010**: leafblower is distributable on CRAN and PyPI so users install it with
      `install.packages()` and `pip install`.
      *Status: **Implemented** (Phase 5, 05-01 through 05-05).*
      Shipped: `configure` with C++17→C++14 fallback, no vendored dependency > 5 MB,
      `pyproject.toml` on scikit-build-core, a hygiene-clean git tree (11 tracked strays +
      120-file `leafblower.Rcheck/` removed, `leafblower-l6h0` closed), `cran-comments.md`
      (exists, documents the real CI result), a wheel that builds and passes `twine check`
      on CI (`leafblower-kk1.24.3` closed in substance), and a version-sync regression test
      (`python/leafblower/test_version_sync.py`) catching `DESCRIPTION`/`pyproject.toml`
      drift automatically rather than by hand. `R CMD check --as-cran` ran for real on
      GitHub Actions (`https://github.com/davdittrich/leafblower/actions/runs/31908234869`):
      0 errors, 0 warnings, 2 NOTEs, both explained in `cran-comments.md`. **Residual, stated
      honestly:** x86_64-macOS (`macos-13`) wheel coverage is unproven by CI (see US-008);
      this repository is a GitHub + r-universe intermediate release rather than a literal
      CRAN web-form submission (D-05, `cran-comments.md`'s own § Submission type), so
      `install.packages()` from the canonical CRAN mirror specifically is not yet live —
      the check that gates a real CRAN submission (`R CMD check --as-cran`, 0 errors/0
      warnings) is proven, the submission act itself is a separate, later step outside this
      phase's scope.
      The § 7 `PKG_CXXFLAGS ... -O3` statement is superseded — the R build sets no `-O`
      level by design; only `python/CMakeLists.txt` sets `-O3`.

### Project-level acceptance (PRD § 11 KPI table)

- [x] **KPI-01**: R API compat — all 7 autumn functions present. *Measured by `R CMD check`
      + `test-harvest.R`.* **Implemented.**
- [x] **KPI-02**: Weight bound enforcement — `max(w) <= max_weight` and
      `min(w) >= min_weight` within 1e-10, **over 50 random datasets**, by a property-based
      test. **Implemented** (Phase 1): `tests/testthat/test-bound-property.R` runs 50 fixed
      datasets with every solver.
- [x] **KPI-03**: Convergence — `max_k max_j |Σw·1[g_k=j]/Σw − τ_j^(k)| < 1e-6` at reported
      convergence. **Implemented** (`check_convergence`, `src/calib_dispatch.hpp`).
- [ ] **KPI-04**: Large-scale — 1M rows, 20 margins, `max_weight = 3`, < 30 s.
      *Status: **Partial**.* See US-003 for the numbers and the artefacts: both measured
      shapes stay far below 30 s, but none has 1M rows and 20 margins together.
- [x] **KPI-05**: CRAN check — 0 errors, 0 warnings, via `R CMD check --as-cran`.
      **Implemented** (Phase 5, 05-05). Real GitHub Actions run:
      `https://github.com/davdittrich/leafblower/actions/runs/31908234869` — 0 errors, 0
      warnings, 2 NOTEs (`-mavx2` compilation flags, HTML-manual `tidy` absent), both
      explained in `cran-comments.md`.
- [x] **KPI-06**: Python wheel — installs on Linux/macOS, Python 3.9–3.13, via a CI matrix.
      **Implemented** (Phase 5, 05-04/05-05). Real GitHub Actions run:
      `https://github.com/davdittrich/leafblower/actions/runs/31908234870` — wheels build,
      pass `twine check`, import + calibrate cleanly on `ubuntu-latest` (manylinux) and
      `macos-14` (arm64), Python 3.9–3.13. **Residual:** `macos-13` (x86_64 macOS) dropped
      from the matrix — the runner never scheduled across 25+ minutes on every CI run on
      this account (GitHub-side Intel-macOS-runner phase-out); x86_64 macOS coverage is
      unproven by CI, though the wheel-build/repair mechanics were proven locally without
      Docker in 05-04. KPI-06's literal text ("Linux/macOS") does not name an architecture,
      so this residual does not block closing it, but is recorded rather than silently
      generalized away.
- **KPI-07** (scoping statement, not work): performance benchmarks are CI **artifacts, not
      gates** (§ 8); only the phase gates are binding.

## Known Defects (beads-tracked, not PRD-derived)

The defects of the first audit (2026-08-15) are all closed. The live list is `bd list`; the
known weak points of the code are in `.planning/codebase/CONCERNS.md`.

## Superseded / Withdrawn — do NOT plan work for these

| Item | Disposition |
|------|-------------|
| **US-006 and FR-20…FR-28 (L-BFGS-B)** | **WITHDRAWN entirely.** Solver removed; `RK_ALG_LBFGSB = 2` is a permanently reserved hole (`src/leafblower.h:44`). Goes with it: Deville-Särndal link selection, the dual `φ(λ)` formulation, the L-BFGS 2-loop recursion and `lbfgs_m`, the Wolfe line search, the FR-28 final clamp. The Deville-Särndal logit *distance* survives in the separate `logit` solver (`RK_ALG_LOGIT = 10`) — a different solver, not a survival of US-006. |
| **PRD § 6 enum** `AUTO=0, IEPPA=1, LBFGSB=2` | **SUPERSEDED.** This PRD is the ORIGIN of the slot-2 hole. Live enum: AUTO 0, ORIS 1, RAKING 3, SINKHORN 4, CHEBYSHEV 5, GREG 6, GREENKHORN 9, LOGIT 10, NEWTON_KL 11. Values frozen (`77d0614`). Slots 2, 7 and 8 stay holes; any positional `alg_names` table must carry them. |
| **US-007 two-way auto-routing** | **SUPERSEDED**: `auto` runs `oris`, then `newton_kl` when `oris` misses its tolerance, and keeps the better fit (`lbw::auto_solve`). FR-7's "never `RK_ALG_AUTO`" invariant survives; its enumeration of possible values does not. |
| **`grake` (slot 7)** | Removed pre-release, commit `9a67891`. `src/grake.{cpp,hpp}` do not exist. The live `grake_norm` **metric** is unrelated and unaffected. No grake acceptance criterion (A4 included) carries forward. |
| **Epic-K `cp` (slot 12)** | Landed `00a3f10`, reverted `3fac1d6`, same day. Never live. A **withdrawn proposal**, not pending work. Its T1…T8 gates do not carry forward. |
| **US-001 `rake`/`nr` → `lbfgsb`** | **SUPERSEDED**, and already resolved in code with different destinations (see US-001). |
| **US-005 paper-faithfulness (FR-11/12/14)** | **Repudiated.** See US-005. |
| **US-005b additive Boyle-Dykstra geometry** | **SUPERSEDED** by multiplicative KL-Bregman Dykstra at cell level. |
| **PRD § 5 non-goals: SQUAREM, bounded-IPF water-filling, `auto_collapse`, `add_na_proportion`** | **All four have since shipped or been worked.** Superseded *scope*, not violated requirements. CPU-only and single-threaded remain in force. |
| **PRD § 7 `PKG_CXXFLAGS ... -O3`** | **SUPERSEDED** — the R build sets no `-O` level by design. `PKG_SOURCES` in `Makevars.in` is likewise decorative. |
| **PRD § 9 Risks / § 10 Phased Rollout** | Phase 1 is L-BFGS-B and is void; Phases 2–4 describe delivered work. The TDD RED-phase discipline they encode outlives the phase plan and is the project's standing methodology. |
| **`iEPPA` throughout the PRD** | Terminology for the solver now named `oris`. Enum value 1 unchanged. Not a conflict. |
| **PRD § 1 Success Criteria, "Performance — medium ... < 1 s"** | **SUPERSEDED** (Phase 3, 2026-08-15) — written against the withdrawn L-BFGS-B solver and contradicted §11's own `< 2 s` row for the same shape. Live measured figure: `docs/performance.md` (`leafblower_oris` on `medium_100k_5margins`). |
| **PRD § US-006 AC, "converges on: 100K rows, 5 margins within 1 s"** | **SUPERSEDED** (Phase 3, 2026-08-15) — goes with US-006's whole-section withdrawal (L-BFGS-B never implemented, slot 2 permanently reserved); no live solver to measure this acceptance criterion. |
| **PRD § 11 KPI, "L-BFGS-B convergence ... `test-lbfgsb.R` Phase 1 gate"** | **SUPERSEDED** (Phase 3, 2026-08-15) — `test-lbfgsb.R` does not exist. Live artefacts: `benchmarks/oris_vs_competitors.R` and the `honest gate:` assertion in `tests/testthat/test-bench-gate.R`. |

## Traceability

Shipped requirements carry no phase — the work predates this planning layer.

| Requirement | Phase | Status |
|-------------|-------|--------|
| US-001 | — (shipped pre-GSD) | Implemented |
| US-002 | — (shipped pre-GSD) | Implemented |
| US-003 | Phase 3 | Partial |
| US-004 | Phase 2 (residual only) | Implemented |
| US-005 | — (shipped pre-GSD) | Implemented |
| US-005b | — (shipped pre-GSD) | Implemented |
| US-008 | Phase 5 (residual only) | Implemented |
| US-009 | — (shipped pre-GSD) | Implemented |
| US-010 | Phase 5 | Implemented |
| KPI-01 | — (shipped pre-GSD) | Implemented |
| KPI-02 | Phase 1 | Implemented |
| KPI-03 | — (shipped pre-GSD) | Implemented |
| KPI-04 | Phase 3 | Partial |
| KPI-05 | Phase 5 | Implemented |
| KPI-06 | Phase 5 | Implemented |
| US-006, FR-20…FR-28 | — | **Withdrawn** |
| US-007 | — | **Superseded** |

Defect traceability:

| Ticket / defect | Phase |
|-----------------|-------|
| `oris_soft` parity gap, `raking`/`sinkhorn` rule parity, logit tolerance asymmetry | Phase 1 |
| `leafblower-og7d` (testthat edition) | Phase 1 |
| `leafblower-rywn` (P0, dual dispatch) | Phase 2 |
| `leafblower-qzto` (`-O` asymmetry) | Phase 2 |
| Duplicated water-fill, `CORE_SOURCES` sync check | Phase 2 |
| `leafblower-kk1.20.4` (gate reframe) | Phase 3 |
| `leafblower-05ha` (docs/raking.md), `leafblower-x2iq` (slot 7), `weights=` guard | Phase 4 |
| `leafblower-l6h0`, `leafblower-dns3`, `leafblower-kk1.24`, `leafblower-kk1.24.3`, version-sync check | Phase 5 |

**Coverage:**
- v1 requirements: **16** (10 PRD entries, of which the KPI entry is expanded into its 6
  measurable §11 rows)
- Implemented: **14**
- Partial: **2** (US-003 and KPI-04, no measurement with 1M rows and 20 margins)
- Unmapped: **0** ✓
- Withdrawn / superseded, explicitly not planned: **US-006 + FR-20…FR-28, US-007**, plus the
  12 items in the table above

---
*Requirements defined: 2026-08-15 · last updated: 2026-12-23*
*Source: `.planning/intel/requirements.md` · statuses cross-checked against
`.planning/codebase/` and live source*
