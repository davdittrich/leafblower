# Coding Conventions

**Analysis Date:** 2026-12-23

## Naming Patterns

**Files:** snake_case (`oris_trajectory.cpp`, `design_effect.R`, `_harvest.py`).

**Functions:** snake_case in C++, R and Python. `_` prefix for internal Python functions; `.` prefix for many internal R helpers (`.level_ids`).

**Variables:** snake_case; capital letters for cell vectors and matrices (`X`, `D`, `L`, `U`).

**Types and Structures:** PascalCase structs and `enum class` (`CalibResult`, `CalibMetric`). Enum values SCREAMING_SNAKE_CASE. Constants have a `k` prefix (`kMinSafeTotalWeight`).

**Type Hints:** Python signatures use them in part.

## Code Style

**Formatting:** no formatter. C++ and Python use 4 spaces, R uses 2.

**Linting:** none configured.

## Import Organization

**C++:** project and standard headers; `lbw_config.h` comes first where the file needs `LBW_HAS_GLIBC_MVEC` (`raking.cpp`).

**Python:** `from __future__`, standard library, third party, local.

**R:** `NAMESPACE` from roxygen2; `importFrom("stats", "setNames")`.

## Error Handling

**C++:** status codes, no exceptions across a bridge. A failed numerical step sets `base.failed`. Text comes from one owner (`pack_dispatch_result_c`).

**R:** `stop(..., call. = FALSE)` with a `leafblower:` prefix; name the variable, level or argument. Infeasibility has the condition class `leafblower_infeasible`. Non-zero statuses other than 2 are warnings.

**Python:** the same checks and messages as R. Change both together; `test_message_parity.py` compares them.

## Logging

`CalibState::log` uses `log_fn`, else `REprintf` or `fprintf(stderr)`. `verbose` 0 is silent.

## Comments

- A header comment states the method, its proof or reference.
- A comment records why, often with a ticket or finding id (`GH1-F23`).
- A known limit starts with `shortcut:`.
- C++ uses `///` for API notes. R uses roxygen2.

## Function Design

- Pass `CalibState&`; return `<Name>Result` by value; read shared fields at `.base.*`.
- Keep per-iteration kernels next to their caller (no LTO).
- Validate in one place: `validate_calibrate_inputs`.
- Reject an option that a method does not use. Do not drop it silently.

## Module Design

**Exports:** C API in `leafblower.h`; R in `NAMESPACE`; Python in `__all__`.

**Shared Logic Location:** `calib_dispatch.hpp` for solver helpers, `cell_table.hpp` for cell-table helpers. One owner per rule.

**Single Responsibility:** one solver per file.

---

*Convention analysis: 2026-12-23*
