# Technology Stack

**Analysis Date:** 2026-12-23

## Languages

**Primary:**
- C++17: core (`src/`)
- R: package (`R/`)
- Python: package (`python/leafblower/`)

**Secondary:**
- C: public header `src/leafblower.h`
- Shell: `configure`, `configure.win`, `cleanup`

## Runtime

**Environment:**
- R >= 4.0.0 (`DESCRIPTION`)
- Python >= 3.9; wheels for 3.9 to 3.15 (`python/pyproject.toml`)
- C++17 compiler

**Package Manager:**
- R: `R CMD INSTALL --preclean .`
- Python: uv. No lockfile is committed.

## Frameworks

**Core:** none beyond the C++ standard library. pybind11 >= 2.11 for Python.

**Build/Dev:** `R CMD`; CMake >= 3.18 with scikit-build-core >= 0.8; cibuildwheel for wheels.

**Testing:** testthat >= 3.0.0; pytest.

## Key Dependencies

**Critical:** LAPACK and BLAS (`src/calib_linalg.cpp`: `dsyrk`, `dpotrf`, `dpotrs` among others).

**Python Layer:** numpy >= 1.21, pandas >= 1.3.

**R Layer:** `stats`. Suggests: testthat, bench, survey, PracTools, arrow, callr, jsonlite, withr.

**Optional:** glibc libmvec on x86_64 (AVX2 vector log and exp in `src/lbw_math.hpp`); else scalar code.

## Configuration

**Environment:** `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS` set to 1 for deterministic tests and parity.

**Build:**
- `configure` requires C++17, probes `-fopenmp-simd` and libmvec, writes `src/lbw_config.h` (`LBW_HAS_GLIBC_MVEC`) and `src/Makevars` from `src/Makevars.in`.
- `configure.win` runs no probes and sets `LBW_HAS_GLIBC_MVEC` to 0.
- R sets no `-O` level. A user sets it in `~/.R/Makevars`.
- `python/CMakeLists.txt` probes libmvec itself, writes its own `lbw_config.h`, sets `-O3`, and adds `-mavx2` to the core sources only when the probe passes.
- The wheel excludes `test_*.py`; the sdist vendors `../src`.

## Platform Requirements

**Development:** C++17 compiler, LAPACK/BLAS development files, R, Python, CMake.

**Production:** a local library; no server. x86_64 builds with libmvec need a CPU with AVX2. The Python module reports this at import.

## Special Notes

- No LTO.
- Both builds check for features on the build machine, so a binary depends on that machine (see `CONCERNS.md`).
- Version is kept by hand in `DESCRIPTION` and `python/pyproject.toml`; `test_version_sync.py` compares them.

---

*Stack analysis: 2026-12-23*
