# CRAN comments

## Submission type

This is an intermediate GitHub and r-universe release, not a CRAN web-form
submission. `R CMD check --as-cran` still runs and must pass. Every result
below was read from the log of the named run.

## Test environments for 0.1.2

* **Local**, commit `d16dc35d`: Arch Linux, x86_64, R 4.6.2, g++ 16.2.1,
  `R CMD check --as-cran`: **0 errors, 0 warnings, 3 NOTEs**.
* **GitHub Actions**, commit `765e7bd6`,
  [run 51455299820](https://github.com/davdittrich/leafblower/actions/runs/51455299820),
  R 4.6.2, `R CMD check --as-cran`:
  * Ubuntu 26.04, x86_64, g++ 15.2.0: **0 errors, 0 warnings, 2 NOTEs**.
  * Windows Server, x86_64: **0 errors, 0 warnings, 1 NOTE**.
  * Ubuntu 24.04: the 1441 Python tests pass, with those that compare R and Python.
* **r-universe**, commit `718abb33`, which is older than the release
  (https://davdittrich.r-universe.dev/api/packages/leafblower): each of the
  15 jobs reports `OK`. They cover the source package, Linux (devel, release;
  arm64, x86_64), macOS (release, oldrel; arm64, x86_64), Windows (devel and
  release on arm64 and x86_64, oldrel on x86_64) and WebAssembly.
* **Python wheels**, commit `765e7bd6`,
  [run 51455299837](https://github.com/davdittrich/leafblower/actions/runs/51455299837):
  the wheels for Python 3.9 to 3.15 build on Ubuntu (x86_64) and `macos-15`
  (arm64), and each passes the Python tests. No CI job builds a wheel for macOS
  on x86_64.

Commit `765e7bd6` differs from `d16dc35d` only in a workflow file.

## R CMD check results

All packages in `Suggests` are installed in the local and the GitHub Actions
checks (PracTools 1.8, survey 4.5, arrow 26.0.1.1), and no setting lowers the
requirement for them. The test results are:

```
Local:            [ FAIL 0 | WARN 83 | SKIP 21 | PASS 9618 ]
Ubuntu, Windows:  [ FAIL 0 | WARN 83 | SKIP 18 | PASS 9685 ]
```

The skipped tests need files that the package does not contain or an opt-in
benchmark setting. The local run also skips 9 tests that are off on CRAN. None is skipped because a package is missing.

* NOTE (CRAN incoming feasibility, local only): `New submission`. The package
  is not on CRAN. The GitHub Actions check does not run this step.
* NOTE (compilation flags used, local and Ubuntu): `-mavx2`. `configure` adds
  it only if the compiler accepts it; see "Notes on build configuration". The
  local run also lists `-march=native`, from a personal `~/.R/Makevars`.
* NOTE (HTML version of manual, all three): `package 'V8' unavailable`; on
  Ubuntu also `no command 'tidy' found`. These tools only validate the HTML
  manual. The PDF manual check is `OK` in all three.

## Notes on build configuration

R and Python intentionally build with different optimization flags. From
`src/Makevars.in`:

> `-O3` is intentionally NOT set: R supplies the user/site `-O` level via
> `$(CXXFLAGS)` in `$(ALL_CXXFLAGS)`; a user wanting `-O3` sets it in
> `~/.R/Makevars`.

R's own build-supplied `$(LAPACK_LIBS)` and `$(BLAS_LIBS)` (`src/Makevars.in`
line 16, `PKG_LIBS = @MVEC_LIBS@ $(LAPACK_LIBS) $(BLAS_LIBS) $(FLIBS)`)
link against whatever LAPACK/BLAS R itself was configured against, so no
extra `SystemRequirements:` entry is needed on the R side. The Python build
has no such constraint and is a hard dependency instead
(`python/CMakeLists.txt`):

> `find_package(LAPACK REQUIRED)`

with `target_compile_options(_leafblower PRIVATE -O3)` set unconditionally.
This asymmetry is deliberate and documented in `python/CMakeLists.txt`
(citing phase-02 SC2, `leafblower-qzto`) -- CRAN's own portability check
(`tools:::.check_make_vars`) rejects `-O*` flags in `PKG_CXXFLAGS`, so R
cannot hard-set `-O3` the way the Python build does; the R/Python parity
tests treat their tolerances as the bound on how much this asymmetry may
move a result, not as something to equalize away.

`-mavx2` (the one package-set non-portable flag CRAN's check flagged above)
is required because `bulk_log` and `bulk_exp_clipped` (`src/lbw_math.hpp`)
use `_mm256_*` intrinsics; it is substituted into
`PKG_CXXFLAGS` via the `@MAVX2_FLAG@` placeholder only after `configure`
feature-tests that the host compiler accepts it (see `configure`), so it does not appear, and the intrinsics are not compiled, on
hosts where it would fail.
