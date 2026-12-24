# External Integrations

**Analysis Date:** 2026-12-23

## Overview

leafblower is a local computation library. At runtime it uses no network, no external service and no credentials.

## APIs & External Services

None at runtime.

## Data Storage

- Input and output stay in memory (R data frames, pandas data frames, C arrays).
- The one file output of the core is a diagnostic trajectory CSV of oris. The environment variables `LBW_TRAJECTORY_AT` and `LBW_TRAJECTORY_OUT` control it (`src/oris_trajectory.cpp`, C stdio).

## Authentication & Identity

None in the library.

## Monitoring & Observability

**Error Tracking:** status codes and `rk_result_t.message`.

**Logs:** `rk_params_t.log_fn`; R and Python show the lines when `verbose > 0`.

**Metrics:** returned in the result; nothing is sent.

## CI/CD & Deployment

**Hosting:** GitHub, remote `origin` = `github.com/davdittrich/leafblower`.

**CI Pipeline** (`.github/workflows/`, on every push and pull request):
- `r-check.yml`: `R CMD check --as-cran` on Ubuntu, Windows and macOS; a warning fails the job. The job `r-python-parity` runs the Python tests with the R package and loads the R package on an emulated CPU without AVX2.
- `python-wheels.yml`: cibuildwheel on Ubuntu and macOS 15 (runs pytest on each wheel), an sdist build, and on a tag the jobs of `r-check.yml`, then a publish to PyPI.

**Distribution:** PyPI by tag push (trusted publishing, environment `pypi`). A tag push publishes. r-universe builds R binaries from the GitHub repository. CRAN is a manual submission (`cran-comments.md`).

## Environment Configuration

- Tests and parity: the three thread variables set to 1 together.
- `LBW_BENCH_GATE=1`: run the benchmark gate tests. `LBW_FULLDATA`: path of the private data file.
- **Secrets:** none in the repository. `r-check.yml` uses the workflow `GITHUB_TOKEN`.

## Webhooks & Callbacks

**Incoming:** none.

**Outgoing:** none. `log_fn` and `poll_fn` are in-process callbacks.

## R Package Dependencies

See `STACK.md`.

## Python Package Dependencies

See `STACK.md`.

## System Library Requirements

LAPACK and BLAS. libmvec is optional.

## No External Service Dependencies

No HTTP calls, databases, queues or cloud storage in the library.

---

*Integration audit: 2026-12-23*
