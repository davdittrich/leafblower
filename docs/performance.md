---
type: Benchmark Report
title: "Performance"
description: "Measured run time and accuracy of every method beside its closest competitor, and the command that repeats it."
tags: [performance, benchmark]
---

# Performance

Every number in the tables of this page comes from two measured files:
`benchmarks/results/oris_vs_competitors.csv` and, for the POT comparison,
`benchmarks/results/greenkhorn_sinkhorn_vs_pot.csv`. One command makes both
again (see *Reproduction* below).
`python/leafblower/test_published_numbers.py` compares each table row and the
claim in the README with these files.

## Headline claim

The headline figure is the row `leafblower_oris` of the first table below
(`medium_100k_5margins`: 100,000 observations, 5 margins, 4 categories each).
It holds the `[0, 3]` per-observation weight bound.

This is a **paired** claim: read the wall time together with the accuracy,
bound and effective-observations figures of the same row. The benchmark
script computes `max_error`, the weight extremes and `n_eff` from the arm's
returned weight vector, never from a package's convergence status.
`tests/testthat/test-bench-gate.R`'s `honest gate:` block checks them together
(`LBW_BENCH_GATE=1`): `wall_s <= 0.5`, `max_error <= 1e-3`, the `[0,3]` bound,
and `n_eff >= 60000`.

## Results

One row per arm per input class. Every wall-time figure on this page carries
its `max_error`, `max_w` and `n_eff` in the same row — never alone.

### `medium_100k_5margins` (100,000 rows, 5 margins, 4 categories/margin)

| arm | wall_s | max_error | max_w | min_w | n_eff | requested tolerance |
|---|---|---|---|---|---|---|
| `leafblower_oris` | 0.0066 | 6.697e-12 | 3.0000 | 0.1298 | 67478.2 | `convergence=list(metric='marginal_kl', rule='improvement', tol=0.001)` (oris canonical default) |
| `survey_calibrate` | 0.4220 | 1.487e-04 | 2.9984 | 0.1296 | 67433.8 | `epsilon=1e-3` (survey's own default) |
| `icarus_calibration` | 0.2739 | 1.163e-08 | 2.8729 | 0.0551 | 69075.3 | `calibTolerance=1e-6`, `method='logit'` (icarus's own bound-supporting method) |
| `ReGenesees_e_calibrate` | 0.6711 | 1.097e-08 | 3.0000 | 0.1298 | 67478.2 | `epsilon=1e-7` (ReGenesees's own default), `calfun='raking'` |

All four arms received the identical `[0, 3]` per-observation bound and the
identical margin targets; each ran under its own package's canonical
convergence rule (see *Methodology*), not a rule borrowed from a competitor.

### `large_stepstone_fulldata` — a real salary-survey fixture (1,582,732 rows, 9 margins, 836 categories)

| arm | wall_s | max_error | max_w | min_w | n_eff |
|---|---|---|---|---|---|
| `leafblower_oris` | 1.0039 | 6.755e-03 | 3.0000 | 0.0000 | 894632.7 |
| `survey_calibrate` | — | — | — | — | — |
| `icarus_calibration` | — | — | — | — | — |
| `ReGenesees_e_calibrate` | — | — | — | — | — |

The three competitors were not measured at this scale — see *Why the
competitors were not run at the large scale* below. This is a computed
feasibility boundary, not an omission: no wall-time figure is published for
them here because none was measured.

### `known_limit_k20_uniform` (500,000 rows, 20 margins, 5 categories/margin)

| arm | wall_s | max_error | max_w | min_w | n_eff |
|---|---|---|---|---|---|
| `leafblower_oris` | 1.1451 | 6.995e-04 | 3.0000 | 0.0000 | 182726.9 |
| `leafblower_raking_accelerated` | 5.3295 | 1.481e-03 | 3.0000 | 0.0000 | 182668.5 |

See *Known limit* below — this class is documented as unachievable against
the retired `<30s AND <1e-6` target, not as a headline figure.

### `medium_100k_5margins` — per-method competitor coverage

`raking`, `newton_kl`, `greg`, `logit` and `chebyshev` each get a row here,
measured on the identical `medium_100k_5margins`
fixture (100,000 rows, 5 margins, 4 categories/margin, `[0, 3]` per-observation
bound where the competitor supports one). `sinkhorn` and `greenkhorn` are in
the last table.

| arm | wall_s | max_error | max_w | min_w | n_eff |
|---|---|---|---|---|---|
| `leafblower_raking` | 0.0058 | 1.019e-08 | 3.0000 | 0.1289 | 67522.8 |
| `leafblower_newton_kl` | 0.0068 | 3.501e-07 | 3.0000 | 0.1298 | 67478.4 |
| `leafblower_greg` | 0.0066 | 5.551e-17 | 3.0000 | 0.0000 | 69704.3 |
| `survey_calibrate_linear` (greg competitor) | 0.1461 | 5.551e-17 | 3.0000 | 0.0000 | 69704.3 |
| `leafblower_logit` | 0.0074 | 6.026e-08 | 2.8729 | 0.0551 | 69075.3 |
| `survey_calibrate_logit` (logit competitor) | 0.1816 | 1.193e-15 | 2.8729 | 0.0551 | 69075.3 |
| `leafblower_chebyshev` | 0.0083 | 6.697e-12 | 3.0000 | 0.1298 | 67478.2 |
| `optweight_linf` (chebyshev competitor) | 709.4737 | 2.006e-12 | 1.8113 | 0.1887 | 60307.8 |

`raking` and `newton_kl` have the same competitors as `oris`. `optweight_linf` has no `max.w` argument
(`ok=NA`, confirmed against the CRAN manual fetched 2026-08-15) — see the
*Competitors* table
below for the full objective-mismatch caveat.

### `k2_margin_pot_equiv` — greenkhorn/sinkhorn vs POT (K=2-margin special case)

This comparison class exists **only** because leafblower's K-margin cyclic
sweep coincides with POT's 2-marginal entropic-OT formulation at K=2 — see
[`docs/methods/oris.md`](methods/oris.md)'s "Relation to Sinkhorn and
Greenkhorn" §Axis 1: "In the pure 2-marginal case Sinkhorn and cyclic IPF
coincide; with `K > 2` margins they differ in sweep structure." All four arms ran
effectively unbounded (`max_weight` set beyond what the fixture can reach)
because **POT has no box-constraint mechanism at all** — this class is **not
representative** of leafblower's normal `K > 2`, bounded workload. Measured
on a `n=10,000`, 2-margin, 4-category fixture (`benchmarks/greenkhorn_sinkhorn_vs_pot.py`).

| arm | wall_s | max_error | max_w | min_w | n_eff |
|---|---|---|---|---|---|
| `leafblower_greenkhorn` | 0.002985 | 1.665e-16 | 2.4241 | 0.1669 | 7110.6 |
| `leafblower_sinkhorn` | 0.002128 | 5.551e-17 | 2.4241 | 0.1669 | 7110.6 |
| `pot_greenkhorn` (`ot.bregman.greenkhorn`) | 0.000323 | 6.217e-15 | 2.4241 | 0.1669 | 7110.6 |
| `pot_sinkhorn` (`ot.sinkhorn`) | 0.000666 | 5.551e-17 | 2.4241 | 0.1669 | 7110.6 |

All four arms reach the same `max_w`, `min_w` and `n_eff` at the printed
precision. This confirms the equivalence by measurement. Both POT arms have a
shorter wall time than the leafblower arms on this class.
POT has no per-observation identity — only a solved cell-mass table — so its
`max_w`/`min_w`/`n_eff` are derived from an implied per-observation weight
`T[i,j]/K_prior[i,j]` within each cell (cell-uniform exchangeability under
this margin-only objective).

## Input classes

Measured shape, transcribed from the CSV — not a description of what was
intended.

| input class | n | margins | categories | `m_cell` | `m_cell / n` |
|---|---|---|---|---|---|
| `medium_100k_5margins` | 100,000 | 5 | 4 | 1,024 | 0.0102 |
| `large_stepstone_fulldata` | 1,582,732 | 9 | 836 | 28,905 | 0.0183 |
| `known_limit_k20_uniform` | 500,000 | 20 | 5 | 500,000 | **1.0000** |
| `k2_margin_pot_equiv` | 10,000 | 2 | 4 | 16 | 0.0016 |

`categories` counts per margin, except for `large_stepstone_fulldata`, where
it is the total over all margins.

`m_cell / n` is the cell-compression ratio ORIS's per-iteration advantage
rests on: the medium and large classes compress to roughly 1-2% of their raw
row count; the known-limit class compresses to nothing at all — every
observation is its own cell.

## Machine and versions

From `benchmarks/results/oris_vs_competitors_env.txt`.
This file, together with this page, is the only record of which builds
produced the competitor figures — `icarus` and `ReGenesees` are deliberately
not declared in `DESCRIPTION` (they are benchmark-only dependencies).

| | |
|---|---|
| R version | R version 4.6.2 (2026-10-29) |
| Platform | x86_64-pc-linux-gnu |
| BLAS | `/usr/lib/libopenblas.so.0.3` |
| LAPACK | `/usr/lib/libopenblas.so.0.3` |
| CPU model | AMD Ryzen 9 9950X3D 16-Core Processor |
| `OMP_NUM_THREADS` | 1 |
| `OPENBLAS_NUM_THREADS` | 1 |
| `MKL_NUM_THREADS` | 1 |
| `leafblower` | 0.1.2 |
| `survey` | 4.5 |
| `icarus` | 0.3.4 |
| `ReGenesees` | 2.4 |
| `optweight` | 2.0.1 |

The POT comparison used Python 3.12.13 and POT 0.9.7 on the same CPU
(`benchmarks/results/greenkhorn_sinkhorn_vs_pot_env.txt`).

## Methodology

Held constant across every arm on a given input class: one fixture object,
one set of control totals, one per-observation bound convention, one
requested convergence tolerance (each package's own canonical default — see
the *Results* tables above), one process, and the single-thread BLAS
envelope recorded above (`OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=1`).

Every arm's accuracy (`max_error`), bound compliance (`max_w`, `min_w`) and
design effect (`deff`, `n_eff`) are computed by the benchmark script's own
helpers, applied identically to that arm's returned weight vector — never
read from a package's self-reported convergence status. A package that
reports "converged" is not taken at its word; its returned weights are
re-graded independently.

**Why `bounds_mode = "unit"`.** `leafblower`'s default `bounds_mode = "cell"`
enforces bounds on the aggregated cell mass, not on each observation's own
weight ratio. `survey::calibrate`, `icarus::calibration` and
`ReGenesees::e.calibrate` all enforce a hard per-observation bound on the
weight ratio (`bounds=`/equivalent). Comparing `leafblower`'s default mode
against that convention would be comparing solutions to two different
problems, so every `leafblower_oris`/`leafblower_raking_accelerated`
figure on this page uses `bounds_mode = "unit"` to match.

## Reproduction

One command regenerates every figure on this page:

```
bash benchmarks/run_honest_gate.sh
```

It runs under the single-thread BLAS envelope recorded above and writes
`benchmarks/results/oris_vs_competitors.csv`,
`benchmarks/results/greenkhorn_sinkhorn_vs_pot.csv` and their `_env.txt`
companions fresh. The opt-in regression gate reads that CSV back:

```
LBW_BENCH_GATE=1 CI=1 NOT_CRAN=true Rscript -e "testthat::test_dir('tests/testthat', filter='bench-gate', stop_on_failure=TRUE)"
```

`tests/testthat/test-bench-gate.R`'s `honest gate:` block asserts, on
`leafblower_oris`/`medium_100k_5margins`: the `[0,3]` bound, `max_error
<= 1e-3`, `wall_s <= 0.5`, and `n_eff >= 60000`. The gate stays opt-in — it
does not run under the default `devtools::test()` invocation used for the
project's Definition of Done, per the project's split between
correctness-gating (always on) and performance-gating (explicit opt-in).

## Known limit

The `known_limit_k20_uniform` class (K=20 uniform-random margins, 5
categories each, `max_weight = 3`) demonstrates why the retired composite
"under 30 seconds AND under 1e-6" target is not achievable on this package
with any solver currently implemented. The reason is measured, not asserted:
`m_cell / n = 1.0000` — every one of the 500,000 observations lands in its
own unique 20-dimensional cell, so the cell compression that ORIS's
per-iteration advantage depends on yields nothing at this shape.

The rows of the `known_limit_k20_uniform` table above give the measurement:
`leafblower_oris` under a budget of 500 iterations, and
`leafblower_raking_accelerated` (`accelerate = TRUE`, the default of `raking`:
SQUAREM). Neither clears the retired `1e-6` target. On this class `oris` is
faster than accelerated raking and has the smaller error.

This finding is not new: `docs/investigations/2026-04-23-kk1204-convergence.md`
(commit `3effd3a`) first measured `m_cell / n = 1.0000` on the same input
shape and found the composite gate structurally unreachable. The follow-up
research spike, `docs/investigations/2026-05-02-ylsy-cp-ipm-spike-result.md`,
tried two additional solver families (Chambolle-Pock primal-dual and an
interior-point Newton method) specifically to see whether a different
algorithm could break the ceiling; neither did, and the ticket tracking that
research (`leafblower-ylsy`) closed with the conclusion, quoted verbatim from
its close reason:

> kk1204 is a near-infeasible degenerate fixture (DEFF 8000-14000, n_eff
> 71-118 across ALL solvers — ieppa, newton_kl, auto), not an algorithm gap.

That closure was measured on a more severely skewed variant of the K=20
fixture than the milder-skew `known_limit_k20_uniform` class measured for
this page (see the two solvers' figures above) — the two are related but not
numerically interchangeable, and this page does not restate the closure's
own numbers as if they were re-derived here. Both documents agree on the
same qualitative conclusion this page's own measurement supports: at
`m_cell / n = 1.0000`, the difficulty is a property of the input shape, not
a gap in any solver tried.

## Competitors

The `oris` comparison in the headline table above is scoped to
`survey::calibrate`, `icarus::calibration` and `ReGenesees::e.calibrate` —
the full multi-package survey-calibration study is separate work, not this
page. These three were selected because they are the R ecosystem's
bound-supporting IPF/raking implementations (`ipfp`, `mipfp` and `ipfn`
support no explicit bounds); see the practitioner implementations table and
the "Bounds handling" row of "How leafblower deviates" in
[`docs/methods/oris.md`](methods/oris.md) for the full grounding and
citations. This page does not restate that bibliography — `oris.md` and
`docs/methods/references.bib` are the canonical citation source.

Every leafblower method has its own doc-named closest competitor, each
measured on `medium_100k_5margins` (row cited above, in the "per-method
competitor coverage" table) except `sinkhorn`/`greenkhorn`, which are
measured on the `k2_margin_pot_equiv` class instead
(row cited above):

| Method | Closest competitor | Source | Objective match | Caveats |
|---|---|---|---|---|
| `oris` | `survey::calibrate` / `icarus::calibration` / `ReGenesees::e.calibrate` | see the practitioner implementations table in [`docs/methods/oris.md`](methods/oris.md) | same (raking / multiplicative-IPF distance) | Not run at `large_stepstone_fulldata` scale — see *Why the competitors were not run at the large scale* below. |
| `raking` | `survey::calibrate` / `icarus::calibration` / `ReGenesees::e.calibrate` | see the practitioner implementations table in [`docs/methods/oris.md`](methods/oris.md) | same (raking / multiplicative-IPF distance) | Same as `oris`. |
| `newton_kl` | `survey::calibrate` / `icarus::calibration` / `ReGenesees::e.calibrate` | see the practitioner implementations table in [`docs/methods/oris.md`](methods/oris.md); see also [`docs/methods/newton_kl.md`](methods/newton_kl.md)'s "Practitioner implementations & use cases" | `survey::calibrate` also takes Newton steps on the dual; `newton_kl` adds damping and keeps the bounds in each step, per [`docs/methods/newton_kl.md`](methods/newton_kl.md) | Same scale caveat as `oris`. |
| `greg` | `survey::calibrate(calfun="linear")` | see the practitioner implementations table in [`docs/methods/greg.md`](methods/greg.md) | distance-matched (chi-square), not the raking-calfun arm | Both sides meet the targets (see the per-method table above). |
| `logit` | `survey::calibrate(calfun="logit")` | see the practitioner implementations section in [`docs/methods/logit.md`](methods/logit.md) | distance-matched (logit) for equal design weights only | `icarus_calibration` (already in the headline Results table) is also a logit-based match for this arm — a bonus same-distance comparison, not a separate row. |
| `chebyshev` | `optweight` (`optweight.svy(norm="linf")`) | see "Practitioner implementations & use cases" in [`docs/methods/chebyshev.md`](methods/chebyshev.md): "The optweight package is the primary open-source tool supporting the minimax norm explicitly." | related but non-identical minimax | "`optweight.svy(norm='linf')` minimizes `max_i s_i\|w_i-b_i\|` (deviation from base weight, default 1), margin balance enforced via `tols=0` as a CONSTRAINT, not the objective; leafblower's chebyshev instead minimizes max weighted margin error DIRECTLY as the LP objective (weights unconstrained in the objective) — a related but non-identical minimax formulation... optweight has no max.w argument (only min.w, confirmed against the CRAN manual fetched 2026-08-15) so max_w bound-compliance is UNVERIFIABLE on this arm." (verbatim from the `optweight_linf` CSV row's note) |
| `sinkhorn` | POT (`ot.sinkhorn`) | see "Practitioner implementations & use cases" in [`docs/methods/sinkhorn.md`](methods/sinkhorn.md): POT [flamary2021pot] is the primary Python OT library | equivalent at K=2 only (see `k2_margin_pot_equiv` above) | "POT has no bounds mechanism; both sides run effectively unbounded (max_weight set beyond what the fixture can reach) to isolate the pure marginal-fit computation — NOT a test of leafblower's normal bounded, K>2 workload." Equivalence holds only via "K=2 IPF equivalence: observations sharing a cell are exchangeable under this margin-only objective." (verbatim from the `k2_margin_pot_equiv` CSV rows' notes) |
| `greenkhorn` | POT (`ot.bregman.greenkhorn`) | see "Practitioner implementations & use cases" in [`docs/methods/greenkhorn.md`](methods/greenkhorn.md): "Python Optimal Transport (POT) [flamary2021pot] is the primary open-source vehicle. Greenkhorn is available as `ot.bregman.greenkhorn`..." | equivalent at K=2 only (see `k2_margin_pot_equiv` above) | Same as `sinkhorn` — "POT has no bounds mechanism... NOT a test of leafblower's normal bounded, K>2 workload"; "K=2 IPF equivalence" only. (verbatim from the `k2_margin_pot_equiv` CSV rows' notes) |

**Why the competitors were not run at the large scale.** `survey`, `icarus`
and `ReGenesees` each build a dense observation-by-category model matrix
internally. At `large_stepstone_fulldata`'s measured shape
(1,582,732 observations x 836 categories), that matrix projects to
`1,582,732 x 836 x 8 bytes ≈ 9.9 GB` — computed from the fixture's own
measured dimensions, not asserted. This is itself a comparative finding: it
is a scaling boundary these implementations hit that `leafblower` (whose
cell-compression design keeps the working set at `M_cell`, not `n x
categories`) does not.
