---
type: Method
title: "raking"
description: "Classical raking that trims the weights inside each margin step."
tags: [method, kl]
generated: { by: claude-code/claude-opus-5-6, at: "2026-12-23T22:50:50+01:00" }
sources:
  - id: raking
    resource: https://github.com/davdittrich/leafblower/blob/master/src/raking.cpp
---

# RAKING — Classical Raking with the Caps inside Each Step

> Enum: `RK_ALG_RAKING = 3`
> Source: `src/raking.cpp`, `src/raking.hpp`

## Overview

This is **classical raking (iterative proportional fitting) that trims the weights inside each margin step**. A step scales the current weights of each category of one margin to the target and holds them within the bounds. The scheme is the one of `autumn` and `anesrake`.

Raking meets the targets within the caps. When a cap binds, its weights are not the closest ones to the design weights; `oris` gives those. The reason: the state of a sweep is the trimmed weights. A weight that was trimmed forgets the factor that took it past its cap.

Between the sweeps SQUAREM [varadhanroland2008] extrapolates the factors of the categories. It is on by default; `accelerate = FALSE` gives the plain sweeps.

With `bounds_mode = "unit"` and design weights that differ inside a cell, a step trims at the caps of the rows (`R(Z)` in `00-overview.md`). The rows of a cell share one factor, so the state is one mass `Z` per cell. A cell forgets its factor only when all its rows are trimmed.

## Mathematical formulation

### Problem

Find masses that meet every target within the box:

```
Σ_{c∈(k,j)} X[c] = T_kj   ∀ k,j
L_c ≤ X[c] ≤ U_c          ∀ c
```

Without an active bound the sweeps converge to the solution closest to the design weights in I-divergence. With an active bound they converge to a solution that depends on the path.

### Margin step

For each `(k,j)`, replace the current masses `X_0` of the category by their KL projection onto

```
{ X : Σ_{c∈(k,j)} X[c] = T_kj,  L_c ≤ X[c] ≤ U_c }
```

The projection has one factor `m` per category:

```
Σ_c clamp(X_0[c]·m, L_c, U_c) = T_kj
```

`kl_box_project` (`src/calib_dispatch.hpp`) finds `m`. When the box cannot hold `T_kj`, the masses go to the nearest bound.

A margin with missing rows has one more group, the missing rows. Its named categories keep the ratios of their targets, and the split between named and missing rows is the KL projection of the present split, held inside the box.

### Extrapolation (SQUAREM, scheme SqS3)

Two sweeps from one state give the log factors `r` and `r + v` of the categories. The next state is

```
X' = clamp(X · exp(2(a − 1)·r + (a² − 1)·v), L, U),   a = min(|r| / |v|, 1000)
```

The norms weight each category by its target. Without `|r| > |v|` there is no jump. The next ordinary sweep starts from `X'`. Two guards control a jump:

1. **No solution moves farther away.** For a solution `Y` let `D(Y, X) = Σ Y log(Y/X) − Y + X`. Before the sweep, the solver computes a lower bound of `D(Y, X) − D(Y, X')` that holds for every solution `Y`. It is `n Σ_k Σ_j t_kj d_kj − Σ (X' − X)` for the log factors `d` of the jump, less the most that a clamped cell can cost. With row bounds inside a cell, the integral of `R` over `log Z` takes the place of `X' − X`. The solver knows the totals `Y` has in every category, so it needs no solution. If the bound is negative, the solver moves `a` halfway to 1 and tries again, at most three times. Then it drops the jump. This costs no sweep.
2. **The fit does not get worse.** The sweep after the jump counts only when its margin KL is not above that of the last sweep that counted. Otherwise the solver goes back to that sweep.

The second guard alone does not suffice. The margin KL hardly sees a cell with a tiny mass, so it can fall while a jump takes from such a cell what many sweeps gave it. A target that needs the cell is then out of reach for thousands of sweeps.

## Architecture

```mermaid
flowchart TD
    A[c_api / harvest.R] --> B[raking_solve]
    B --> C[one sweep: kl_box_project per category]
    C --> D[score the candidate, BestExit]
    D --> E{converged, or proven out of reach?}
    E -- no, two sweeps done --> F[extrapolate, two guards]
    F --> C
    E -- no --> C
    E -- yes --> G[return_best, finalize_weights_buf]
```

- **Sweep**: `Raker::sweep`, all margins once. It carries no correction vectors.
- **Scheduler**: `"round_robin"` or `"greedy"` (the margin with the largest error first). With `accelerate` the order changes only between two extrapolations.
- **Budget**: each sweep counts toward `max_iterations`, also a rejected one.
- **Stop**: the convergence rule runs at sweep 1, at every 10th sweep and at the last one. An accelerated run also tests for success after each sweep. When the best fit is flat since the last check and the factors prove that no masses in the box meet the targets (`proven_out_of_reach`), the run stops with status 5.
- **Returned weights**: the best candidate of the selected metric (`BestExit`, `return_best` in `src/calib_dispatch.hpp`). The candidates are the start weights and every sweep, also a rejected one (not with the metric `l1_weight`). Each is scored on the weights the exit would return for it.
- **Finalize**: shared `finalize_weights_buf` (Σw=n, then `bounds_mode`), called by `return_best`.

## Advantages

- **Hard bounds hold throughout the run**, so an early stop still gives weights within the bounds.
- **Classical and simple**: the weights of `accelerate = FALSE` are those of raking with trimming in each step.
- Cheap iterations (no global linear solve).

## Drawbacks

- With an active cap the weights are not the closest ones to the design weights, and they depend on the path: the order of the margins and `accelerate` can change them slightly.
- When the targets cannot be met, the last step decides which margin fits best; the returned candidate is the best of the sweeps, not a proven optimum.
- Linear convergence of the sweeps. SQUAREM lowers the number of sweeps but does not change this order.

## Mathematical guarantees and proofs

| Claim | Status | Basis |
|-------|--------|-------|
| The sweeps converge to weights that meet the targets within the caps | **Strong** | Cyclic Bregman projections reach a common point of closed convex sets [bregman1967]. Needs a solution with mass only where the design weights have mass. |
| Without an active bound the limit is the solution closest to the design weights | **Strong** | Csiszár (1975): the sets are linear, so I-projections in cycles reach the I-projection. |
| With an active bound the limit is the closest solution | **False** | The box makes the sets nonlinear; that case needs Dykstra's corrections or untrimmed factors (`sinkhorn`, `oris`). |
| Neither a sweep nor a jump moves farther from any solution | **Strong** | A sweep: Bregman's inequality for projections. A jump: guard 1, up to rounding. |
| Every iterate is within the bounds | **Strong** | By construction. |
| Global rate | **Weak** | No rate bound; depends on margin overlap and active bounds. |

**Appraisal: Strong (the targets are met), none (closeness under a cap), Moderate (rate).**

## Code references

| Component | File | Key symbols |
|-----------|------|-------------|
| Solve loop | `src/raking.cpp` | `raking_solve` |
| Sweep, margins with missing rows | `src/raking.cpp` | `Raker::sweep`, `fill`, `totals_with_missing` |
| Acceleration | `src/raking.cpp` | `extrapolate`, `Raker::jump` |
| Bounded projection | `src/calib_dispatch.hpp` | `kl_box_project` |
| Best candidate and exit | `src/calib_dispatch.hpp` | `BestExit`, `return_best`, `finalize_weights_buf` |

---

## History & seminal sources

**1940 — Deming & Stephan.** The iterative proportional fitting (IPF) algorithm was introduced by Deming and Stephan [demingstephan1940] to adjust a sampled frequency table so that its marginal totals agree with known population expectations — originally applied to census frequency tables. The method cycles across margins, rescaling each in turn, until all constraints are satisfied. Convergence for unconstrained IPF on tables without zero cells is guaranteed; the Annals paper is the canonical reference for this property.

**1975 — Csiszár I-projection theory.** Csiszár [csiszar1975] established the geometric underpinning: each IPF marginal rescale step is an alternating I-projection (minimum KL divergence projection) onto the constraint hyperplane for one margin. This gives IPF its variational interpretation: the iterate sequence converges to the point of minimum KL divergence from the initial distribution subject to all marginal constraints simultaneously.

**1984 — Csiszár & Tusnády convergence.** Csiszár and Tusnády [csiszartusnady1984] proved convergence of cyclic alternating minimization under I-divergence for general closed convex constraint sets, with raking without bounds as a case. The theorem does not make the limit of raking with trimming the closest solution: the sets with a box are not linear.

**2008 — Varadhan & Roland, SQUAREM.** Varadhan and Roland [varadhanroland2008] accelerate a slowly converging fixed-point iteration from two of its steps. Leafblower applies the scheme SqS3 to the log factors of the categories.

**1993 — Deville, Särndal & Sautory — generalized raking.** Deville, Särndal, and Sautory [devillesarndalsautory1993] unified IPF with calibration estimation under a common framework: minimize a convex distance function `G(w/d)` subject to exact margin constraints. They showed that classical raking (Deming–Stephan) is equivalent to exponential calibration (`G(r) = r log r − r + 1`) when auxiliary variables are categorical. They introduced the restricted (bounded) raking variant via the logit distance function, developed the CALMAR SAS macro, and proved that all generalized-raking estimators share the same asymptotic variance (the calibration estimator variance formula). Volume 88, No. 423 of JASA, pp. 1013–1020.

**Raking in R — Lumley (2004).** Lumley [lumley2004survey] implemented `survey::rake` (cyclic post-stratification calls) and `survey::calibrate` (Newton–Raphson on the normal equations of the KKT system) in the `survey` package, which became the reference implementation for design-based calibration in R.

---

## Practitioner implementations & use cases

Raking is the dominant weighting method in public opinion research, market research, and official statistics [battaglia2009tips; lumley2004survey].

**`survey::rake` (Lumley)** — CRAN package `survey` v4.5. Implements plain cyclic IPF via repeated calls to `postStratify`. Accepts `design` objects; supports arbitrary margin formulas. Does not natively enforce per-cell weight bounds inside the IPF loop (bounded calibration is available separately via `calibrate(..., calfun="logit", bounds=c(l,u))`). Convergence criterion: `epsilon` = max absolute change in table entries. Memory-intensive at scale: fails on medium-size datasets (~6,700 obs × 17 variables) due to internal dense table construction [aaronrudkin_autumn].

**`anesrake` (Pasek, v0.80)** — CRAN. Designed for the American National Election Studies workflow. Auto-selects variables exceeding a discrepancy threshold (`pctlim`), supports re-raking if previously-excluded variables fall out of bounds after weighting. Substantially slower and heavier than modern alternatives: benchmarks show `autumn` 11× faster at 108,000 obs × 17 variables, using 92% less memory [aaronrudkin_autumn].

**`autumn` (Rudkin, GitHub `aaronrudkin/autumn`)** — the `harvest()` function uses a `single_adjust` inner loop that is the direct algorithmic ancestor of leafblower's margin step. It caps weights at a maximum, redistributes excess to the free pool, and iterates until the mean-1 constraint is met. Default: `max_weight = 5`, `convergence$pct = 0.01`. Note: redistribution can push some weights *slightly above* the cap (post-redistribution overflow), a difference from leafblower's strict per-cell box clamp.

**`ipfr` (Ward & Macfarlane, v1.0.2)** — CRAN. Implements Iterative Proportional Updating (IPU) for two-level (household × person) seed tables. Primary use case is population synthesis and origin–destination matrix balancing. Supports `weight_floor` and `max_ratio`/`min_ratio` weight limits. Does not integrate with `survey` design objects.

**`regrake` (Timm)** — R-universe. Regularized raking via ADMM (Boyd et al. 2021 optimal representative sample weighting). Supports soft constraints (`rr_l2`, `rr_kl`) and quantile targets. Falls back to JAX-based `rswjax` for large problems. Suited to ill-posed or conflicting-margin scenarios where hard constraints would fail.

**Official statistics.** Statistical agencies (e.g., Statistics Canada, INSEE) use CALMAR/CALMAR2 (SAS) and similar tools implementing the Deville–Särndal framework [devillesarndalsautory1993]. Rim weighting (the market research name for raking) is used by firms such as Abt Global to balance consumer panels [battaglia2009tips].

---

## Known caveats & concerns (literature)

**Non-convergence under conflicting margins.** IPF convergence requires that the joint constraint set (intersection of all marginal hyperplanes) is non-empty. When population margins are drawn from inconsistent sources, no feasible point exists and the algorithm oscillates or diverges [lumley2004survey; battaglia2009tips].

**Empty cells.** Zero cells in the sample table break the multiplicative rescale: a zero cannot be lifted to a positive target. The standard analysis (Csiszár 1975) guarantees convergence only when the sample table is strictly positive. In practice, the algorithm either oscillates or gets stuck [lumleysurveypackage].

**Extreme weights — variance inflation.** Standard (unbounded) raking with the exponential distance function guarantees positive weights but not bounded ones. Rare demographic intersections receive arbitrarily large weights; a single high-weight unit can dominate estimates. The effective sample size loss is approximately `n / (1 + CV²(w))` where `CV(w)` is the weight coefficient of variation [battaglia2009tips]. Weight trimming reduces extreme weights at the cost of reintroducing bias (bias–variance trade-off).

**Tight bounds → infeasibility.** Bounded raking (logit calibration or water-filling) can fail to find a feasible point if the bounds are set tighter than the constraints allow. `survey::calibrate` with `calfun="logit"` will error. Leafblower raises an error when the total cell capacity cannot hold `n`. In other infeasible cases, such as a category that cannot reach its target within the cell bounds or conflicting joint constraints, it returns best-effort weights with a non-converged status.

**Correlated margins slow convergence.** IPF convergence is linear (R-linear) in general; the spectral radius of the iteration operator depends on the inter-margin correlation. Highly correlated control variables significantly slow convergence [battaglia2009tips].

**Large category counts.** Each category needs its own factor. At scale (many variables × many categories), the search for the factor of each category can dominate the cost of a sweep.

**Variance estimation.** Calibrated weights affect the sampling variance. Linearisation-based variance estimation for calibration estimators uses the residuals `e_k = y_k − x_k^T B_hat` [devillesarndalsautory1993; lumley2004survey]. Ignoring the calibration step in variance estimation understates standard errors.

---

## How leafblower deviates (vs. common impl)

| Dimension | Common impl (`survey`, `autumn`, `anesrake`) | leafblower |
|-----------|---------------------------------------------|------------|
| **Bound enforcement** | Trim after the raking, or a logit distance | Trim inside each margin step; every iterate is within the bounds |
| **Overflow after capping** | `autumn` redistributes excess → can exceed cap | Strict: only the weights inside the bounds are rescaled; the others stay exactly at the bound |
| **Weights under an active cap** | `autumn`, `anesrake`: not the closest to the design weights | Same; `oris` gives the closest ones |
| **Newton–Raphson** | `survey::calibrate` uses global N-R on KKT system; can fail with singular Jacobian | None; only margin steps — no matrix inversion |
| **Acceleration** | Not offered | SQUAREM on the log factors, on by default; `accelerate = FALSE` switches it off |
| **Greedy scheduler** | Fixed round-robin in all CRAN implementations | Optional greedy order by the error of each margin |
| **C++ throughput** | R-level loops in `survey::rake`; `autumn` pure R | C++17 (the Python build sets `-O3`; the R build takes the level of the user); the steps work on cells of equal rows and allocate nothing per category |

**Better than common implementations when:**
- Hard bounds must hold at every iteration, not just at convergence.
- Plain raking needs many sweeps: SQUAREM lowers their number.
- Throughput matters at high `n` or many categories: C++17 on cells of equal rows.
- Singular-Jacobian failure mode of Newton–Raphson must be avoided (sparse margins, tight bounds).

**Worse than or comparable to common implementations when:**
- A continuous auxiliary variable appears in the calibration model: `survey::calibrate` handles these directly via the GREG formulation; leafblower's IPF operates on categorical cell tables only.
- Variance estimation is needed: leafblower does not yet expose the calibration residuals required for correct linearisation-based SE estimation; `survey` does.
- Conflicting/soft margins are needed: `regrake` with ADMM handles infeasible constraints gracefully; leafblower raises an error for some infeasible problems and can return non-converged best-effort weights for others (see "Tight bounds → infeasibility" above).
- Only two or three margins with no bounds: `survey::calibrate` Newton–Raphson converges in very few iterations; leafblower's IPF pays per-cycle overhead.

---

## References (`[key]` bullets)

- [demingstephan1940] Deming, W.E. & Stephan, F.F. (1940). "On a Least Squares Adjustment of a Sampled Frequency Table When the Expected Marginal Totals Are Known." *Annals of Mathematical Statistics* 11(4): 427–444. doi:10.1214/aoms/1177731829
- [csiszar1975] Csiszár, I. (1975). "I-Divergence Geometry of Probability Distributions and Minimization Problems." *Annals of Probability* 3(1): 146–158. doi:10.1214/aop/1176996454
- [bregman1967] Bregman, L.M. (1967). "The Relaxation Method of Finding the Common Point of Convex Sets and Its Application to the Solution of Problems in Convex Programming." *USSR Computational Mathematics and Mathematical Physics* 7(3): 200–217. doi:10.1016/0041-5553(67)90040-7
- [varadhanroland2008] Varadhan, R. & Roland, C. (2008). "Simple and Globally Convergent Methods for Accelerating the Convergence of Any EM Algorithm." *Scandinavian Journal of Statistics* 35(2): 335–353. doi:10.1111/j.1467-9469.2007.00585.x
- [csiszartusnady1984] Csiszár, I. & Tusnády, G. (1984). "Information Geometry and Alternating Minimization Procedures." *Statistics & Decisions*, Supplement Issue No. 1: 205–237.
- [devillesarndalsautory1993] Deville, J.-C., Särndal, C.-E. & Sautory, O. (1993). "Generalized Raking Procedures in Survey Sampling." *Journal of the American Statistical Association* 88(423): 1013–1020. doi:10.1080/01621459.1993.10476369
- [lumley2004survey] Lumley, T. (2004). "Analysis of Complex Survey Samples." *Journal of Statistical Software* 9(8): 1–19. doi:10.18637/jss.v009.i08
- [aaronrudkin_autumn] Rudkin, A. `autumn`: Fast, Modern, and Tidy-Friendly Iterative Raking in R. GitHub: https://github.com/aaronrudkin/autumn
- [battaglia2009tips] Battaglia, M.P., Izrael, D., Hoaglin, D.C. & Frankel, M.R. (2009). "Tips and Tricks for Raking Survey Data (a.k.a. Sample Balancing)." *Survey Practice* 2(5). https://www.researchgate.net/publication/228976550
- [lumleysurveypackage] Lumley, T. (2024). *survey*: Analysis of Complex Survey Samples. R package version 4.5. https://CRAN.R-project.org/package=survey
