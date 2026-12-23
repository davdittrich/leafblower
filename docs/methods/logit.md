---
type: Method
title: "logit"
description: "Newton calibration with a logistic link that keeps every cell inside its bounds."
tags: [method, logit]
generated: { by: claude-code/claude-opus-5-6, at: "2026-12-23T22:50:50+01:00" }
sources:
  - id: logit_calib
    resource: https://github.com/davdittrich/leafblower/blob/master/src/logit_calib.cpp
---

# LOGIT — Bounded Logit-Link Newton Calibration

> Enum: `RK_ALG_LOGIT = 10`
> Source: `src/logit_calib.cpp`, `src/logit_calib.hpp`

## Overview

LOGIT returns the weights that meet the targets, stay within the bounds and are closest to the design weights. A **logistic link** forces each cell mass into `[L_c, U_c]`, so the bounds hold *by construction* (no clamping, no active set). **Newton's method with a line search** finds the multipliers.

With equal design weights the distance is the **logit distance of Deville and Särndal (1992)**. With unequal design weights it is not: their bounds limit the ratio of the weight to the design weight, and the bounds here limit the weight itself.

## Mathematical formulation

### Distance

For the cell masses `w`, the design masses `D` (the design weights of a cell, scaled to total `n`) and the bounds `L`, `U`, the solver minimizes

```
Σ_c (w − L)·log((w − L)/a₀) + (U − w)·log((U − w)/b₀)        subject to the margins

a₀ = (U − L)·a/(a + b),   a = max(D − L, .01·D)
b₀ = (U − L)·b/(a + b),   b = max(U − D, .01·D)
```

- With `bounds_mode = "unit"` and design weights that differ inside a cell, the same holds for rows instead of cells: `w`, `D`, `L` and `U` are those of a row, and the sum is over the rows.
- When `D` is inside the bounds by at least 1% of `D`, then `a₀ = D − L` and `b₀ = U − D`: the two slacks of the design mass.
- A design mass at or outside a bound has no finite distance in that form. The edge `.01·D` moves its centre to a point just inside the bound.
- The distance is the Kullback–Leibler (KL) distance of the pair of slacks `(w − L, U − w)` to `(a₀, b₀)`. It is never negative, and 0 only at the centre.
- As the cap grows, the result approaches the raking result.
- `convergence_used$solver_objective` reports this distance for the returned weights.

### Link

```
z[c] = z₀[c] + Σ_k λ[k, g_k(c)]        z₀[c] = log(a/b)
w[c] = L_c + (U_c − L_c)·σ(z[c])       σ(z) = 1/(1 + exp(−z))
```

At `λ = 0`, `w` is the centre, thus the design mass when it is inside the bounds. A cell with `L = U` keeps its mass.

### Newton step (`logit_calib.cpp`)

The dual function `F(λ) = T'λ − Σ_c [L·z + (U − L)·log(1 + exp(z))]` is concave. Its gradient is the vector of margin residuals `b = T − A·w` (`T` = targets times `n`).

```
N = A·diag(dw/dz)·Aᵀ                    dw/dz = (U − L)·σ·(1 − σ)
solve  (N + |b|/4·I) d = b              (Cholesky)
α = 1;  halve α while b(λ + α·d)'d < −0.1·b'd
λ ← λ + α·d
```

- **Damping** `|b|/4` keeps `|d| ≤ 4`, so no `z` moves by more than `4·√K ≤ 32` in one step. It goes to 0 with the residual, so the last steps are fast. It also makes copies of a margin harmless.
- **Missing rows**: the residual and the matrix are those of the rows `S_j − t_j D`, with `D` the weight of the rows with a value. The damping is `max(1/4, √(2K+1)/33)·|b|`. When every margin has missing rows, one more row fixes the total.
- **Line search**: the test uses the slope of `F` along the step, not the squared residual. Close to a bound `N` is almost singular and the squared residual is flat far from the solution, but `F` still rises there.
- **Rounding**: the smaller of `σ` and `1 − σ` comes from `exp(−|z|)`, so nothing cancels close to a bound.

## Architecture

```mermaid
flowchart TD
    A[c_api] --> B[logit solve]
    B --> C[z₀ from the design masses, λ = 0]
    C --> D[compute w = L+(U-L)σ(z), dw/dz]
    D --> E[normal equations N, residual b]
    E --> F[damped Cholesky solve for the step d]
    F --> G[line search on the slope of the dual]
    G --> H{selected metric below tolerance?}
    H -- yes --> I[return_best]
    H -- no --> J{flat step and proof that the targets are out of reach?}
    J -- no, steps left --> D
    J -- yes, or step limit reached --> I
```

- **Exits** (`src/logit_calib.cpp`):
  - Status 3 (bad argument): `max_weight` is not finite and positive, `min_weight >= max_weight`, the iteration limit is below 1, or the shared setup rejects the input (for example, too many categories).
  - Status 2 (infeasible): the pre-entry check finds the problem infeasible (for example, cell capacity is below `n`).
  - Status 1: a step fails numerically. The message starts with `logit: numerical failure`. The best weights reached before it are returned.
  - Status 0: the selected metric of the returned weights is below its tolerance. This is the only success test.
  - Status 4 (budget): `max_iterations` Newton steps are spent and the tolerance is not met.
  - Status 5 (stall): the targets are out of reach of every capped weighting with total `n`, and the last step did not improve the fit. The best weights reached are returned. A run also ends with status 5 when a step is too small to change any `z` and the tolerance is not met. A run also ends with status 5 when a candidate met a tolerance below the rounding error of the metric and the returned weights miss it.
- **Proof that the targets are out of reach** (`proven_out_of_reach`): let `r` be the margin residuals in counts, `T` the targets times `n`, `g_c = Σ_k r[k, g_ck]`, and `ν` any number. Each weighting `u` with `L ≤ u ≤ U` and `Σu = n` that meets the targets has `r'T = g'u ≤ ν·n + Σ_c max((g_c − ν)·L_c, (g_c − ν)·U_c)`. When `r'T` is larger by more than the rounding bound, no such weighting exists. The test needs the residual only, not the tolerance and not `max_iterations`.
- **Flat step**: the step does not lower the squared residual by one part in 10⁶. This alone is no reason to stop, because a solvable problem can have flat steps. The proof alone is no reason either, because the fit still improves after it holds.
- **Returned weights**: the best candidate of the selected metric (`BestExit`, `return_best` in `src/calib_dispatch.hpp`). The candidates are the design weights and every Newton step. Each is scored on the weights the exit would return for it.

## Advantages

- **Bounds satisfied exactly by construction** — no clamping, no active set, no water-fill; the iterate never leaves `[L,U]`.
- **Second-order** (Newton) with a line search on the concave dual. On 465 random solvable problems half of the runs need at most 15 steps, 90% at most 35, and the longest 127 (`max_err` below 1e-8).
- Smooth everywhere (logistic) → well-defined Hessian, unlike the kinked active-set/water-fill methods.
- With equal design weights it is the logit estimator of Deville and Särndal, with established inferential properties.

## Drawbacks

- With unequal design weights the result is not the logit estimator of Deville and Särndal (see *How leafblower deviates*).
- Close to the limit of what the bounds can hold, a solvable problem needs more steps (127 at most in the test set above).
- When no capped weighting meets the targets, no step looks for the best fit. The returned weights are the best ones reached.
- Each step forms and factorises the normal equations: `O(M·K² + J³)` for `M` cells and `J` categories.

## Mathematical guarantees and proofs

| Claim | Status | Basis |
|-------|--------|-------|
| Weights of the link form that meet the targets minimize the stated distance | **Strong** | Convex duality: the distance is strictly convex on the box and its gradient is `z − z₀ = Aᵀλ`. On 40 random problems the cell shares agree with a conic solver to 1.6e-7. |
| With equal design weights the result is that of Deville & Särndal | **Strong** | Deville & Särndal (1992), *JASA*, logit distance; the weights agree with `survey::calibrate(calfun = "logit")` to 4e-16. |
| Weights stay in `[L,U]` for all iterates | **Strong** | Algebraic: `σ ∈ [0,1] ⇒ w ∈ [L,U]`. |
| Each step raises the dual `F` | **Moderate** | Along a step, `dw/dz` changes by at most the factor `exp(abs(Δz))`. With this limit and the slope test, the worst case still raises `F` when no `z` moves by more than 33.5 (computed numerically). The damping keeps the move at 32 or less for the largest `K` of 64. This is no proof of a convergence rate. |
| Stop on targets that no capped weighting can meet | **Strong** for the proof, **Weak** for the fit | The proof is Farkas' lemma with a rounding bound (`proven_out_of_reach`). The returned weights are the best ones reached; nothing proves that they are the best possible. |

**Appraisal: Strong for the distance and the bounds; Moderate for convergence.**

## Code references

| Component | File | Key symbols |
|-----------|------|-------------|
| Centre `z₀` and edge | `src/logit_calib.cpp` | `kEdge`, `log_slack`, `z0` |
| Link, `dw/dz`, residuals | `src/logit_calib.cpp` | `evaluate` |
| Damped step and line search | `src/logit_calib.cpp` | loop comments (1) and (2) |
| Reported distance | `src/logit_calib.cpp`, `src/calib_dispatch.hpp` | `solver_obj`, `weight_kl_term` |

---

## History & seminal sources

Deville and Särndal (1992) [devillesarndal1992] introduced a unified framework of calibration estimators parametrised by a distance function G(w, d). The logit distance was presented as "case 6" in their taxonomy: it implies g-weights g_k = w_k/d_k constrained to a user-specified interval [L, U] via an inverse-logit (logistic) link on the dual parameter. The explicit purpose was to eliminate two pathologies of earlier methods: the unbounded linear method (GREG) can produce negative weights or catastrophically large positive ones, and the exponential/raking method prevents negatives but has no upper barrier, leaving estimates exposed to outlier-driven inflation.

Deville, Särndal, and Sautory (1993) [devillesarndalsautory1993] followed immediately with a companion paper focusing on marginal-total calibration (raking on cross-classified tables) and variance estimation, and described the CALMAR SAS macro [sautory1993calmar]. The two papers together — universally cited as "Deville and Särndal 1992" and "Deville et al. 1993" — established the theoretical canon for modern calibration estimation. The 1992 paper has accumulated ~2,000 citations.

Deville was head of the Unit of Statistical Methodology at INSEE (Institut National de la Statistique et des Études Économiques), where the French school of official statistics had been developing reweighting ideas since at least the 1970s (Thionet, Deville 1988, Deville and Särndal 1990). The 1992 paper consolidated and formalised this tradition; Sautory's CALMAR macro was the direct operational implementation.

A 25-year retrospective by Devaud and Tillé (2019) [devaudtille2019] provides a rigorous formalisation of the calibration problem as a convex optimisation problem, proving existence conditions for bounded calibration solutions and comparing the distance functions analytically and in simulation.

---

## Practitioner implementations & use cases

**CALMAR / CALMAR 2 (SAS macro, INSEE).**  
The canonical reference implementation. Developed by Olivier Sautory at INSEE in 1993 [sautory1993calmar], CALMAR (CALage sur MARges) implements linear, raking, and logit distance functions via Newton–Raphson on the dual system. CALMAR 2 extended it with multi-step and domain calibration and improved handling of rank-deficient design matrices via Moore–Penrose pseudoinverse. INSEE used it operationally for virtually all French official household surveys.

**`survey::calibrate(calfun = "logit", bounds = c(L, U))` — R, Lumley [lumley2004survey].**  
The most widely used open-source implementation. `calfun = "logit"` is one of three built-in distance functions (`"linear"`, `"raking"`, `"logit"`); the `bounds` argument is mandatory for logit. The Newton–Raphson solver is exposed as the internal `grake` function; the documentation attributes the algorithm to Deville et al. (1993). Convergence caveats — "calibration with bounds, or on highly collinear data, may fail" — are documented explicitly; `force = TRUE` returns the partially-calibrated design for diagnosis.

**`sampling::calib(method = "logit", bounds = c(low, upp))` — R, Tillé and Matei [tille2016sampling].**  
The `sampling` package implements the same four distance functions as `calib()` (linear, raking, truncated, logit). Bounds default to `c(low = 0, upp = 10)` for the logit and truncated methods. References cite Deville and Särndal (1992) and Deville et al. (1993) directly.

**ReGenesees (`e.calibrate(calfun = "logit")`) — R, Istat / Zardetto.**  
R Evolved Generalized Software for Sampling Estimates and Errors in Surveys, developed by Diego Zardetto at Istat (Italy). Supports linear, raking, and logit distance functions with bounded and partitioned (domain-level) calibration. The `partition` argument decomposes a global calibration problem into independent sub-problems, making logit feasible for very large surveys. Used operationally for the Italian Labour Force Survey (*Indagine Forze di Lavoro*).

**`%SurveyCalibrate` (SAS/STAT macro, SAS Institute).**  
Commercial implementation. Notable for automated bounds search: if L/U are unspecified, the macro minimises U and maximises L iteratively until feasibility is achieved, avoiding the need for manual tuning.

**Bascula (Statistics Netherlands), CLAN (Statistics Sweden), gCALIB (Statistics Belgium).**  
NSI-internal tools all implementing logit as one available calibration function. Adoption is particularly strong in Europe for population surveys requiring non-negative, range-restricted weights.

**Operational use cases.**  
Logit calibration (or bounded variants) is used wherever a practitioner needs a single unified weight vector that is simultaneously (a) always positive, (b) capped to prevent extreme leverage, and (c) exactly matches demographic or administrative margins. Canonical applications:

- **Household and social surveys with nonresponse correction** — SHARE, ESS, GGP and similar panels apply logit calibration to combat unit nonresponse and panel attrition while keeping weights in practitioner-acceptable ranges.
- **Labour force surveys** — Statistics Canada LFS, Istat IFL; bounded weights prevent single respondents from representing implausibly large population fractions.
- **Establishment and business surveys** — BLS and Statistics Canada applications; extreme design weights are endemic in business frames (heavy-tailed size distributions), making upper bounds essential.
- **Population synthesis / synthetic population generation** — spatial microsimulation uses logit-type calibration to fit synthetic populations to census constraints; range restriction prevents degenerate household replication counts.

---

## Known caveats & concerns (literature)

**1. Convergence failure near bounds (saturation).**  
The Newton step scales with the inverse of the logistic derivative σ(1−σ). As a cell weight approaches L or U, σ → 0 or 1 and σ(1−σ) → 0, making the effective Hessian singular and the step size diverge. Deville and Särndal (1992) acknowledge this as a structural limitation: the logit barrier function is asymptotically repulsive but gradient-based methods approaching it lose second-order information. The literature (Devaud & Tillé 2019 [devaudtille2019]; Espuny-Pujol et al. 2018 [espunypujol2018]) treats this as a known numerical pathology requiring safeguards.

**2. Infeasibility with tight bounds.**  
If the interval [L, U] is too narrow relative to the spread required by the margin constraints, no λ satisfying all constraints exists. Devaud and Tillé (2019) provide a rigorous discussion of existence conditions. The practical symptom is algorithm failure before convergence; the `survey::calibrate` documentation states this explicitly. The logit distance acts as a barrier only within the feasible region — if the feasible region is empty, the barrier has no effect and the algorithm diverges. Leafblower stops such a run when it can prove that the region is empty, and returns the best weights reached (status 5).

**3. Choice of L and U.**  
No principled closed-form criterion exists; practitioners use heuristics. The most common approach (documented in Sautory's CALMAR manual and confirmed by the statistical computing literature): (a) first run an unbounded linear calibration to observe the natural g-weight spread; (b) use that spread as a lower bound on what [L, U] must accommodate; (c) then tighten iteratively from a wide starting interval. Automated bound-search (SAS %SurveyCalibrate) minimises U and maximises L algorithmically. The choice is ultimately a policy decision balancing representativeness against weight extreme-value tolerance; no universally optimal selection rule is known.

**4. Comparison with alternatives.**  
When logit is infeasible:
- *Truncated linear*: uses a modified chi-square distance with infinite penalty outside [L, U]. Shares the infeasibility pathology with identical algebraic structure near bounds.
- *Weight trimming (clipping)*: sets a looser feasible interval, solves exactly, then clips extremes and redistributes residual mass. Guaranteed to terminate but breaks exact margin constraints — the calibrated estimates no longer reproduce population totals.
- *Ridge/relaxed calibration*: penalises deviation from margins rather than enforcing hard constraints (Rao et al. 2002; Lesage et al. 2024 [relaxedcalib2024]). Guarantees a bounded, feasible solution at the cost of approximate margin matching; the bias introduced is controlled by the ridge parameter.
- *Global optimisation / always-convergent approaches*: Espuny-Pujol et al. (2018) [espunypujol2018] propose an ℓ₁-minimisation feasibility check followed by an alternate optimisation that degrades gracefully when [L, U] cannot be fully satisfied, avoiding hard failure.

---

## How leafblower deviates

Standard CALMAR-style logit calibration (and its `survey`/`sampling` implementations) operates on observation-level g-weights g_k = w_k/d_k with globally shared [L, U]. Leafblower's implementation diverges in several ways:

**Cell-level bounds.**  
Leafblower applies per-cell bounds `[L_c, U_c]`, which it derives from the two numbers `min_weight` and `max_weight` and the rows of each cell (`cell_box` in `src/cell_table.hpp`). The caller sets no bounds per cell. CALMAR and `survey::calibrate` apply bounds multiplicatively to the individual design weight d_k, which is equivalent only if all d_k are equal.

**Bounds and link on the weight, not on the ratio to the design weight.**  
Standard CALMAR applies the logit link to the *ratio* g_k = w_k/d_k and bounds that ratio. Leafblower bounds the weight itself and puts the design mass at the centre of the link: `w_c = L_c + (U_c − L_c)·σ(z₀_c + Σ_k λ_k)`. The two agree when all design weights are equal. With unequal design weights they give different weights that meet the same targets. A version with the exact scale factor of the Deville–Särndal distance per cell was tested. That factor goes to infinity as the design mass nears a bound, and the version needed 2.2 times the steps or failed on 105 of 465 solvable problems.

**Damped Newton step and a line search on the dual.**  
Standard CALMAR and `survey::calibrate` (`grake.R`) take the undamped Newton step. Leafblower adds the damping `|b|/4` and halves a step that goes too far past the maximum along its direction. Without the damping, solvable problems need fewer steps (median 8 instead of 11 in one test set), but out of reach of the targets the fit is worse by more than 10% in 239 of 339 problems.

---

## References

[devillesarndal1992] Deville, J.-C. and Särndal, C.-E. (1992). Calibration estimators in survey sampling. *Journal of the American Statistical Association*, **87**(418):376–382. DOI: 10.1080/01621459.1992.10475217

[devillesarndalsautory1993] Deville, J.-C., Särndal, C.-E., and Sautory, O. (1993). Generalized raking procedures in survey sampling. *Journal of the American Statistical Association*, **88**(423):1013–1020. DOI: 10.1080/01621459.1993.10476369

[sautory1993calmar] Sautory, O. (1993). La macro CALMAR: redressement d'un échantillon par calage sur marges. Document de travail, Institut National de la Statistique et des Études Économiques (INSEE), Paris. (Internal technical report; described in Deville et al. 1993.)

[lumley2004survey] Lumley, T. (2004). Analysis of complex survey samples. *Journal of Statistical Software*, **9**(8):1–19. DOI: 10.18637/jss.v009.i08

[tille2016sampling] Tillé, Y. and Matei, A. (2021). *sampling: Survey Sampling*. R package version 2.10. URL: https://cran.r-project.org/package=sampling. Methods based on Tillé, Y. (2020). *Sampling and Estimation from Finite Populations*. Wiley.

[devaudtille2019] Devaud, D. and Tillé, Y. (2019). Deville and Särndal's calibration: revisiting a 25-years-old successful optimisation problem. *TEST*, **28**(4):1033–1065. DOI: 10.1007/s11749-019-00681-3

[espunypujol2018] Espuny-Pujol, F., Morrissey, K., and Williamson, P. (2018). A global optimisation approach to range-restricted survey calibration. *Statistics and Computing*, **28**(2):427–439. DOI: 10.1007/s11222-017-9739-5

[relaxedcalib2024] Lesage, É. et al. (2024). Relaxed calibration of survey weights. *Survey Methodology*, **50**(2). URL: https://www150.statcan.gc.ca/n1/en/catalogue/12-001-X202400200012
