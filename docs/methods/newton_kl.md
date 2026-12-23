---
type: Method
title: "newton_kl"
description: "Damped Newton method on the dual of the bounded raking problem."
tags: [method, kl]
generated: { by: claude-code/claude-opus-5-6, at: "2026-12-23T22:50:50+01:00" }
sources:
  - id: newton_calib
    resource: https://github.com/davdittrich/leafblower/blob/master/src/newton_calib.cpp
---

# NEWTON-KL — Damped Newton on the Dual of the Bounded KL Problem

> Enum: `RK_ALG_NEWTON_KL = 11`
> Source: `src/newton_calib.cpp`, `src/newton_calib.hpp`

## Overview

A **second-order (Newton) solver for KL calibration within weight bounds**. It works on the dual, with one coordinate per category. Every step gives weights that keep the bounds and sum to n, so any step can be returned. When no weights within the bounds meet the targets, the same steps lower the KL divergence of the margins, and the solver stops when it has proved that little room is left (with missing rows: when the fit is flat).

## Mathematical formulation

### Problem

```
min KL(x ‖ d)   subject to   S(x) = n·T,   Σ x = n,   lo ≤ x ≤ hi
```

`d` are the design weights and `S(x)` are the category totals. A unit is a cell (one combination of the margin categories). It is a row when `bounds_mode = "unit"` and design weights differ within a cell.

### Point

```
v(λ) = d · exp(Aᵀλ)
x(λ) = clamp(g·v(λ), lo, hi),   g such that Σ x = n        (kl_box_project_all)
```

`x(λ)` is the KL projection of `v(λ)` onto the bounds at total n. The exponent is clipped at ±700.

### Step

```
G   = S(x)/n − T                                     gradient
F   = the mass of the units strictly between their bounds,  W = Σ F
H   = Cov_F(categories) + μ · diag(S/n) + ridge_lambda · I   damped Hessian
δ   = H⁻¹ G                                          Cholesky, after scaling H to a unit diagonal
λ ← λ − α·δ                                          α halves from min(1, 10 / range(Aᵀδ))
```

- **Scaling.** The unit diagonal keeps very small categories in the step. An eigenvalue cutoff, as in the earlier version, dropped them.
- **Damping.** μ starts at .01 and falls to a third after a full step. After a shorter step it rises by at most 10 times. In a margin with missing rows, the matrix is that of the rows `S_j − t_j D`, with `D` the weight of the rows with a value. The damping stays on the diagonal.
- **Line search.** The decrease of the dual is `α·G'δ − B`. `B` is a Bregman distance and a sum of terms that are never negative. A step is accepted when `B ≤ (1 − 10⁻⁴)·α·G'δ`. With missing rows, it is also accepted when `B/n` is at most the rounding level of the KL. No difference of two dual values is computed, so steps below the rounding error of the dual still count.
- **No cancellation.** The diagonal of the covariance is `f·f_rest/W`, with `f_rest` summed over the other categories.

### Stop

1. The selected metric meets its tolerance and the largest share error is below `tol_abs`: status 0.
2. **Tangent bound.** The margin KL is convex in x, so its tangent at the current weights, minimized over the bounds at total n, is a lower bound for every possible fit. The run stops when the bound proves that no weights within the bounds have a margin KL more than 1% lower: status 5. With missing rows the bound ends no run: the run stops when the margin KL stays within 1% for some steps, without a proof of the room left.
3. The margin KL is below its rounding level, or no step length lowers the dual: status 5.
4. `max_iterations` is spent: status 4. A numerical failure gives status 1 and the best weights reached.

With `metric = "l1_weight"` the rounding level does not end a run, because this metric measures the steps and not the fit. The tangent bound covers `marginal_kl`. When the user names another metric, the run returns its best value among the steps, and that metric can still have room.

## Architecture

```mermaid
flowchart TD
    A[dispatch_solver] --> B[project d onto the bounds at total n]
    B --> C{metric within tolerance?}
    C -- yes --> L[return_best]
    C -- no --> D{tangent bound: at most 1% left? With missing rows: fit flat?}
    D -- yes --> L
    D -- no --> E[damped Hessian, unit diagonal, Cholesky]
    E --> F[line search: project each trial onto the bounds]
    F -- accepted --> G[score the weights: BestExit]
    F -- no step length helps --> L
    G --> C
```

The exit is the one of all methods: `BestExit` keeps the best weights by the selected metric, `return_best` returns them, and `regate_on_selected_metric` sets the status from their metric.

## Advantages

- **Few steps**: 5 to 30 on most problems, where first-order methods need hundreds.
- **Bounds hold at every step**, so a larger budget never returns a worse fit.
- **Tiny categories and design weights** stay in the solve.
- **A stop with a proof** when the targets are out of reach and no rows are missing.

## Drawbacks

- One Cholesky factorization per step, cubic in the number of categories.
- One projection of all units per trial step. With bounds per row this costs a pass over the rows.
- Design weights near 1e-300 need steps of λ in the hundreds. A step changes `Aᵀλ` by at most 10, so such a run can spend 100 steps or more.

## Mathematical guarantees and proofs

| Claim | Status | Basis |
|-------|--------|-------|
| The dual is concave; its maximum gives the bounded KL solution when one exists | **Strong** | Convex duality of KL projection onto a polyhedron (Deville–Särndal 1992 for the unbounded form). |
| Every returned weight vector keeps the bounds and sums to n | **Strong** | Each point is the output of the projection; the entry check rejects bounds that cannot hold n. |
| The tangent bound is valid | **Strong** | The margin KL is convex in x; any multiplier of the total gives a lower bound. |
| Local quadratic convergence when no unit is on a bound | **Strong** | Standard Newton theory; μ goes to 0 with full steps. |
| Without a solution, the steps reach the lowest margin KL within the bounds | **Measured, not proved** | The damping has the weights of the first-order conditions of the margin KL. In random problems without a solution the fit was within 1% of the best of `oris` and `sinkhorn`, or better. |

## Code references

| Component | File | Key symbols |
|-----------|------|-------------|
| Point | `src/newton_calib.cpp` | `project`, `kl_box_project_all`, `bulk_exp_clipped` |
| Tangent bound | `src/newton_calib.cpp` | `gap`, `kGap` |
| Hessian | `src/newton_calib.cpp` | `MarginGroups::normal_equations`, `sc`, `mu`, `cholesky_factor_upper` |
| Line search | `src/newton_calib.cpp` | `B`, `kMove` |
| Exit | `src/calib_dispatch.hpp` | `BestExit`, `return_best`, `regate_on_selected_metric` |

---

## History & seminal sources

The problem leafblower's Newton-KL solver addresses has three intellectual lineages:

**Maximum-entropy / KL calibration distance.**  
Ireland and Kullback [irelandkullback1968] provided the information-theoretic foundation: minimising the directed Kullback-Leibler (backward KL) divergence from uniform weights subject to fixed marginal constraints is equivalent to the Iterative Proportional Fitting (raking) procedure introduced by Deming and Stephan (1940). They proved the resulting estimator is consistent, asymptotically normal, and efficient.

**Survey calibration as unified convex optimisation.**  
Deville and Särndal [devillesarndal1992] cast calibration as a single constrained convex optimisation over weight-distance functions, proved that the exponential (raking-ratio) method corresponds exactly to KL divergence, and showed that optimal weights are obtained by solving a *dual* system of nonlinear equations for Lagrange multipliers — the form leafblower attacks directly with Newton steps on `g(λ)`. They also proved all such calibration estimators are asymptotically equivalent to the GREG estimator.  
Deville, Särndal and Sautory [devillesarndalsautory1993] extended the framework to generalised raking on marginal totals and variance estimation; they proved that exponential calibration on two categorical margins recovers classical raking exactly.

**Newton-type dual solvers for calibration.**  
Algorithm 1 of Deville and Särndal [devillesarndal1992] already proposed Newton-Raphson on the dual, with each step being the update `λ ← λ + (XᵀTX)⁻¹(t − t̂)`. This is the direct ancestor of plain `survey::calibrate` (Newton-Raphson path) and all subsequent practitioner implementations. The dual is strictly concave when the Hessian `H = XᵀWX` is positive definite, which makes Newton the natural solver and motivates the regularity conditions explored in [devaudtille2019].

**Damped Newton steps.**  
Levenberg–Marquardt damping and trust-region steps are two views of one method; Conn, Gould and Toint [conngouldtoint2000] give the theory. The earlier version of this solver used the truncated conjugate gradients of Steihaug [steihaug1983] in the space of the kept eigenvalues.

---

## Practitioner implementations & use cases

All major survey calibration packages implement Newton-Raphson on the dual, with step-halving when a domain constraint is hit.

| Implementation | Notes |
|---|---|
| R `survey::calibrate` [lumley2004survey] | Newton-Raphson (all bounded/nonlinear methods); Deville–Särndal (1993) algorithmic basis; drops collinear columns automatically. Reference implementation for the field. |
| R `ReGenesees::e.calibrate` (Zardetto, ~2015) | Newton-Raphson with `maxit=50` default; `partition` argument factorises the problem by sub-population domain to manage memory at Istat scale. |
| R `GECal::GEcalib` (Kwon, Kim & Qiu, 2024) | Generalised entropy calibration; delegates to `nleqslv` (Newton or Broyden); handles ML-derived auxiliary predictors and debiasing constraints. |
| SAS `%SurveyCalibrate` (An, 2020) | Newton-Raphson in SAS/IML; exponential/logit/truncated-linear methods; auto-generates replicate weights. |
| CALMAR/CALMAR2 (Sautory, INSEE) | Original production macro; iterative Newton on margins; widely used in French official statistics and copied internationally. |
| Python `GECal` / `pycalibrate` | Wrappers calling `scipy.optimize` Newton/quasi-Newton. |

**Use cases:** post-stratification weight adjustment, nonresponse correction, frame undercoverage adjustment, domain estimation, calibration to census totals, entropy balancing for causal inference (Hainmueller 2012).

---

## Known caveats & concerns (literature)

The following failure modes are documented in the survey calibration literature [devillesarndal1992; devaudtille2019; lumley2004survey]:

1. **Rank deficiency / collinear margins.** The Newton Hessian `H = XᵀWX` is singular when the sample design matrix is rank-deficient (empty cells, perfectly collinear auxiliary variables, over-determined margin system). Standard implementations either fail or drop columns; `survey::calibrate` explicitly warns "Calibration with bounds, or on highly collinear data, may fail." [lumley2004survey] Increasing the number of calibration constraints strictly reduces the set of feasible solutions; parsimonious variable selection is therefore required.

2. **Infeasibility under tight bounds.** When box constraints (lower/upper weight bounds) are added, the feasible region shrinks. If bounds are too tight relative to the sample and control totals, no solution exists and Newton diverges [devillesarndal1992; devaudtille2019].

3. **Domain restriction violation ("improper" calibration functions).** Raking/exponential calibration is globally defined (exponential never goes negative), but empirical-likelihood and hyperbolic distance functions have domain restrictions. A full Newton step can cross a singularity; step-halving / backtracking is mandatory [devillesarndalsautory1993].

4. **Non-convergence in near-saturating / high-dimensional regimes.** When calibration constraints saturate the degrees of freedom (many fine-grained interactions, near-empty cells), weights become extreme, the Hessian eigenspectrum becomes ill-conditioned, and convergence stalls. Newton can diverge or cycle in this regime; IPF / raking or ORIS are better suited [devillesarndal1992].

5. **Quadratic convergence only near the solution.** Newton guarantees quadratic local convergence under a positive-definite Hessian at the optimum; globally the Hessian can be near-singular during early iterations, making the pure Newton step unreliable without damping.

---

## How leafblower deviates

Standard practitioner implementations (e.g., `survey::calibrate`) apply plain Newton-Raphson:

```
λ ← λ + (XᵀWX)⁻¹ (t − t̂)
```

with a direct solve and optional step-halving. This solver differs in four ways:

| Deviation | Leafblower | Practitioner standard | Cost |
|---|---|---|---|
| **Bounds** | Every point is projected onto the bounds at total n | Bounds enter through the distance function, or not at all | One projection per trial step |
| **Damping** | μ times the achieved shares, on a Hessian with unit diagonal | None | None measured |
| **Line search** | On a sum of non-negative terms | Step-halving on the residual, or none | One extra pass over the units |
| **Targets out of reach** | Returns the best weights within the bounds, with a proof of the room left when no rows are missing | Fails or diverges | One tangent bound per step |

On problems without bounds and with a solution, `survey::calibrate` solves the same problem.

---

## References

[devillesarndal1992] Deville, J.-C. and Särndal, C.-E. (1992). Calibration estimators in survey sampling. *Journal of the American Statistical Association*, 87(418), 376–382. doi: 10.1080/01621459.1992.10475217

[devillesarndalsautory1993] Deville, J.-C., Särndal, C.-E. and Sautory, O. (1993). Generalized raking procedures in survey sampling. *Journal of the American Statistical Association*, 88(423), 1013–1020.

[steihaug1983] Steihaug, T. (1983). The conjugate gradient method and trust regions in large scale optimization. *SIAM Journal on Numerical Analysis*, 20(3), 626–637. doi: 10.1137/0720042

[conngouldtoint2000] Conn, A. R., Gould, N. I. M. and Toint, P. L. (2000). *Trust-Region Methods*. MPS-SIAM Series on Optimization. Society for Industrial and Applied Mathematics, Philadelphia. doi: 10.1137/1.9780898719857

[lumley2004survey] Lumley, T. (2010). *Complex Surveys: A Guide to Analysis Using R*. John Wiley & Sons, Hoboken, NJ. (R package: `survey`, CRAN, doi: 10.32614/CRAN.package.survey)

[irelandkullback1968] Ireland, C. T. and Kullback, S. (1968). Contingency tables with given marginals. *Biometrika*, 55(1), 179–188.

[devaudtille2019] Devaud, D. and Tillé, Y. (2019). Deville and Särndal's calibration: revisiting a 25-years-old successful optimization problem. *TEST*, 28(4), 1033–1065. doi: 10.1007/s11749-019-00681-3
