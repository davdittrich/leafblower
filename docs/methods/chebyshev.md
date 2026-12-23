---
type: Method
title: "chebyshev"
description: "Interior-point method that makes the largest margin error as small as possible."
tags: [method, minimax]
generated: { by: claude-code/claude-opus-5-6, at: "2026-12-23T22:50:50+01:00" }
sources:
  - id: chebyshev
    resource: https://github.com/davdittrich/leafblower/blob/master/src/chebyshev.cpp
---

# CHEBYSHEV — Mehrotra Interior-Point Method on the Minimax Calibration LP

> Enum: `RK_ALG_CHEBYSHEV = 5`
> Source: `src/chebyshev.cpp`, `src/chebyshev.hpp`

## Overview

The only **interior-point / linear-programming** solver in the suite. It minimises the **worst-case (Chebyshev / L∞) margin error**: the largest difference between a weighted share and its target, subject to the weight bounds. It uses **Mehrotra's predictor–corrector** primal-dual method with a damped second-order term.

## Mathematical formulation

### Objective — minimax LP

All quantities are shares of `n`: `x[c] = X[c] / n` for the cells, `t` for the targets.

```
min_{x, δ}   δ
s.t.   | (A x)[m] − t[m] | ≤ δ       for every margin category m
       l_c ≤ x[c] ≤ u_c              (cell box)
       Σ_c x[c] = 1
```

`A` is the 0/1 matrix of cells and margin categories. A large enough `δ` meets every margin row, so the LP has a solution whenever the box can hold the total `n`.

### Interior-point step (`src/chebyshev.cpp`)

The pairs (slack, multiplier) are `(x − l, zl)`, `(u − x, zh)`, `(δ − r, p)` and `(δ + r, q)` with `r = A x − t`. `ν` is the multiplier of `Σ x = 1`.

```
D    = 1 / (zl/sl + zh/sh)            one value per cell
Π    = 1 / (p/su + q/sd)              one value per margin category
K dλ = rhs,   K = A D Aᵀ − e eᵀ / d0 + [Π],   e = A D 1,   d0 = 1ᵀ D 1
[Π]  = diag(Π) − Π Πᵀ / Σ Π           per margin, with one reference category
σ    = min( (μ_aff / μ)³ , 1 )
target of each pair:   s·y = σ μ − f · Δs_aff · Δy_aff  (Mehrotra's second-order term, damped)
f    = min(α_p, α_d) of the predictor step
```

A cell sits in one category of every margin, so the Newton matrix of the cells is not diagonal. The step eliminates the cells through `D` and keeps `[Π]` in the matrix of the margins. This is the exact Newton direction. The slacks are updated with the step and are never recomputed by subtraction, so they keep their relative accuracy at a bound.

The rows of a margin without missing values have a known sum, so `K` needs one reference category (a unit row) in each such margin. A margin with missing values has no known sum and no reference. In such a margin, `(A x)[m]` is a share of the non-missing weight, a ratio of two sums. Each step uses its derivative at the last `x`.

The term `−f · Δs_aff · Δy_aff` is Mehrotra's cross-term, damped by the part `f` of the first step that fits. A full-size term can be far larger than the products, and then the second step has almost no length. The idea of a damped corrector is from Colombo and Gondzio (2008). **Do not "fix" it** (see `CLAUDE.md`).

### Lower bound and stop

Any `(a, ν)` with `‖a‖₁ ≤ 1` bounds the minimax error from below: `ν − tᵀa + min_{l ≤ x ≤ u} (Aᵀa − ν)ᵀ x`. The solver takes `a = p − q`, scales it, and rounds the bound down. The gap is the smallest max error of a candidate minus the largest bound.

## Architecture

```mermaid
flowchart TD
    A[design weights: candidate 0] --> B[ORIS warm start: one candidate]
    B --> C{meets the tolerance?}
    C -- yes --> J[return_best]
    C -- no --> D[start on the segment from l to u, inside the box]
    D --> E{gap at most 1e-6 of the error #40;1e-5 with missing rows#41;, or no progress, or budget spent?}
    E -- yes --> K{metric max_err, and M not done?}
    K -- no --> J
    K -- yes --> M[hold the max error; the same steps lower the margin KL]
    M --> J
    E -- no --> F[predictor, then corrector with one Cholesky factor]
    F --> G[step, 0.995 of the way to the boundary]
    G --> H[score the step as a candidate]
    H --> C2{meets the tolerance?}
    C2 -- yes --> J
    C2 -- no --> E
```

- **Warm start**: up to 50 ORIS sweeps. Its winner is a candidate, not the start of the interior-point steps. It sits on the bounds, and a start there blocks the steps and makes the result depend on its last bits.
- **Returned weights**: the best candidate of the selected metric (`BestExit`, `return_best` in `src/calib_dispatch.hpp`). The candidates are the start weights, the best sweep of the ORIS warm start and every interior-point step of the first part. The second part (margin KL) offers one result, at its end. Each is scored on the weights the exit would return for it. Equal `max_err` or `mean_err` values, up to rounding, are a tie, and the smaller margin KL wins.
- **Step cap**: `max_iterations` covers the ORIS sweeps plus the interior-point steps. A warm start that spends the whole budget leaves no interior-point step, and the run returns the best weights of the warm start.
- **Status**: 0 when the returned weights meet the tolerance, 4 when the budget is spent, 1 when the linear system breaks down (the best weights reached are returned). A capped problem without a solution normally ends with 5: no weights within the caps can have a max error more than about 1e-6 (1e-5 with missing rows) lower, relative. A run also stops with 5 when rounding ends its progress, and the result does not say which. So status 5 alone is no proof of the optimum.
- `convergence_solver_objective` is the max error of the returned weights.

## Advantages

- **Minimax optimality**: directly minimises the *worst* margin error — the right objective when you care about the largest discrepancy, not average fit.
- Few steps: the full stepstone data (9 margins) at cap 5 needs 19 interior-point steps.
- Handles the box constraints natively as LP inequalities.

## Drawbacks

- **Heaviest per-iteration cost**: forms and factorises a normal-equation system each step.
- Minimax ignores the design weights. With metric `max_err`, a second stage takes nearly the lowest margin KL at the max error that the first stage reached. With another metric, or when the budget ends the first stage, this stage does not run.
- An optimum may not be unique. The max error is reproducible; single weights can differ between builds.
- Missing values make `K` close to singular when cells of rows with missing values sit on bounds. Reachable targets then can end near 1e-8 instead of the tolerance, or with status 1.

## Mathematical guarantees and proofs

| Claim | Status | Basis |
|-------|--------|-------|
| LP has the stated minimax optimum | **Strong** | Standard LP duality; the formulation is an exact minimax LP. |
| Lower bound on the minimax error | **Strong** | Weak duality; the bound is rounded down. |
| Mehrotra's method converges fast on well-posed LPs | **Strong in practice** | Mehrotra (1992); Wright, *Primal-Dual Interior-Point Methods*. Mehrotra's variant has no general polynomial bound. |
| Optimum reached on calibration LPs | **Measured** | 19,927 of 19,928 random inputs end within 1.001 of the LP minimum (HiGHS); the other one missed a minimum of 0 by 1.6e-8. |
| Second-order term | **Strong** | The target of each pair is `σμ − f·Δs_aff·Δy_aff`, `f = min(α_p, α_d)`. Mehrotra (1992) has `f = 1`. |

## Code references

| Component | File | Key symbols |
|-----------|------|-------------|
| Interior-point loop | `src/chebyshev.cpp` | `chebyshev_ipm` |
| Newton solve | `src/chebyshev.cpp` | `newton`, `D`, `Pi`, `ref` |
| Second-order term | `src/chebyshev.cpp` | `cl`, `ch`, `cu`, `cd` |
| Lower bound and stop | `src/chebyshev.cpp` | `lb`, `gap`, `kGap`, `kPatience` |
| Cholesky factor | `src/calib_linalg.cpp` | `cholesky_factor_upper` |
| Best candidate | `src/calib_dispatch.hpp` | `BestExit`, `return_best` |

---

## History & seminal sources

Mehrotra's predictor–corrector method was introduced in 1989 (circulated as a technical report) and published in 1992 as [mehrotra1992]. It belongs to the primal–dual interior-point family that emerged after Karmarkar's 1984 polynomial-time projective algorithm reignited interest in interior-point methods for LP. The predictor–corrector variant is a second-order Newton method on the perturbed KKT system: a pure affine-scaling (predictor) step is computed first at σ = 0, then a centering/correction (corrector) step uses the affine step length α_aff to adaptively set σ = (μ_aff/μ)³ and adds a second-order Taylor correction −Δs_aff·Δy_aff to the complementarity residual. The combined step achieves superlinear (often near-quadratic) local convergence on non-degenerate problems while requiring only one Cholesky factorization per iteration (the corrector reuses the predictor's factors).

Among the earliest production implementations were Lustig, Marsten, and Shanno (OB1 solver, 1989–1994), who demonstrated the framework achieved ~40% fewer iterations and ~2× wall-clock speed-up over first-order path-following methods on Netlib benchmark problems. The broader theoretical treatment — path-following algorithms, potential-reduction methods, infeasible-interior-point variants, superlinear convergence theory, and extensions to semidefinite and monotone complementarity problems — is consolidated in [wright1997primaldual]. Chapter 16 of [nocedalwright2006] describes Mehrotra's algorithm as "the basis of much of the current generation of LP software" and provides a convergence analysis of the long-step path-following precursor.

The LP reformulation of minimax (L∞) problems — introducing a scalar slack δ so that max_m |error_m| ≤ δ becomes a linear constraint — is classical Chebyshev approximation theory, traceable to Chebyshev (1853) via the equioscillation theorem. Its use as a *survey calibration* objective is a recent development; it appears as a component of soft / stable-balancing-weights frameworks, primarily through the optweight R package (Greifer, SBW method of [zubizarreta2015]) and the literature on high-dimensional survey calibration.

---

## Practitioner implementations & use cases

The Mehrotra predictor–corrector algorithm is the interior-point engine in virtually every major LP solver:

- **HiGHS** [huangfuhall2018] — open-source (MIT), C++, sparse LP/MIP/QP. HiGHS originally shipped IPX (iterative Krylov/PCG IPM for dense-column robustness) as its interior-point component; a direct-factorization regularised IPM (HiPO, Zanetti & Gondzio 2025) was added more recently. Primary use cases: large-scale energy-systems modelling (GenX, PyPSA), general-purpose sparse LP.

- **MOSEK** — commercial; specialises in semidefinite, second-order-cone, and quadratically constrained programming. Interior-point kernel is a Mehrotra-style predictor–corrector on the homogeneous self-dual model.

- **Gurobi / CPLEX** — commercial; both expose a "Barrier" method that is a Mehrotra predictor–corrector variant, used alongside dual simplex for large-scale LP/MIP in logistics, finance, and energy.

- **Clarabel** [goulartchen2026] — open-source (Rust + Julia/Python/R interfaces); uses a homogeneous self-dual embedding to handle quadratic objectives directly without epigraphical lifting. For LP it executes Mehrotra predictor–corrector on the normal equations with sparse Cholesky. The R package `optweight` calls Clarabel (or OSQP) to solve the stable-balancing-weights problem including the L∞ minimax norm.

- **GLPK / CLP** — legacy open-source simplex-first solvers; both include an IPM but are substantially slower (CLP ~2.5×, GLPK ~58× vs. Gurobi on typical benchmarks). Use cases: academic baseline, lightweight embedded scenarios.

L∞ minimax calibration as a *survey weighting* application is comparatively uncommon in deployed production software. Traditional Deville–Särndal calibration (GREG / L₂ chi-squared distance, [devillesarndal1992]) and raking (relative entropy / logit) dominate practitioner toolkits (SAS CALMAR, R `survey`/`ReGenesees`). The optweight package is the primary open-source tool supporting the minimax norm explicitly; it delegates to an off-the-shelf conic solver.

---

## Known caveats & concerns (literature)

The following limitations are documented across [mehrotra1992], [wright1997primaldual], [nocedalwright2006], and the HiGHS/Clarabel literature:

1. **Asymptotic ill-conditioning.** As μ → 0 the scaling matrix Θ = XS⁻¹ has entries diverging to 0 or ∞ (primal and dual variables separate toward the complementary partition). The condition number of the normal equations AΘAᵀ grows as O(μ⁻²). Standard 64-bit arithmetic limits practical termination tolerances to ~10⁻⁸; tighter tolerances require extended precision or regularisation. Nocedal & Wright (§14.2) note that most production codes stop at 10⁻⁸ for this reason.

2. **Degeneracy / strict feasibility failure.** When strict complementarity does not hold at the solution (degenerate optimal face), the Jacobian of the KKT conditions is singular at the optimum. The algorithm loses superlinear convergence and falls back to linear convergence, yielding lower-accuracy solutions. Capped calibration problems often have such optima.

3. **Dense normal-equation fill-in.** A single dense column in A makes AΘAᵀ fully dense, causing O(m³) factorization cost. Production solvers handle this via Sherman–Morrison–Woodbury updates to isolate dense columns (see Wright Ch. 11, Nocedal & Wright §16.7). leafblower eliminates the two dense rows (δ and ν) by hand: ν through `e eᵀ / d0`, δ through one more solve with the same factor.

4. **Scaling sensitivity.** Without prior row/column equilibration (e.g., Ruiz scaling or MC64 matching permutations), poorly scaled constraint data produces near-singular normal equations regardless of algorithm correctness. First-order methods (PDHG, cuPDLP) are more sensitive; direct-factorization IPMs tolerate moderate ill-conditioning but not extreme magnitude differences.

5. **No graceful divergence on infeasible/unbounded inputs.** The standard predictor–corrector diverges (infeasibility residuals blow up) when presented with an infeasible LP; crossover from an interior-point solution to an exact vertex can fail under high degeneracy.

6. **Crossover cost.** IPM converges to a dense interior-point solution; computing an exact basic feasible solution (vertex) requires a crossover phase that can be as expensive as the IPM itself under degeneracy. leafblower omits crossover — it uses the interior-point cell masses directly, which is appropriate for calibration (a continuous weight problem) but not for strict LP optimality certification.

---

## How leafblower deviates

leafblower implements a **bespoke** Mehrotra predictor–corrector rather than calling an off-the-shelf LP solver (HiGHS, MOSEK, Clarabel). The specific departures from textbook Mehrotra and from black-box solver practice are:

**Structural exploits (better than generic):**
- The constraint matrix A is a 0/1 cell-margin incidence matrix (each cell belongs to at most one category per margin). `A D Aᵀ` costs O(K²·M_cell) and has the size of the number of categories, not of cells.
- δ and ν are eliminated by hand, so each step needs one Cholesky factorisation.
- One reference category per margin removes the exact singularity from the known margin sums.
- No crossover: calibration weights are continuous masses, and the interior-point solution is the deliverable.
- The second-order term is scaled by `min(α_p, α_d)` of the predictor step.

**Engineering departures (compared to production solvers):**
- **Scaling.** The problem is stated in shares, and `K` is scaled to a unit diagonal. There is no Ruiz or MC64 equilibration.
- **No change of strategy on a stall.** Production solvers increase the regularisation or switch to simplex. leafblower stops after 8 steps without progress (2 when the gap is below 1e-4 of the error) and returns the best candidate.
- **Best candidate by the selected metric.** The steps minimise the max error; `metric` selects among the candidates.
- **No homogeneous self-dual embedding.** The LP is always feasible once the box can hold the total, and `solver_setup_ct` checks that before the solver runs.

---

## References

[devillesarndal1992] Deville, J.-C. and Särndal, C.-E. (1992). Calibration estimators in survey sampling. *Journal of the American Statistical Association*, 87(418), 376–382. doi:10.2307/2290268


[goulartchen2026] Goulart, P. J. and Chen, Y. (2026). Clarabel: An interior-point solver for conic programs with quadratic objectives. *Mathematical Programming Computation*. doi:10.1007/s12532-026-00320-7. URL: https://arxiv.org/abs/2301.01312

[huangfuhall2018] Huangfu, Q. and Hall, J. A. J. (2018). Parallelizing the dual revised simplex method. *Mathematical Programming Computation*, 10(1), 119–142. doi:10.1007/s12532-017-0130-5. URL: https://highs.dev/

[mehrotra1992] Mehrotra, S. (1992). On the implementation of a primal-dual interior point method. *SIAM Journal on Optimization*, 2(4), 575–601. doi:10.1137/0802028. URL: https://epubs.siam.org/doi/10.1137/0802028

[nocedalwright2006] Nocedal, J. and Wright, S. J. (2006). *Numerical Optimization* (2nd ed.). Springer. doi:10.1007/978-0-387-40065-5. ISBN: 978-0-387-30303-1

[wright1997primaldual] Wright, S. J. (1997). *Primal-Dual Interior-Point Methods*. SIAM. doi:10.1137/1.9781611971453. ISBN: 978-0-89871-382-4

[zubizarreta2015] Zubizarreta, J. R. (2015). Stable weights that balance covariates for estimation with incomplete outcome data. *Journal of the American Statistical Association*, 110(511), 910–922. doi:10.1080/01621459.2015.1023805
