---
type: Method
title: "greg"
description: "Linear calibration (generalized regression estimator) with weight bounds."
tags: [method, chi-square]
generated: { by: claude-code/claude-opus-5-6, at: "2026-12-23T22:50:50+01:00" }
sources:
  - id: greg
    resource: https://github.com/davdittrich/leafblower/blob/master/src/greg.cpp
---

# GREG — Generalized Regression Estimator (linear method)

> Enum: `RK_ALG_GREG = 6`
> Source: `src/greg.cpp`, `src/greg.hpp`

## Overview

`greg` is the linear calibration estimator of Deville & Särndal (1992) with bounds. It returns the weights nearest to the design weights in the chi-square distance that meet the targets. Without active bounds this is the known formula `w = d (1 + xᵀλ)`.

When no weights within the bounds meet the targets, it returns the weights with the smallest Pearson chi² of the margins and status 5.

## Mathematical formulation

Cells `c` have design mass `d_c`, bounds `L_c`, `U_c` and mass `x_c`. `S_a` is the mass of category `a` and `t_a = n T_a` its target.

```
targets can be met:     min  Σ_c (x_c − d_c)² / d_c      s.t.  S = t,  Σ x = n,  L ≤ x ≤ U
targets cannot be met:  min  Σ_a (S_a − t_a)² / t_a      s.t.  Σ x = n,  L ≤ x ≤ U
                        and among these x the one nearest to d
```

The solution has the form

```
x_c = clamp( d_c (1 + Σ_k λ[k, g_k(c)] + ν), L_c, U_c )
```

with one multiplier `λ` for each category and one scalar `ν` for the total.

### Method

The augmented Lagrangian method solves both problems with one loop (Chiche and Gilbert 2016). A round finds the change `a` of `λ` with a penalty `ε/2 Σ t a²`. It does so by Newton steps with an exact line search (Li and Swetits 1997).

- **Total**: each evaluation of `x` solves for `ν`, a piecewise linear equation in one unknown. Thus every iterate has the total `n` and is inside the bounds.
- **Matrix**: `N = A D Aᵀ + ε diag(t)` over the free cells, scaled to a unit diagonal, then a Cholesky factorization. No fixed shift is added, so categories with a small mass keep their digits.
- **Penalty**: `ε` starts at 1e-6. A few steps then solve a problem without active bounds. If bounds are active, the solver starts again at 0.1. It divides `ε` by 100 after each round while `ε` is above 1e-6, and then after each round that gains less than a factor of 10, down to 1e-14.
- **Light cells**: at the last `ε`, a round moves the multiplier of a light cell by a small amount, always in the same direction. When a round no longer improves the fit, the solver does one line search along that direction without the penalty.

### Stop

After each round the solver computes an upper bound for the distance to the smallest chi² of the margins (a linear program over the bounds, solved in closed form). The run ends when

- this bound is at most 1e-9 of the present chi², or
- the bound is at rounding level and the selected metric meets its tolerance or the fit no longer improves, or
- the fit no longer improves at the last `ε` and the bound is at most 1e-3 of the present chi².

**Missing rows**: `S_j` is then compared with `t_j D`, where `D` is the weight of the rows with a value. The chi² of the margin is `n Σ (S_j / D − t_j)² / t_j`. It is not convex, because `D` changes with the weights. The bound still proves that no weights meet the targets. After this proof, each round minimizes the quadratic that has the value and the slope of the chi² at the last point, and `ε` falls by the factor .15 in place of 100. The run then ends when no weights lower the chi² by more than .1% to first order, or when a round at the last `ε` gains nothing. This is a local result: neither exit proves the smallest chi².

`S_j = t_j D` also holds at `D = 0`, so the closest weights can leave a margin without weight. When a round ends there and no step met the tolerance, the solver starts these rounds again at the design weights. The chi² does not depend on `D`, so they keep weight in the margin.

A bound below the present chi² proves that no weights meet the targets. A problem with a solution therefore never ends with status 5 because of a slow phase. It ends with status 0, or with status 4 when `max_iterations` is spent.

A run does not stop at the first step that meets the tolerance. It continues to the exact weights.

### Targets of 0

Rows of a category with target 0 stay at their lower bound. They hold more only when all other rows are at the upper bound. This also holds when no weights meet the targets: the term `(S − t)² / t` has no finite value for `t = 0` and `S > 0`. The reported `chi2` leaves such a category out, so it would not show weight there.

### Limits

- Cells with less than 1e-13 of the total design weight share a target equally, not in the ratio of their design weights. Margins, bounds and total stay exact. A limit of 1e-14 was measured on 15,000 small problems with light cells: 13 instead of 3 miss the smallest chi², with 60% more steps.
- A row with less than 1e-13 of the design weight of its cell counts as that heavy in `bounds_mode = "unit"`, for the same reason. The row bounds act inside the loop (`R(Z)` in `00-overview.md`, with `Z = D (1 + multipliers)`): the slope of a cell is the share of its free rows.

## Architecture

```mermaid
flowchart TD
    A[design masses, clamped at total n] --> B[margins and residual]
    B --> C{round solved?}
    C -- no --> F[Newton direction]
    C -- yes --> D{bound small?}
    D -- yes --> K[return_best]
    D -- no --> E[smaller penalty, or go on in the last direction]
    E --> F
    F --> G[exact line search, total n in each trial]
    G --> B
```

- **Factorization**: only when a cell changed its piece or `ε` changed, and, with missing rows, after a solved round.
- **Returned weights**: the best candidate of the selected metric (`BestExit`, `return_best` in `src/calib_dispatch.hpp`). The candidates are the design weights clamped to the bounds at total `n`, and every step. Each is scored on the weights the exit would return for it.
- **`convergence_solver_objective`**: `Σ (x − d)² / d` of the returned weights.

## Advantages

- The weights are a linear function of the auxiliaries inside the bounds, which makes variance estimation easy.
- A few steps solve a problem without active bounds.
- The result is defined and proved in both cases, with and without a solution. Without a solution, the proof needs margins without missing rows.

## Drawbacks

- Without a lower bound the chi-square distance allows negative weights. `min_weight` is at least 0, so the solver never returns one.
- The method minimizes the chi² of the margins for every selected metric. For `max_err` or `marginal_kl` without a solution, another method can fit better.
- Each factorization costs O(M K²) to build and O(C³) to factor, for M cells, K margins and C categories.

## Mathematical guarantees and proofs

| Claim | Status | Basis |
|-------|--------|-------|
| Without bounds, the solution is the closed-form GREG estimator | **Strong** | Deville & Särndal (1992) |
| The rounds converge to the solution, or to the closest margins when none exists | **Strong** | Chiche & Gilbert (2016), convex quadratic programs |
| The Newton steps of a round are finite in exact arithmetic | **Strong** | Li & Swetits (1997), piecewise quadratic function with exact line search |
| The stop bound is an upper bound of the distance to the smallest chi² | **Strong** | convexity: linear minorant over the bounds (Frank–Wolfe gap). Not with missing rows when no weights meet the targets |
| The same in floating point for design weights down to 1e-20 | **Measured** | random problems against Clarabel |

## Code references

| Component | File | Key symbols |
|-----------|------|-------------|
| Step loop | `src/greg.cpp` | `evaluate`, `accept`, `eps`, `ray` |
| Stop bound | `src/greg.cpp` | `bound`, `exact`, `flat` |
| Normal equations | `src/calib_linalg.cpp` | `MarginGroups::normal_equations`, `cholesky_factor_upper` |

---

## History & seminal sources

The calibration estimator framework was established by Deville & Särndal (1992)
[devillesarndal1992], who showed that a large class of survey estimators can be
derived by minimising a distance function between design weights and calibrated
weights subject to linear calibration constraints. The chi-square (linear) distance
`G(r) = (r−1)²/2` yields the closed-form GREG update `w_k = d_k(1 + xₖᵀλ)`,
where `λ` solves the normal equations. This is the same linear weighting formula
that had appeared as the GREG estimator in Cassel, Särndal & Wretman (1976) and
was systematised in the textbook [sarndalswenssonwretman1992], but Deville &
Särndal's 1992 paper embedded it inside a unified distance-minimisation
framework that admits raking, logit, and other calibration functions as special
cases.

The theoretical context is Deville & Särndal's *Newton-Raphson* approach: for a
general distance function the calibration equations are non-linear in `λ` and
require iterative Newton-Raphson; for the linear (chi-square) distance the system
collapses to a single linear solve, making the unconstrained problem exact in one
step. The survey-statistics community built on this foundation through the 1990s
and 2000s; Särndal (2007) [sarndal2007calibration] provides the definitive
retrospective review, discussing advances in variance estimation, nonresponse
adjustment, multi-phase designs, and methods for controlling extreme weights.

**Prior art.** The calibration idea extends Deming-Stephan (1940) iterative
proportional fitting and the post-stratification estimator. The generalized
regression estimator (GREG) name predates 1992 (Fuller & Isaki 1981; Bethlehem
& Keller 1987); Deville & Särndal's contribution was the unifying distance
framework and the Newton-Raphson proof of equivalence.

**First software implementation.** INSEE's CALMAR SAS macro (Sautory, 1993) was
the first dedicated implementation. Statistics Canada's GES, Statistics Sweden's
CLAN, CBS Netherlands' BASCULA, and ISTAT's GENESEES (predecessor to ReGenesees)
followed in the mid-1990s as national statistical institutes (NSIs) operationalised
calibration for large-scale household and business surveys.

---

## Practitioner implementations & use cases

The following table summarises current open-source implementations
[lumley2004survey, tille2016sampling, zardetto2015regenesees]:

| Package | Maintainer | Algorithm (linear/chi² case) | Key limitation |
|---------|-----------|-------------------------------|---------------|
| `survey::calibrate` | T. Lumley | Unbounded linear: direct linear solve; bounded: Newton-Raphson | Convergence failures with tight bounds or collinear aux; trimming via `trimWeights` violates calibration equations |
| `sampling::calib` | Y. Tillé & A. Matei | Newton-Raphson with Moore-Penrose generalised inverse inside solver | Can fail with very many constraints or overly strict box constraints |
| `ReGenesees::e.calibrate` | D. Zardetto (ISTAT) | Same as `survey`; native partitioned calibration for sub-populations | Taylor-linearised variance only; no custom distance functions |

**Primary use cases in official statistics:**

1. **Census-consistency:** forcing survey estimates to match administrative
   register totals (age × sex × region cells) — the original motivation in
   [devillesarndal1992].
2. **Nonresponse & undercoverage adjustment:** calibrating respondent weights
   to external demographic benchmarks to reduce nonresponse bias
   [sarndal2007calibration].
3. **Business surveys:** calibrating establishment weights to frame totals
   (employment size, industry) — common at Eurostat, ONS, INE.
4. **Multi-purpose weighting:** a single weight vector satisfying several margin
   constraints simultaneously, reusable across many survey variables
   [sarndalswenssonwretman1992].

The chi-square (linear) distance is the default in CALMAR, GES, and
`sampling::calib`. The logit distance is preferred when strictly positive weights
are required without an explicit box constraint.

---

## Known caveats & concerns (literature)

The following problems are documented in the survey-statistics literature and
apply to the linear/chi-square calibration method specifically.

### 1. Negative and extreme weights

The chi-square distance function is defined over all reals; without bounds,
calibrated weights can be negative or very large [devillesarndal1992,
sarndal2007calibration]. Särndal (2007) notes explicitly: *"A few of the weights
computed according to (3.2) can turn out to be quite large or negative."*
Causes include:

- Many simultaneous benchmark constraints (over-determined margins).
- High collinearity among auxiliary variables.
- Leverage outliers in the auxiliary data.

### 2. Variance inflation

Negative weights must be offset by large positive weights to preserve calibration
totals, inflating standard errors — especially for small domains and survey
variables weakly correlated with auxiliaries. Extreme g-weight variation directly
inflates linearised variance estimates. Treating calibrated weights as ordinary
sampling weights in variance calculations (without accounting for the calibration
step) generally overestimates standard errors [sarndal2007calibration].

### 3. Feasibility under box constraints

Imposing a box `[L, U]` on chi-square calibration is not always feasible: no
solution may exist that simultaneously satisfies the calibration equations and the
bounds. Särndal (2007) warns that *"imposing strict intervals on the weights means
a mathematical solution is no longer guaranteed."* This is the fundamental tension
between range restriction and exact calibration.

### 4. Variance estimation with bounded calibration

If calibration fails in a bootstrap or jackknife replicate (a calibration equation
cannot be solved), retaining these replicates biases variance estimates upward.
`survey::calibrate` warns but returns the object; `ReGenesees` is stricter.

### 5. Ridge calibration as remedy

Adding a Tikhonov penalty `τ‖λ‖²` to the normal equations (ridge calibration,
also called penalised calibration) relaxes the exact-match constraint, trades
some calibration accuracy for bounded weights, and regularises ill-conditioned
designs. The ridge GREG weight is a closed-form variant of the standard GREG
formula. Tuning `τ` is a bias-variance trade-off with no universally optimal
choice.

---

## How leafblower deviates

Standard implementations (`survey`, `sampling`, `ReGenesees`) solve the
unconstrained or bounded linear calibration problem with one of two approaches:

- **Unbounded linear:** direct single-step linear solve (one matrix inversion).
- **Bounded (any distance):** Newton-Raphson iterating on the dual `λ` until
  the calibration residual is below tolerance.

leafblower also works on the dual `λ`, with these differences:

| Property | Newton-Raphson (survey, sampling) | leafblower |
|---------|-----------------------------------|------------|
| Bounds | Clipped after each step; can oscillate near the bounds | Part of the function; the line search is exact, so each step lowers the same objective |
| Total | One more equation | Exact in each iterate, through one scalar |
| Collinear margins | Generalized inverse or failure | The penalty keeps the matrix positive definite and vanishes at the solution |
| No solution | Error or a warning with the last iterate | The smallest chi² of the margins, with a proof and status 5 (with missing rows: a point where no direction lowers it) |

---

## References

[chichegilbert2016] Chiche, A. and Gilbert, J. C. (2016). How the augmented Lagrangian algorithm can deal
with an infeasible convex quadratic optimization problem. *Journal of Convex Analysis*, **23**(2), 425–459.

[liswetits1997] Li, W. and Swetits, J. (1997). A new algorithm for solving strictly convex quadratic
programs. *SIAM Journal on Optimization*, **7**(3), 595–619.

[devillesarndal1992] Deville, J.-C. and Särndal, C.-E. (1992). Calibration
estimators in survey sampling. *Journal of the American Statistical Association*,
**87**(418), 376–382.
doi:[10.1080/01621459.1992.10475217](https://doi.org/10.1080/01621459.1992.10475217)

[sarndalswenssonwretman1992] Särndal, C.-E., Swensson, B. and Wretman, J. (1992).
*Model Assisted Survey Sampling*. Springer, New York.
isbn:9780387406206
doi:[10.1007/978-1-4612-4378-6](https://doi.org/10.1007/978-1-4612-4378-6)

[sarndal2007calibration] Särndal, C.-E. (2007). The calibration approach in
survey theory and practice. *Survey Methodology*, **33**(2), 99–119.
Statistics Canada, Catalogue no. 12-001-X.
url:[https://www150.statcan.gc.ca/n1/pub/12-001-x/2007002/article/10488-eng.pdf](https://www150.statcan.gc.ca/n1/pub/12-001-x/2007002/article/10488-eng.pdf)

[lumley2004survey] Lumley, T. (2004). Analysis of complex survey samples.
*Journal of Statistical Software*, **9**(8), 1–19.
doi:[10.18637/jss.v009.i08](https://doi.org/10.18637/jss.v009.i08)

[tille2016sampling] Tillé, Y. and Matei, A. (2024). *sampling: Survey Sampling*.
R package. CRAN.
doi:[10.32614/CRAN.package.sampling](https://doi.org/10.32614/CRAN.package.sampling)
url:[https://CRAN.R-project.org/package=sampling](https://CRAN.R-project.org/package=sampling)

[zardetto2015regenesees] Zardetto, D. (2015). ReGenesees: an advanced R system
for calibration, estimation and sampling error assessment in complex sample
surveys. *Journal of Official Statistics*, **31**(2), 177–203.
doi:[10.1515/jos-2015-0013](https://doi.org/10.1515/jos-2015-0013)
