---
type: Comparison
title: "Method overview"
description: "What the eight calibration methods share, how they differ, and which one to choose."
tags: [method, comparison]
generated: { by: claude-code/claude-opus-5-6, at: "2026-12-23T22:50:50+01:00" }
sources:
  - id: calib_dispatch
    resource: https://github.com/davdittrich/leafblower/blob/master/src/calib_dispatch.hpp
  - id: leafblower
    resource: https://github.com/davdittrich/leafblower/blob/master/src/leafblower.h
---

# Weighting Methods — Comparative Overview

Eight distinct calibration ("weighting") solvers live in the C++ core (`src/`). Names in the codebase are *mostly* faithful, but the mathematical identity below is read from the **actual update rules**, not the labels. `RK_ALG_AUTO = 0` is a **dispatcher**, not a method; enum slots `2`, `7` and `8` are removed (were LBFGSB, GRAKE and oris_soft).

All eight solve the same shape of problem — **adjust design weights so every marginal total hits its target** — and differ in (a) the *distance/objective* they keep weights close under, (b) the *algorithm class*, and (c) *how hard per-cell bounds are enforced*.

## What they all share

- **Same input**: design masses `X_init`, margin incidence `A`, targets `T_kj`, optional per-cell box `[L_c, U_c]`.
- **Same exit contract**: `finalize_weights_buf` (`calib_dispatch.hpp`) enforces **Σw = n first, then the bounds**: in both modes `bound_cell_mass` keeps every cell mass in the cell box `[L_c, U_c]` of the mode at total n; then `cell` expands with one factor per cell and `unit` fills each cell onto its bounded mass (per-cell water-fill; the unit box counts only rows with design weight above 0 at `max_weight`, and a design-weight-0 row sits at `min_weight`). A unit-mode cell with a row outside the bounds is projected from its design weights onto the bounded cell mass. The dispatcher checks the returned total: a total off n (`sum_n_slack`) gives status 2. Order is: scale the cell masses to n, bounds, one expansion `w_i = d_i X_c / D_c` (`expand_obs`, correct down to subnormal design weights); renormalising *after* the bounds step is forbidden.
- **Never worse than the design weights**: a run that misses its tolerance also scores the design weights (`return_best`). `greg` leaves them out when they give weight to a category with target 0, unless each of its own steps leaves a margin without weight.
- **A margin without weight has no fit**: with missing rows, all weight can go to the rows without a value. Every metric is then infinite, so such weights never win.
- **Row bounds inside the loop** (`bounds_mode = "unit"`, design weights that differ inside a cell): the bounds then act on the rows, not on the cell. A cell with the unbounded mass `Z` holds `R(Z) = Σ_i clamp(s_i Z, min_weight, max_weight)`, where `s_i` is the share of row `i` in the design weight of the cell. `R` is linear between the events "a row leaves its floor" and "a row reaches its cap", so `RowBounds` (`src/cell_table.hpp`) keeps one table of pieces per cell. ORIS, Sinkhorn, Greenkhorn, Raking and GREG use `R(Z)` where the method pages write `clamp(Z, L_c, U_c)`; Newton-KL and Logit work on the rows. Thus each method returns the point that it aims at under the row bounds. That point is farther from the design weights than the point of cell mode, where single rows can pass the cap.
- **Very light rows**: a row whose share of its cell is below a limit counts as if it had that share: 1e-13 for GREG and Sinkhorn, 1e-20 for ORIS, 1e-290 for Greenkhorn and Raking. The bounds and the targets hold, but such weights are not always the closest ones. Newton-KL and Logit have no limit.
- **Same fixed point** *(KL/IPF family)*: ORIS, Sinkhorn, Greenkhorn, and Newton-KL all converge to the maximum-entropy (KL) calibration solution when feasible — they are different *algorithms for the same optimum*. Raking reaches the same one when no bound is active. When a cap binds, it meets the targets, but its weights are not the closest ones to the design weights. GREG (χ²), Logit (logit distance), and Chebyshev (minimax) target **different** optima.
- **Shared infrastructure**: round-robin sweeps (`raking` also has a greedy order), acceleration (`raking`: SQUAREM, on by default; `greenkhorn`: SRAA-m Anderson, optional), `CellMetrics` (errRp/KL/χ²), `BestIterTracker`.

## Where they differ

| Method | Enum | Algorithm class | Distance / objective | Order | Bounds handling | Per-iter cost | Stateless? (SRAA-able) | Convergence test | Guarantee grade |
|--------|------|-----------------|----------------------|-------|-----------------|---------------|------------------------|------------------|-----------------|
| **ORIS** | 1 | IPF / Sinkhorn + guarded over-relaxed step | KL (I-divergence) | 1st | every margin sum reads the masses within the box | cheap | built in | metric improvement / plateau; proof that no solution exists | Strong |
| **Raking** | 3 | Cyclic IPF, trimmed in each step, + SQUAREM | none under a cap (KL without one) | 1st | inline trimming (hard, each step) | cheap-medium | SQUAREM built in | metric improvement / plateau; proof that no solution exists | Strong (targets met) |
| **Sinkhorn** | 4 | Sinkhorn + Dykstra | KL on margins+box | 1st | Dykstra correction + `kl_box_project_all` | medium | ❌ (stateful) | metric improvement / plateau; proof that no solution exists | Strong if a solution exists |
| **Greenkhorn** | 9 | Greedy coordinate IPF on log factors | bounded KL | 1st | exact KL box projection each step | cheap/step | ✅ | metric improvement / plateau; proof that no solution exists | Moderate→Strong |
| **Chebyshev** | 5 | Mehrotra interior-point LP | minimax (L∞) margin error | 2nd | LP box inequalities | heavy | ❌ | gap to a lower bound ≤ 1e-6 of the error (1e-5 with missing rows) | Strong |
| **GREG** | 6 | Augmented Lagrangian + Newton (QP) | χ² distance (Deville–Särndal linear) | 2nd | clamp at the total n in each step | medium-heavy | ❌ | proved distance to the smallest margin chi² ≤ 1e-9 | Strong |
| **Newton-KL** | 11 | Damped Newton on the bounded dual | KL on margins+box | 2nd | inline `kl_box_project_all` (hard, each step) | heavy (Cholesky/iter) | ❌ | selected metric and largest share error within tolerance, or tangent bound ≤ 1% (with missing rows: flat fit) | Strong if a solution exists |
| **Logit** | 10 | Damped Newton + line search on the dual | two-sided KL to the design weights inside the bounds (Deville–Särndal logit distance for equal design weights) | 2nd | **by construction** (logistic link) | medium-heavy | ❌ | selected metric within tolerance, or flat step and proof that no solution exists | Strong est. / Moderate conv. |

### Reading the table

- **Order**: 1st = first-order (linear convergence, cheap steps); 2nd = second-order (super-linear/quadratic near optimum, expensive steps). The 1st-order block (ORIS/Raking/Sinkhorn/Greenkhorn) trades iteration count for per-step cheapness; the 2nd-order block (Chebyshev/GREG/Newton-KL/Logit) trades per-step linear algebra for few iterations.
- **Objective families**:
  - **KL / maximum entropy** → ORIS, Sinkhorn, Greenkhorn, Newton-KL, and Raking while no bound is active (positive weights "for free").
  - **χ² (quadratic)** → GREG (interpretable linear weights, but can go negative without the box).
  - **logit distance** → Logit (bounds for free via the link).
  - **minimax (L∞)** → Chebyshev (minimises the *worst* margin error, ignores closeness-to-design).
- **Bounds enforcement** is the sharpest design axis: *masses read within the box* (ORIS) → *inline projection* (Raking trimming, Sinkhorn Dykstra, Greenkhorn on uncapped factors, Newton-KL each step) → *clamp at the total n* (GREG) → *parametrised away* (Logit logistic link) → *LP constraint* (Chebyshev).
- **Stateless ⇒ SRAA-able**: only the solvers whose sweep is a pure fixed-point map (no carried correction vectors) can be accelerated from outside: Raking (SQUAREM) and Greenkhorn (SRAA-m). ORIS has its own guarded extrapolation, which is always on; `accelerate = TRUE` is an error for ORIS. Sinkhorn (Dykstra state), the Newton/IPM methods (iterate-dependent factorisations) cannot.
- **Over-relaxation**: ORIS takes one longer step between two sweeps, on the whole vector of log factors, and accepts it only when the dual cannot fall [bertrandmassias2021anderson, thibault2021overrelaxed]. It needs no option. **Raking**, **Sinkhorn** and **Greenkhorn** run the plain step.

## Selection guidance (practical)

| If you need… | Prefer | Why |
|--------------|--------|-----|
| Robust default, severe skew | **ORIS** | Cheap, log-stable, converges where Newton/IPM stall. |
| Hard per-cell bounds, KL-optimal | **ORIS** or **Sinkhorn** | Both reach the closest weights within the box. |
| Classical raking with trimmed weights | **Raking** | The scheme of `autumn` and `anesrake`, with SQUAREM. |
| Minimise the *worst* margin error | **Chebyshev** | Only true minimax solver. |
| Classical interpretable linear weights | **GREG** | Deville–Särndal χ²; easy variance estimation. |
| Strict bounds with smooth weights | **Logit** | Bounds by construction; no clamping kinks. |
| Fast second-order on well-conditioned KL | **Newton-KL** | Quadratic convergence in the non-saturating regime. |
| Best worst-case iteration complexity (OT scaling) | **Greenkhorn** | Greedy Õ(n/ε²) advantage. |

## Critical-appraisal summary (GRADE-style)

- **Strongest guarantees**: ORIS, Sinkhorn, Raking, GREG — rest on textbook convex/projection/QP theorems faithfully implemented.
- **Strong-but-scoped**: Newton-KL (proven for the non-saturating regime), Logit (estimator + bound-feasibility proven; convergence conditional on feasibility), Chebyshev (minimax LP with a lower bound; missing values can limit the accuracy).
- **Moderate**: Greenkhorn — base algorithm proven, but greedy tie-handling and Anderson steps are empirically guarded rather than formally proven.

> **Honest caveat (no method has a universal convergence proof here).** Every solver carries engineering guards (refused steps, limits on exponents, iteration caps) precisely because the clean theorems assume feasibility and conditioning the production inputs do not always meet. The guarantees above are for the *idealised* problem; the guards are what make the *real* inputs terminate.

## Per-method documents

| Method | Doc |
|--------|-----|
| ORIS | [oris.md](oris.md) |
| Raking | [raking.md](raking.md) |
| Sinkhorn | [sinkhorn.md](sinkhorn.md) |
| Greenkhorn | [greenkhorn.md](greenkhorn.md) |
| Chebyshev | [chebyshev.md](chebyshev.md) |
| GREG | [greg.md](greg.md) |
| Newton-KL | [newton_kl.md](newton_kl.md) |
| Logit | [logit.md](logit.md) |

## Bibliography

All citations in the per-method docs resolve against [`references.bib`](references.bib) (BibTeX). Each method doc carries its own `## References` section listing the keys it cites; shared seminal sources (Csiszár 1975, Sinkhorn–Knopp 1967, Deville–Särndal 1992, …) are single entries reused across methods.

## Enum reference (`src/leafblower.h`)

```c
RK_ALG_AUTO       = 0   // dispatcher (resolves to a concrete method)
RK_ALG_ORIS       = 1   // IPF/Sinkhorn + guarded over-relaxed step  (KL)
// 2 = removed (was LBFGSB)
RK_ALG_RAKING     = 3   // cyclic IPF, trimmed at the bounds in each step (+ SQUAREM)
RK_ALG_SINKHORN   = 4   // Sinkhorn + Dykstra (KL on margins+box)
RK_ALG_CHEBYSHEV  = 5   // Mehrotra interior-point (minimax LP)
RK_ALG_GREG       = 6   // augmented Lagrangian + Newton (χ², Deville–Särndal)
// 7 = removed (was GRAKE)
// 8 = removed (was ORIS_SOFT)
RK_ALG_GREENKHORN = 9   // greedy coordinate-descent IPF (largest margin KL)
RK_ALG_LOGIT      = 10  // logit-link Newton
RK_ALG_NEWTON_KL  = 11  // damped Newton on the dual of the bounded KL
```
