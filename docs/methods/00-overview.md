# Weighting Methods — Comparative Overview

Eight distinct calibration ("weighting") solvers live in the C++ core (`src/`). Names in the codebase are *mostly* faithful, but the mathematical identity below is read from the **actual update rules**, not the labels. `RK_ALG_AUTO = 0` is a **dispatcher**, not a method; enum slot `2` is removed (was LBFGSB).

All eight solve the same shape of problem — **adjust design weights so every marginal total hits its target** — and differ in (a) the *distance/objective* they keep weights close under, (b) the *algorithm class*, and (c) *how hard per-cell bounds are enforced*.

## What they all share

- **Same input**: design masses `X_init`, margin incidence `A`, targets `T_kj`, optional per-cell box `[L_c, U_c]`.
- **Same exit contract**: `finalize_weights_buf` (`calib_dispatch.hpp`) enforces **Σw = n first, then the bounds**: in both modes `bound_cell_mass` keeps every cell mass in the cell box `[L_c, U_c]` of the mode at total n; then `cell` expands with one factor per cell and `unit` fills each cell onto its bounded mass (per-cell water-fill; the unit box counts only rows with design weight above 0 at `max_weight`, and a design-weight-0 row sits at `min_weight`). A unit-mode cell with a row outside the bounds is projected from its design weights onto the bounded cell mass. The dispatcher checks the returned total: a total off n (`sum_n_slack`) gives status 2. Order is: scale the cell masses to n, bounds, one expansion `w_i = d_i X_c / D_c` (`expand_obs`, correct down to subnormal design weights); renormalising *after* the bounds step is forbidden.
- **Same fixed point** *(KL/IPF family)*: ORIS, Raking, Sinkhorn, Greenkhorn, and Newton-KL all converge to the maximum-entropy (KL) calibration solution when feasible — they are different *algorithms for the same optimum*. GREG (χ²), Logit (logit distance), and Chebyshev (minimax) target **different** optima.
- **Shared infrastructure**: greedy/round-robin scheduler, optional SRAA-m Anderson acceleration (raking and greenkhorn only), optional homotopy multi-level cascade over `max_weight`, `CellMetrics` (errRp/KL/χ²), `BestIterTracker`.

## Where they differ

| Method | Enum | Algorithm class | Distance / objective | Order | Bounds handling | Per-iter cost | Stateless? (SRAA-able) | Convergence test | Guarantee grade |
|--------|------|-----------------|----------------------|-------|-----------------|---------------|------------------------|------------------|-----------------|
| **ORIS** | 1 | IPF / Sinkhorn + SOR | KL (I-divergence) | 1st | finalize (SOFT: ADMM penalty) | cheap | ❌ (carries `W` and λ) | metric improvement / plateau | Moderate |
| **Raking** | 3 | Cyclic IPF + water-fill | bounded KL | 1st | inline water-fill (hard, each step) | cheap-medium | ✅ | metric improvement / plateau | Strong (conv.) |
| **Sinkhorn** | 4 | Sinkhorn + Dykstra | KL on margins+box | 1st | Dykstra correction + `kl_box_project_all` | medium | ❌ (stateful) | improvement rule (STALL) | Strong if a solution exists |
| **Greenkhorn** | 9 | Greedy coordinate IPF on log factors | bounded KL | 1st | exact KL box projection each step | cheap/step | ✅ | metric improvement / plateau; proof that no solution exists | Moderate→Strong |
| **Chebyshev** | 5 | Mehrotra interior-point LP | minimax (L∞) margin error | 2nd | LP box inequalities | heavy | ❌ | gap to a lower bound ≤ 1e-6 of the error | Strong |
| **GREG** | 6 | Augmented Lagrangian + Newton (QP) | χ² distance (Deville–Särndal linear) | 2nd | clamp at the total n in each step | medium-heavy | ❌ | proved distance to the smallest margin chi² ≤ 1e-9 | Strong |
| **Newton-KL** | 11 | Damped Newton on the bounded dual | KL on margins+box | 2nd | inline `kl_box_project_all` (hard, each step) | heavy (Cholesky/iter) | ❌ | selected metric and largest share error within tolerance, or tangent bound ≤ 1% | Strong if a solution exists |
| **Logit** | 10 | Damped Newton + line search on the dual | two-sided KL to the design weights inside the bounds (Deville–Särndal logit distance for equal design weights) | 2nd | **by construction** (logistic link) | medium-heavy | ❌ | selected metric within tolerance, or flat step and proof that no solution exists | Strong est. / Moderate conv. |

### Reading the table

- **Order**: 1st = first-order (linear convergence, cheap steps); 2nd = second-order (super-linear/quadratic near optimum, expensive steps). The 1st-order block (ORIS/Raking/Sinkhorn/Greenkhorn) trades iteration count for per-step cheapness; the 2nd-order block (Chebyshev/GREG/Newton-KL/Logit) trades per-step linear algebra for few iterations.
- **Objective families**:
  - **KL / maximum entropy** → ORIS, Raking, Sinkhorn, Greenkhorn, Newton-KL (positive weights "for free").
  - **χ² (quadratic)** → GREG (interpretable linear weights, but can go negative without the box).
  - **logit distance** → Logit (bounds for free via the link).
  - **minimax (L∞)** → Chebyshev (minimises the *worst* margin error, ignores closeness-to-design).
- **Bounds enforcement** is the sharpest design axis: *finalize-only* (ORIS, Newton-KL) → *inline projection* (Raking water-fill, Sinkhorn Dykstra, Greenkhorn on uncapped factors) → *clamp at the total n* (GREG) → *parametrised away* (Logit logistic link) → *LP constraint* (Chebyshev).
- **Stateless ⇒ SRAA-able**: only the solvers whose sweep is a pure fixed-point map (no carried correction vectors) can be wrapped by SRAA-m Anderson acceleration: Raking and Greenkhorn. ORIS carries the capacity multipliers `W` (and, in ORIS_SOFT, the ALM multipliers λ) besides the log factors, so its iteration is not a fixed-point map of the log factors alone; `accelerate = TRUE` is an error for ORIS and ORIS_SOFT. Sinkhorn (Dykstra state), the Newton/IPM methods (iterate-dependent factorisations) cannot.
- **Over-relaxation is ORIS-only**: among the first-order block, successive over-relaxation (the power-law step `scale = ratio^ω`, `ω > 1`, with an adaptive ω) is a net win **only for ORIS**, whose stateless full sweep matches the regime where the `ω ∈ (0, 2)` convergence theory and the optimal-ω rate are proven [thibault2021overrelaxed, lehmann2022overrelaxation]. It does **not** carry over to the other two IPF-family solvers: **Sinkhorn**'s stateful Dykstra correction and capacity projection breaks the power-law ≡ log-SOR equivalence (the ORIS rate estimator misreads correction grind as slowness and over-shoots), and **Greenkhorn**'s greedy single-coordinate selection falls outside the proven full-sweep regime with no published theorem and no measured speed-up. Both therefore run the plain `ω = 1` step.

## Selection guidance (practical)

| If you need… | Prefer | Why |
|--------------|--------|-----|
| Robust default, severe skew | **ORIS** | Cheap, log-stable, converges where Newton/IPM stall. |
| Hard per-cell bounds, KL-optimal | **Raking** or **Sinkhorn** | Inline bounded-KL projection; Raking is SRAA-able, Sinkhorn is Dykstra-exact. |
| Minimise the *worst* margin error | **Chebyshev** | Only true minimax solver. |
| Classical interpretable linear weights | **GREG** | Deville–Särndal χ²; easy variance estimation. |
| Strict bounds with smooth weights | **Logit** | Bounds by construction; no clamping kinks. |
| Fast second-order on well-conditioned KL | **Newton-KL** | Quadratic convergence in the non-saturating regime. |
| Best worst-case iteration complexity (OT scaling) | **Greenkhorn** | Greedy Õ(n/ε²) advantage. |

## Critical-appraisal summary (GRADE-style)

- **Strongest guarantees**: Sinkhorn, Raking, GREG — rest on textbook convex/projection/QP theorems faithfully implemented and (for Sinkhorn's bracketing) re-proved in source.
- **Strong-but-scoped**: Newton-KL (proven for the non-saturating regime), Logit (estimator + bound-feasibility proven; convergence conditional on feasibility), Chebyshev (minimax LP with a lower bound; missing values can limit the accuracy).
- **Moderate**: ORIS, Greenkhorn — base algorithm proven, but production embellishments (SOR auto-adaptation, α-damping, greedy tie-handling; Anderson for Greenkhorn) are empirically guarded rather than formally proven.

> **Honest caveat (no method has a universal convergence proof here).** Every solver carries engineering guards (stall reverts, dual-explosion guards, iteration caps) precisely because the clean theorems assume feasibility and conditioning the production inputs do not always meet. The guarantees above are for the *idealised* problem; the guards are what make the *real* inputs terminate.

## Per-method documents

| Method | Doc |
|--------|-----|
| ORIS (+ SOFT) | [oris.md](oris.md) |
| Raking | [raking.md](raking.md) |
| Sinkhorn | [sinkhorn.md](sinkhorn.md) |
| Greenkhorn | [greenkhorn.md](greenkhorn.md) |
| Chebyshev | [chebyshev.md](chebyshev.md) |
| GREG | [greg.md](greg.md) |
| Newton-KL | [newton_kl.md](newton_kl.md) |
| Logit | [logit.md](logit.md) |

## Bibliography

All citations in the per-method docs resolve against [`references.bib`](references.bib) (BibTeX, ~45 entries). Each method doc carries its own `## References` section listing the keys it cites; shared seminal sources (Csiszár 1975, Sinkhorn–Knopp 1967, Deville–Särndal 1992, …) are single entries reused across methods.

## Enum reference (`src/leafblower.h`)

```c
RK_ALG_AUTO       = 0   // dispatcher (resolves to a concrete method)
RK_ALG_ORIS       = 1   // IPF/Sinkhorn + SOR  (KL)
// 2 = removed (was LBFGSB)
RK_ALG_RAKING     = 3   // cyclic IPF + water-fill (bounded KL)
RK_ALG_SINKHORN   = 4   // Sinkhorn + Dykstra (KL on margins+box)
RK_ALG_CHEBYSHEV  = 5   // Mehrotra interior-point (minimax LP)
RK_ALG_GREG       = 6   // augmented Lagrangian + Newton (χ², Deville–Särndal)
RK_ALG_ORIS_SOFT  = 8   // ORIS + ADMM soft capacity
RK_ALG_GREENKHORN = 9   // greedy coordinate-descent IPF (largest margin KL)
RK_ALG_LOGIT      = 10  // logit-link Newton
RK_ALG_NEWTON_KL  = 11  // damped Newton on the dual of the bounded KL
```
