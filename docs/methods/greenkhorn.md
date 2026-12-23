---
type: Method
title: "greenkhorn"
description: "Raking that always updates the margin with the largest error."
tags: [method, kl]
generated: { by: claude-code/claude-opus-5-6, at: "2026-12-23T22:50:50+01:00" }
sources:
  - id: greenkhorn
    resource: https://github.com/davdittrich/leafblower/blob/master/src/greenkhorn.cpp
---

# GREENKHORN — Greedy Coordinate-Descent IPF

> Enum: `RK_ALG_GREENKHORN = 9`
> Source: `src/greenkhorn.cpp`, `src/greenkhorn.hpp`

## Overview

A **greedy coordinate variant of IPF**: each step takes **only the margin with the largest KL divergence** from its targets to those targets, instead of a sweep over all margins. The idea is the Greenkhorn algorithm (Altschuler–Weed–Rigollet 2017). The state is one log factor per category and one for the total. The solver never stores a mass that it cut at a bound, so a cell that leaves its bound still has its factor.

## Mathematical formulation

### What it optimises

The weights closest to the design weights (KL) that meet the targets within the box `[L_c, U_c]`. By the KKT conditions the solution has the form

```
Z_c = D_c · exp( λ_total + Σ_k λ[k, g_k(c)] )       (uncapped mass)
X_c = clamp( Z_c, L_c, U_c )
```

With row bounds inside a cell, `R(Z_c)` (`00-overview.md`) takes the place of the clamp. Every iterate has this form, so when X meets the targets it is the closest vector. The order of the steps does not matter.

### Update rule (`greenkhorn.cpp`)

```
k* = argmax_k KL_k(X)                              (kl_bin; missing rows left out)
for each category j in k* with T_{k*,j} > 0:
    find m with  Σ_{c in j} clamp( m Z_c, L_c, U_c ) = T_{k*,j} n
    Z_c ← m Z_c,   λ[k*, j] += log m
if Σ_c X_c ≠ n:                                    (a bound, or rows without a category)
    the same step on all cells with target n,      λ_total += log m
```

A margin with missing rows uses the targets `T_{k*,j} c`. Here `c` is the total of the named categories in the KL projection, held inside the box (`named_root`).

`m` is the target total divided by `Σ Z` when no bound binds. Otherwise the shared projection (`kl_box_project_all`) returns it. A category above its capacity goes to its upper bounds; of the factors `m` that do this, it takes the one nearest to 1. A category with target 0 stays at its lower bound.

`Z` stays within `[e^-690, e^690]`. Outside that range the solver forms `Z` from `λ` after each step, so no factor is lost, and a start weight of 2^-1074 keeps its support.

## Architecture

```mermaid
flowchart TD
    A[dispatch_solver] --> B[greenkhorn_solve]
    B --> C[margin KL of X]
    C --> D[k* = argmax]
    D --> E[exact step on each category of k*]
    E --> F{total off n?}
    F -- yes --> G[exact step on the total]
    F -- no --> H{success, or proof?}
    G --> H
    H -- no --> C
    H -- yes --> I[return_best]
    B -. accelerate .-> J[SRAA-m on λ, one evaluation = K steps]
```

- **Returned weights**: the best candidate of the selected metric (`BestExit`, `return_best` in `src/calib_dispatch.hpp`). The candidates are the start weights, steps 1 to 10 and every 10th step (scoring every step costs about 20% more time); with `accelerate`, every evaluation. Each is scored on the weights the exit would return for it.
- **Stop**: every 10 steps the solver tests for success. When the best fit is flat since the last test, it also tries to prove with `λ` that no masses in the box meet the targets (`proven_out_of_reach`, shared with logit). Flat and proven gives status 5. Flat alone does not stop the run. With `accelerate = TRUE` the proof alone is enough.
- **`accelerate`**: Anderson acceleration works on `λ`; its safeguard keeps a trial only when the dual rises. The tests run every 5 accelerated steps. An accelerated run that stops without a fit goes on with plain steps from the start weights: 10 steps after a proof, else until the stop rule ends it.

## Advantages

- **Cheap per step**: one margin's cells and one aggregation over the cells.
- **Closest weights**: on 225 solvable problems with a cap, all runs end with status 0; the KL distance from the design is within 3e-6 of that of ORIS.
- **Honest exit**: status 5 before the budget needs a proof under a threshold rule.

## Drawbacks

- **No solution, no optimum**: when no weights within the bounds meet the targets, the alternating steps do not converge to one point. The result is the best step seen, not the best possible fit.
- The factors then grow without limit. An accelerated run on such a problem can take several times as long as before.
- First-order; no second-order curvature use.

## Why over-relaxation does not apply to this solver

The over-relaxation that accelerates ORIS (`scale = ratio^ω`, `ω > 1`) has no analogue here. Both the global-convergence guarantee for `ω ∈ (0, 2)` [thibault2021overrelaxed] and the optimal-ω rate theory [lehmann2022overrelaxation] are proven only for the **full alternating sweep**. Greenkhorn updates a **single greedy-chosen margin** per step (the largest margin KL), which lies outside that regime — and no published analysis covers over-relaxation composed with greedy single-coordinate selection (an open question, confirmed against a 260+ source optimal-transport literature review, NotebookLM notebook 1e3036a1). Empirically, raising the step exponent above 1 yields **no iteration-count improvement** on the calibration fixtures (K ∈ {3, 6, 9}, tight and loose bounds, multiple seeds) and never diverges — i.e. it is inert. The solver therefore uses the plain `ω = 1` greedy IPF step described above. See the [overview](00-overview.md) for how the three IPF-family solvers differ on over-relaxation.

## Mathematical guarantees and proofs

| Claim | Status | Basis |
|-------|--------|-------|
| Converges to the closest weights when a solution exists | **Strong** | Each step is exact block-coordinate ascent on the concave dual of the bounded KL problem. For two margins without bounds: Altschuler, Weed, Rigollet (NeurIPS 2017), with explicit iteration complexity. |
| Status 5 by proof only when no solution exists | **Strong** | Farkas bound with an explicit rounding allowance (`proven_out_of_reach`). |
| Improved Õ(n/ε²) complexity vs Sinkhorn | **Moderate** | Proven for the entropic-OT setting in the cited paper; this implementation matches the algorithm but the bound is not re-derived for the calibration variant. |
| Box-feasibility of every iterate | **Strong** | Each step projects onto the box. |
| Best-iterate selection correctness | **Moderate** | One shared rule on the selected metric (`BestExit`). |

**Appraisal: Moderate→Strong.** Convergence and the complexity advantage are backed by a peer-reviewed proof for the OT scaling problem. The repo's bounded/calibration adaptation is faithful but the complexity bound is inherited, not re-proved.

## Code references

| Component | File | Key symbols |
|-----------|------|-------------|
| Greedy pick + step | `src/greenkhorn.cpp` | `margin_kl`, `project`, `greenkhorn_step`, `lam`, `load_Z` |
| Projection and its multiplier | `src/calib_dispatch.hpp` | `kl_box_project_all`, `mult` |
| Proof | `src/calib_dispatch.hpp` | `proven_out_of_reach` |
| Result | `src/calib_dispatch.hpp` | `BestExit`, `return_best` |
| Acceleration | `src/sraa.hpp` | `sraa_step` on `lam` via `f_eval` |
| Finalize | `src/calib_dispatch.hpp` | `finalize_weights_buf` |

---

## History & seminal sources

The algorithm's lineage runs through three papers.

**Sinkhorn (1967)** [sinkhorn1967diagonal] established the diagonal scaling theorem: any strictly positive matrix can be uniquely scaled to prescribed row and column sums via alternating row/column rescalings. This is the theoretical foundation for IPF/raking.

**Cuturi (2013)** [cuturi2013sinkhorn] popularised entropic regularisation for optimal transport, showing that the Sinkhorn/IPF iteration solves the smoothed transport LP in near-linear time relative to matrix sparsity, making it tractable for machine-learning applications. This paper is why the OT community rediscovered the 1967 result.

**Altschuler, Weed & Rigollet (2017)** [altschuler2017greenkhorn] introduced Greenkhorn at NeurIPS 2017 as a spotlight paper. The key contribution is the greedy selection rule: instead of cycling over all margins, select the single row or column with the largest KL projection divergence and update only that margin's cells. Motivation was sparse image data where only a small fraction of pixels carry non-negligible mass — Sinkhorn wastes O(n) work on near-zero rows while Greenkhorn skips them. Proven complexity (both algorithms): `Õ(n²‖C‖³_∞/ε³)` in the original paper.

**Lin, Ho & Jordan (2019)** [linhojordan2019] (ICML, PMLR 97, pp. 3982–3991) closed the theoretical gap left by Dvurechensky et al. 2018, who had improved Sinkhorn to `Õ(n²‖C‖²_∞/ε²)` via a "shift property" that Greenkhorn lacks (single-coordinate updates break the global conservation). Lin et al. developed a primal-dual framework proving Greenkhorn achieves the same `Õ(n²‖C‖²_∞/ε²)` bound, matching Sinkhorn asymptotically.

**Luo, Yang & Wei (2023)** [luoyang2023improved] (arXiv 2305.14939) proved that vanilla Greenkhorn (without marginal perturbation/lifting) natively achieves `O(n²‖C‖²_∞ log n/ε²)` via a discrete equicontinuity property, matching the vanilla Sinkhorn bound without requiring artificial smoothing of the target marginals.

---

## Practitioner implementations & use cases

**Python Optimal Transport (POT)** [flamary2021pot] is the primary open-source vehicle. Greenkhorn is available as `ot.bregman.greenkhorn` or `ot.sinkhorn(..., method='greenkhorn')`, documented from at least POT 0.9.6 (JMLR 2021). POT also appeared in GPU benchmarking papers (cuRegOT, 2025) as the reference CPU baseline for Greenkhorn.

**Multimarginal extension.** Kostic, Salzo & Pontil (ICML 2022) [kostic2022batch] proposed a batch variant for multimarginal OT, proving linear convergence rate with explicit iteration complexity — extending the two-marginal greedy idea to K > 2 marginals.

**Domain applications** in the OT literature: image comparison (the original motivating use case, Earth Mover's Distance on MNIST); point cloud registration; domain adaptation; origin-destination matrix estimation (transport planning). Survey calibration and statistical raking are **not represented** in the literature as application domains for Greenkhorn — see § How leafblower deviates.

---

## Known caveats & concerns (literature)

1. **GPU-hostile.** Sinkhorn's block updates map to BLAS dense matrix-vector multiplications that saturate GPU pipelines. Greenkhorn's argmax scan across 2K elements at every step is inherently sequential, introduces thread synchronisation overhead, and produces extremely low arithmetic intensity. POT documentation explicitly recommends Greenkhorn only for CPU, small-to-moderate n (n, m < 10³); for n > 10⁴ Sinkhorn on GPU (CuPy/JAX) dominates [linhojordan2019; flamary2021pot].

2. **Per-step recomputation overhead.** The argmax scan costs O(K) per step. In the calibration setting K is small (2–20 margins), so this is minor, but for large K the scan can negate the gain from touching a single margin's cells.

3. **The margin KL is not monotone.** Each exact step raises the dual of the KL problem, but the fit to the other margins can get worse for a step. leafblower chooses the result on the configured metric (`BestExit`).

4. **Ping-pong between near-tied margins.** When two margins have nearly equal residual, the greedy rule can alternate between them without making net progress. Without a solution the steps keep cycling; leafblower returns the best step.

5. **Theoretical bound vs. wall-clock.** The `Õ(n/ε²)` vs `Õ(n²/ε²)` comparison in [altschuler2017greenkhorn] is per-*arithmetic-operation*, not per-wall-clock-second. On dense, balanced data (all margins equally violated, uniform mass) the greedy advantage shrinks because the saved rows/columns are few and the argmax scan is non-trivial overhead. Empirical advantage is consistently observed on *sparse* distributions; it is not guaranteed on uniform-mass calibration populations.

---

## How leafblower deviates

Leafblower applies Greenkhorn to the survey calibration / raking problem — **not** the entropic OT problem. Key structural differences:

| Axis | OT literature | Leafblower |
|------|--------------|-----------|
| Variables | Transport matrix P ∈ ℝ^{n×n} | Cell weight vector X ∈ ℝ^M, M = number of category combinations in the data |
| Marginals | Two (row r, col c) | K ≥ 1 arbitrary margins |
| Regulariser | Entropic (λ·H(P)) | None — pure IPF / raking |
| Hard bounds | Typically unconstrained | Per-cell box `[L_cell, U_cell]` from `bounds_mode`, or the bounds of the rows in unit mode |
| Argmax | KL projection divergence of one row or column | KL divergence of one margin (all its categories) |
| Convergence criterion | Transport polytope distance | the configured metric |

The theoretical complexity guarantee from [altschuler2017greenkhorn] and [linhojordan2019] applies to the entropic-OT formulation. The bound is cited here as inherited motivation, **not re-proved** for the calibration variant. Convergence for the pure IPF case (no regulariser) is separately covered by the classical Sinkhorn/IPF convergence literature; Greenkhorn inherits it via the greedy-is-at-least-as-good argument, but no published paper states this for the K-margin, bounded-weight calibration setting. This is a known open gap.

---

## References

[altschuler2017greenkhorn] Altschuler, J., Weed, J., & Rigollet, P. (2017). Near-linear time approximation algorithms for optimal transport via Sinkhorn iteration. *Advances in Neural Information Processing Systems 30 (NIPS 2017)*, 1961–1971. https://arxiv.org/abs/1705.09634

[sinkhorn1967diagonal] Sinkhorn, R. (1967). Diagonal equivalence to matrices with prescribed row and column sums. *The American Mathematical Monthly*, 74(4), 402–405. https://doi.org/10.2307/2314570

[cuturi2013sinkhorn] Cuturi, M. (2013). Sinkhorn distances: Lightspeed computation of optimal transport. *Advances in Neural Information Processing Systems 26 (NIPS 2013)*, 2292–2300. http://papers.neurips.cc/paper/4927-sinkhorn-distances-lightspeed-computation-of-optimal-transport.pdf

[linhojordan2019] Lin, T., Ho, N., & Jordan, M. I. (2019). On efficient optimal transport: An analysis of greedy and accelerated mirror descent algorithms. *Proceedings of the 36th International Conference on Machine Learning (ICML)*, PMLR 97, 3982–3991. https://proceedings.mlr.press/v97/lin19a.html

[luoyang2023improved] Luo, J., Yang, D., & Wei, K. (2023). Improved complexity analysis of the Sinkhorn and Greenkhorn algorithms for optimal transport. arXiv:2305.14939 [math.OC]. https://doi.org/10.48550/arXiv.2305.14939

[flamary2021pot] Flamary, R., Courty, N., Gramfort, A., et al. (2021). POT: Python Optimal Transport. *Journal of Machine Learning Research*, 22(78), 1–8. https://jmlr.org/papers/v22/20-451.html

[kostic2022batch] Kostic, V. R., Salzo, S., & Pontil, M. (2022). Batch Greenkhorn algorithm for entropic-regularized multimarginal optimal transport: Linear rate of convergence and iteration complexity. *Proceedings of the 39th International Conference on Machine Learning (ICML)*, PMLR 162, 11529–11558. https://proceedings.mlr.press/v162/kostic22a.html
