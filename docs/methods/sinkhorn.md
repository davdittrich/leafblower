# SINKHORN — Sinkhorn with Dykstra Capacity Projection

> Enum: `RK_ALG_SINKHORN = 4`
> Source: `src/sinkhorn.cpp`, `src/sinkhorn.hpp`

## Overview

Entropy-regularised optimal-transport-style scaling: alternating **Sinkhorn** marginal rescales combined with **Dykstra's algorithm** for the per-cell capacity box. The distinguishing feature versus RAKING is *how* the box is enforced: Sinkhorn keeps a **multiplicative correction vector** `q[c]` that holds the residual of each capacity projection (Dykstra correction), rather than projecting category-by-category inside the sweep.

The capacity step is the **exact KL box projection** `kl_box_project_all` (`src/calib_dispatch.hpp`), the same one as at the exit.

> **vs. ORIS**: both reach the same KL/IPF fixed point on the margins; the difference is *how the box is enforced* (Sinkhorn = Dykstra correction every iteration, stateful, not SRAA-able; ORIS = bounds at finalize, SOR + infeasibility damping, not SRAA-able) — see the comparison table in [oris.md](oris.md#oris-vs-sinkhorn-dykstra). The source paper behind ORIS (arXiv:2011.14312) names *DyKL — Dykstra-with-KL — as the baseline it improves on*, and DyKL ≡ the dual BCD that paper uses internally; this Sinkhorn+Dykstra solver is structurally that baseline.

## Mathematical formulation

### Objective

Two-constraint KL/entropy problem — match all margins *and* keep total mass / cell masses inside `[L_c, U_c]`:

```
min_X   KL(X ‖ X_init)
s.t.    Σ_{c∈(k,j)} X[c] = T_kj   ∀ k,j      (margin constraints)
        L_c ≤ X[c] ≤ U_c          ∀ c        (capacity box, via Dykstra)
        Σ_c X[c] = n                          (set by the capacity step)
```

### Update rules (verified)

**Marginal step** (per margin k, category j):

```
scale[j] = T_kj · W / S_kj ,      X[c] *= scale[ cat(c) ]      (T_kj > 0)
```

**Capacity projection** — `kl_box_project_all`: find `g` such that

```
Y[c] = clamp( g · X[c] · q[c], L_c, U_c ) ,      Σ_c Y[c] = n
```

`Σ clamp(g·X·q, L, U)` is nondecreasing and piecewise linear in `g`. A semismooth Newton iteration ends on the exact linear piece, and variable fixing takes over when it does not.

**Zero targets**: a cell of a category with target 0 has `q[c] = 0`, so the projection puts it at its floor `L_c`. Only when the other cells cannot hold `n` even at their caps do the zero-target cells share the rest. They share it in the shape of the current `X`, which follows the margins with positive targets.

**Dykstra correction**: `q[c] = g · X[c]·q[c] / Y[c]`, the input of the projection over its output. It is 1 on a free cell, above 1 at a cap and below 1 at a floor, and is limited to `[e^-30, e^30]`. This is what makes the combined iteration converge to the *joint* KL projection rather than oscillating.

`Σ X[c] = n` holds after each capacity step, so the exit scale of the shared `finalize_weights_buf` changes the cell masses by rounding only.

## Architecture

```mermaid
flowchart TD
    A[c_api] --> B[sinkhorn solve]
    B --> C[Sinkhorn marginal sweep]
    C --> D[kl_box_project_all: solve g]
    D --> E[Dykstra: q = input / output]
    E --> F{converged?}
    F -- no --> C
    F -- yes --> G[finalize_weights_buf]
```

- **Marginal sweep + capacity projection** alternate each iteration.
- **Dykstra state** `q[c]` is carried across iterations (this solver is *not* stateless → no SRAA-m wrapper, unlike RAKING/Greenkhorn).
- The run stops at the tolerance, at a plateau of the convergence rule (status 5) or at `max_iterations` (status 4).
- **Finalize**: Σw=n already holds up to rounding; the `bounds_mode` step still runs (cell: cell masses in `[L_c, U_c]`; unit: per-obs water-fill).
- **Returned weights**: the best candidate of the selected metric (`BestExit`, `return_best` in `src/calib_dispatch.hpp`). The candidates are the start weights, sweeps 1 to 10 and every 10th sweep: scoring every sweep costs up to 11% more time. Each is scored on the weights the exit would return for it.

## Advantages

- **Joint** margin+capacity KL projection via Dykstra — theoretically the cleanest bounded-KL treatment of the box.
- Mass `Σ=n` after every capacity step — no normalize/bounds ordering hazard.
- The capacity step is exact and has no failure mode of its own: every box that the entry checks accept has a projection.

## Drawbacks

- **Stateful** (Dykstra vectors) → cannot use the Anderson/SRAA acceleration that Raking and Greenkhorn use.
- The capacity projection adds a few passes over the cells per iteration.
- First-order convergence; Dykstra can be slow when many cells are simultaneously bound.
- More moving parts than plain raking for the same KL objective.

## Why over-relaxation does not apply to this solver

ORIS accelerates its sweep with successive over-relaxation (`scale = ratio^ω`, `ω > 1`); on the **unprojected** alternating-scaling skeleton this power-law step is *exactly* log-domain SOR on the dual potentials [thibault2021overrelaxed]. The same trick does **not** transfer to leafblower's Sinkhorn, for a structural reason:

- **The equivalence breaks under projection.** This solver is not a bare scaling iteration — every sweep carries the stateful **Dykstra correction vectors `q[c]`** plus a **capacity projection**. Over-relaxing the marginal rescale does not over-relax the projection/correction it is interleaved with, so the clean power-law ≡ SOR identity holds only for the correction-free skeleton, not for the combined iteration.
- **The ORIS θ₂ estimator does not port.** ORIS's adaptive ω reads the squared move of free cells (`S_dX`) as a proxy for the sweep's spectral rate (see *Adaptive ω* in [oris.md](oris.md)). There the move is produced by a **stateless** fixed-point map, so it cleanly reflects `ρ(M_II)`. Here the same observable conflates genuine sweep slowness — which ω could accelerate — with **Dykstra/projection correction grind**, which ω only destabilises. The estimate is inflated toward 1, prescribes a near-ceiling ω, overshoots the part it cannot accelerate, and the iterate enters a limit cycle instead of converging faster.

The recommended and shipped configuration is therefore **plain Sinkhorn (`ω = 1`)** — the joint margin+capacity KL projection described above. Over-relaxation is the distinguishing win of the *stateless* ORIS solver, not of this *stateful* one; see the [overview](00-overview.md) for the family-level summary.

## Mathematical guarantees and proofs

| Claim | Status | Basis |
|-------|--------|-------|
| Sinkhorn marginal scaling converges | **Conditional** | Sinkhorn–Knopp (1967); Franklin–Lorenz, for a positive kernel. With zero targets the kernel is not positive, and a solution must exist. |
| Dykstra converges to the projection onto the intersection of convex sets | **Conditional** | The intersection must be non-empty; otherwise the run returns the best weights it reached. Dykstra (1983); Bauschke–Lewis for Bregman/KL projections. The capacity box and marginal affine sets are convex. |
| The capacity projection is exact | **Strong** | `kl_box_project`: finite variable fixing (`tests/testthat/test-box-projection.R`). |
| `Σ X = n` after every capacity step | **Strong** | The projection solves for this sum; the entry check guarantees that the box can hold it. |
| Convergence rate | **Weak** | No rate bound in-repo; Dykstra rate is problem-dependent. |

**Appraisal: Strong when a solution within the bounds exists.** Both pillars (Sinkhorn scaling, Dykstra projection) are textbook-proven convex results, and the capacity step is exact. When no solution exists, the result is the best candidate of the run, not a proven optimum.

## Code references

| Component | File | Key symbols |
|-----------|------|-------------|
| Capacity projection | `src/calib_dispatch.hpp` | `kl_box_project_all`, `kl_box_project` |
| Dykstra correction | `src/sinkhorn.cpp` | `q[c]`, `X_q`, `X_proj` |
| Marginal sweep | `src/sinkhorn.cpp` | `scale[j]`, `S_kj` |
| Finalize | `src/calib_dispatch.hpp` | `finalize_weights_buf` |

---

## History & seminal sources

The iterative scaling heuristic predates its formal proof by decades. Deming & Stephan (1940) applied it as **Iterative Proportional Fitting** (IPFP) in contingency-table adjustment; economists knew it as the **RAS method** [Bacharach 1965].

**Sinkhorn (1964)** [sinkhorn1964relationship] supplied the first formal convergence proof: every strictly positive square matrix can be written as $D_1 A D_2$ where $D_1, D_2$ are diagonal and $D_1 A D_2$ is doubly stochastic. Alternating row/column normalisation converges to this form.

**Sinkhorn & Knopp (1967)** [sinkhorn1967diagonal] extended the result to rectangular matrices and gave tighter conditions.

**Dykstra (1983)** [dykstra1983] proposed his alternating-projection algorithm for finding the nearest point in the intersection of multiple closed convex sets. The original setting was Euclidean (least-squares). The correction vectors (dual variables) that distinguish Dykstra from plain alternating projections ensure convergence to the true intersection even for non-affine constraint sets.

**Cuturi (2013)** [cuturi2013sinkhorn] recast discrete optimal transport as an entropically regularised linear programme and showed that the dual iterates are exactly Sinkhorn row/column scalings on the Gibbs kernel $K_{ij} = \exp(-C_{ij}/\varepsilon)$. This made Wasserstein distances tractable for machine-learning loss functions (handwritten-digit recognition benchmark improved by orders of magnitude). The paper that established OT as a practical ML tool.

**Benamou, Carlier, Cuturi, Nenna & Peyré (2015)** [benamou2015iterative] generalised the Cuturi framework to a broad class of constrained OT problems—barycenters, multi-marginal transport, capacity-constrained transport, partial transport—by interpreting entropic regularisation as KL-projection onto convex constraint intersections. For affine constraints plain iterative Bregman projections suffice; for non-affine constraints (inequalities, capacity boxes) they required the **Bregman–Dykstra** extension of [dykstra1983] to KL divergence. Published in *SIAM Journal on Scientific Computing* 37(2):A1111–A1138, DOI 10.1137/141000439.

**Peyré & Cuturi (2019)** [peyrecuturi2019computational] is the standard textbook reference for computational OT, covering Sinkhorn complexity ($O(n^2/\varepsilon^2)$–$O(n^2/\varepsilon^3)$), log-domain stabilisation, multiscale schedules, and Wasserstein barycenters. *Foundations and Trends in Machine Learning* 11(5-6):355–607.

---

## Practitioner implementations & use cases

| Library | Language | Backend | Primary use |
|---------|----------|---------|------------|
| **POT** [flamary2021pot] | Python | NumPy / CuPy | General-purpose: standard, partial, unbalanced, semi-relaxed OT; Frank-Wolfe conditional-gradient for semi-relaxed problems |
| **OTT-JAX** | Python/JAX | XLA GPU | Differentiable OT in JAX pipelines; Sinkhorn divergences with JIT + vmap |
| **GeomLoss** (KeOps) | Python/PyTorch | KeOps CUDA | OT as differentiable loss in neural networks; memory-efficient GPU Sinkhorn divergences via online log-sum-exp |

**Dominant use cases (post-2013):** domain adaptation, Wasserstein barycenters, generative-model training (Wasserstein GANs), point-cloud registration, colour transfer, statistical inference with distributional robustness, and assignment / matching problems in combinatorial optimisation.

---

## Known caveats & concerns (literature)

### ε → 0 numerical instability

The Gibbs kernel $K_{ij} = \exp(-C_{ij}/\varepsilon)$ spans extreme ranges as $\varepsilon \to 0$. With costs bounded by 10 and $\varepsilon = 0.01$, entries reach $e^{-1000}$, far below IEEE 754 double precision floor. Catastrophic underflow zeros the kernel rows, causing division-by-zero in the scaling update [peyrecuturi2019computational].

### Entropic blur & regularisation bias

Entropy forces the transport plan to have diffuse support; the regularised plan resembles a mixture of near-isotropic Gaussians. Suboptimality vs. the unregularised plan is bounded by $\varepsilon \log(nm)$ [cuturi2013sinkhorn, peyrecuturi2019computational]. Reducing bias requires smaller $\varepsilon$, which worsens instability.

### Log-domain stabilisation cost

Working with dual potentials $f, g$ and the log-sum-exp trick eliminates underflow. Cost: every update requires per-entry transcendental (`exp`, `log`) evaluations instead of batched matrix-vector products—significantly slower on CPU; GPU implementations compensate with warp-level shuffle reductions [arXiv:2605.00837].

### Convergence rate and ε-dependence

Sinkhorn enjoys geometric (linear) convergence with Birkhoff contraction ratio $\lambda \to 1$ as $\varepsilon \to 0$. The rate degrades exponentially: $1 - \lambda \sim e^{-1/\varepsilon}$ in hard cases [peyrecuturi2019computational]. Overall complexity to approximate unregularised OT within accuracy $\delta$: $\tilde{O}(n^2/\delta^3)$ (Altschuler et al. 2017), improved to $\tilde{O}(n^2/\delta^2)$ for Greenkhorn.

### Dykstra accumulation for non-affine constraints

Standard alternating KL projections converge to the intersection only for affine (equality) constraints. Capacity *boxes* (inequality constraints) require Dykstra correction vectors; omitting them yields incorrect projections [benamou2015iterative].

---

## How leafblower deviates

Leafblower's Sinkhorn is **not** a general entropic OT solver and does not operate on a cost matrix or Gibbs kernel. It is a **survey calibration** engine:

- **No cost matrix / Gibbs kernel.** The starting point is cell-level design weights $X[c]$ (not a joint coupling matrix). There is no $C_{ij}$ or regularisation parameter $\varepsilon$; the KL geometry is implicit in the Sinkhorn marginal sweeps.
- **Capacity projection replaces the column marginal step.** Instead of normalising columns to a target marginal, leafblower projects $X$ onto a capacity box $[L[c], U[c]]$ per cell with `kl_box_project_all`, which finds the one multiplier $g$ that gives the total $n$. This is the Dykstra-projected step from [benamou2015iterative] applied per-cell rather than per row/column of a coupling matrix.
- **Dykstra correction `q[c]`.** After each capacity projection, `q[c]` holds the input of the projection over its output. The next projection starts from $X[c]\,q[c]$, so it remains consistent with all prior constraint resolutions — the KL analogue of Dykstra's correction vectors [dykstra1983, benamou2015iterative].
- **Marginal sweep = Sinkhorn row scaling.** The inner `scale[j]` loop normalises the marginal distribution of $X$ across cells within each category, exactly as Sinkhorn row/column scaling normalises a matrix to its marginals.
- **No entropic bias.** Because there is no $\varepsilon$ parameter, leafblower does not suffer entropic blur. The KL penalty is inherited from the Sinkhorn fixed-point structure, not injected as a regulariser. The target is exact marginal balance, not an approximate transport plan.
- **Output:** calibrated survey weights summing to $n$ (via `finalize_weights_buf`), not a probability coupling matrix.

---

## References

[sinkhorn1964relationship] R. Sinkhorn. "A relationship between arbitrary positive matrices and doubly stochastic matrices." *Annals of Mathematical Statistics*, 35(2):876–879, 1964. DOI: 10.1214/aoms/1177703591.

[sinkhorn1967diagonal] R. Sinkhorn and P. Knopp. "Concerning nonnegative matrices and doubly stochastic matrices." *Pacific Journal of Mathematics*, 21(2):343–348, 1967. DOI: 10.2140/pjm.1967.21.343.

[dykstra1983] R. L. Dykstra. "An algorithm for restricted least squares regression." *The American Statistician*, 37(4):384–386, 1983. DOI: 10.1080/00031305.1983.10483138.

[cuturi2013sinkhorn] M. Cuturi. "Sinkhorn distances: Lightspeed computation of optimal transport." *Advances in Neural Information Processing Systems* 26 (NeurIPS 2013). URL: http://papers.neurips.cc/paper/4927-sinkhorn-distances-lightspeed-computation-of-optimal-transport.

[benamou2015iterative] J.-D. Benamou, G. Carlier, M. Cuturi, L. Nenna, and G. Peyré. "Iterative Bregman projections for regularized transportation problems." *SIAM Journal on Scientific Computing*, 37(2):A1111–A1138, 2015. DOI: 10.1137/141000439.

[peyrecuturi2019computational] G. Peyré and M. Cuturi. "Computational optimal transport: With applications to data sciences." *Foundations and Trends in Machine Learning*, 11(5–6):355–607, 2019. DOI: 10.1561/2200000073. arXiv: 1803.00567.

[flamary2021pot] R. Flamary, N. Courty, A. Gramfort, et al. "POT: Python Optimal Transport." *Journal of Machine Learning Research*, 22(78):1–8, 2021. URL: https://jmlr.org/papers/v22/20-1286.html.
