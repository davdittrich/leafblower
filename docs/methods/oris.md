---
type: Method
title: "oris"
description: "Over-relaxed iterative scaling, the default method: raking on log factors with a guarded longer step."
tags: [method, kl]
generated: { by: claude-code/claude-opus-5-6, at: "2026-12-23T22:50:50+01:00" }
sources:
  - id: oris
    resource: https://github.com/davdittrich/leafblower/blob/master/src/oris.cpp
  - id: dual_sweep
    resource: https://github.com/davdittrich/leafblower/blob/master/src/dual_sweep.hpp
---

# ORIS — Over-Relaxed Iterative Scaling

> Enum: `RK_ALG_ORIS = 1`
> Source: `src/oris.cpp`, `src/dual_sweep.hpp`, `src/oris_internal.hpp`, `src/oris_finalize.cpp`, `src/oris_trajectory.cpp`

## Overview

ORIS is **iterative proportional fitting (IPF / RAS / Sinkhorn–Knopp) on log factors, with a guarded over-relaxed step between two sweeps**. It is the project's default solver. It adjusts cell masses `X[c]` so every marginal sum matches its target while staying as close as possible (in Kullback–Leibler divergence) to the design weights `X_init`.

The solver keeps one log factor `lf` per `(margin k, category j)`, the dual variable, and sweeps the margins repeatedly. It also keeps the masses before the caps, `X_init · exp(Σ_k lf)`. The masses come from `lf` again when one of them leaves the range from 1e-250 to 1e250, so very small masses stay exact.

## Mathematical formulation

### Objective

Minimise the I-divergence (generalized KL) of the calibrated masses from the design masses subject to all marginal constraints:

```
min_X   Σ_c X[c] · log( X[c] / X_init[c] ) − X[c] + X_init[c]
s.t.    Σ_{c ∈ (k,j)} X[c] = T_kj    for every margin k, category j
```

The caps add a box `L[c] ≤ X[c] ≤ U[c]`. ORIS has two goals, and the data decide which one applies:

- **The caps and the targets can be met together.** The sweeps go to the weights that are closest to the design weights.
- **They cannot be met together.** No weights fit, so ORIS returns weights with a low margin KL (`marginal_kl`, the KL of the achieved shares from the targets). When no row has a missing value, a run that ends with the proof is within .1% of the lowest margin KL that the caps allow (see *Refinement*).

Without the box this is the standard raking / maximum-entropy calibration problem. Its dual has one Lagrange multiplier per category; the multiplicative factor is `f_kj = exp(λ_kj)`.

### Margin step (`margin_step`)

With `B` the total mass, `T_kj = t_kj · B`, and `X[c]` the mass of cell `c` within its box:

```
lf_kj ← lf_kj + log( T_kj / S_kj )        S_kj = Σ_{c∈(k,j)} min( max( X_init[c]·exp(Σ_k lf), L[c] ), U[c] )
```

The margins take turns, each one on the masses that the margin before it left. Without caps this is exactly IPF. A category counts as empty only when its mass is 0. When a factor would overflow, the whole step is shortened to a largest factor of `exp(709)`; the next sweep takes the rest. A category with target 0 has no factor: its cells sit at the lower bound.

A cell at a bound moves at most as much as its factor, so `S_kj` ends between its old value and `T_kj`. The dual

```
h(lf) = B · Σ_kj t_kj lf_kj − Σ_c φ_c(Σ_k lf)
```

is concave with gradient `T − S`, so no margin step lowers it.

*Missing rows:* the cells without a category in margin `k` form one more slot. Its log factor is kept at `Σ_j t_kj lf_kj`, and the step uses the target `t_kj · c` that solves the margin together with the fixed total. With this slot, every statement on this page about `h` holds for such margins too.

### Over-relaxed step (`over_relax`)

From the third sweep on, ORIS tries one longer step `d` before each sweep. It recombines the last six sweeps so that the step of the next sweep would be smallest (Anderson extrapolation over five differences, least squares weighted by the target shares).

**Guard.** `lf + d` is accepted only when the slope of `h` there still points up:

```
B · Σ_kj t_kj d_kj − Σ_c X_c(lf + d) · e_c  ≥  its own rounding bound        e_c = Σ_k d[k, g_kc]
```

The bound covers subnormal values too. `h` is concave, so this proves `h(lf + d) ≥ h(lf)`. No difference of two values of `h` is formed, so nothing cancels. A plain sweep follows every longer step. On a problem with a solution, the sweeps thus end at the same weights as the plain iteration.

**Stop proof.** Masses `X` within the box that meet the targets satisfy `B · Σ t_kj d_kj = Σ_c X_c e_c` for every `d`. When the left side is larger than the largest possible right side, no such masses exist. ORIS tests this on every longer step, and on the last sweep when a log factor moved by more than 1. After the proof it takes no longer steps. With `marginal_kl`, when the best margin KL misses the tolerance, the refinement starts there and the sweeps end.

With another metric, except `l1_weight`, ORIS also stops when the fit is flat and it proves that no weights within the caps meet the tolerance (status 6 before the budget is spent).

**When it helps.** It helps when the plain iteration needs many sweeps, because margins overlap or caps bind. When the plain iteration needs few sweeps, both cost about the same.

### Refinement (`kl_refine`, metric `marginal_kl` only)

When no capped solution exists, the clamped sweeps stall at a point that is not the lowest margin KL. Every 10 sweeps ORIS looks at the best margin KL so far. At the first check where it misses the tolerance and fell by less than .1%, or where the stop rule fired, the refinement starts from the best cell masses. It also starts after the sweep where the stop proof above holds. Neither choice reads `max_iterations`.

Each step is an entropic mirror-descent step on the margin KL itself:

```
X ← project( X · exp(−η·s) )        s[c] = Σ_k ∂KL_k/∂X[c] · n
```

`project` is the exit projection: total `n`, every cell in its box. A step is kept only when the margin KL falls, so the refinement never returns a worse fit than its start. `η` is a Barzilai–Borwein step size, times .3 after a rejected step. In the first trial an empty cell starts at its design mass. Later it restarts at `DBL_EPSILON · n`: below that, its growth changes no digit of the KL, and the step would be rejected.

**Proof.** The margin KL is convex when no row has a missing value. Its tangent then gives a lower bound for all weights in the box. When the gap to that bound is at most .1% of the margin KL, the refinement stops. If the bound still lies at or above the tolerance, no weights within the caps meet the targets, and the sweeps stop too (status 6). Else the sweeps continue.

- *Missing rows:* the margin KL is not convex. The tangent of a convex form of it (`D(y)/D · KL_k(y)`) proves that the targets cannot be met, but not that the returned margin KL is the lowest one.
- *Zero targets:* the refinement can give weight to rows of a category with target 0 when that lowers the margin KL. The bound covers such weights too. In a margin without missing rows, the share of these rows is one term of the margin KL. The other terms are not negative, so the share is at most the margin KL. Refined weights that meet the tolerance thus leave less than the tolerance there. With another metric than `marginal_kl` there is no refinement, and these rows stay at `min_weight` unless all other rows are full. When every row lies in such a category, ORIS starts from the design weights.
- *Sweeps win:* when the sweeps meet the tolerance, their weights are returned, because they are the closest to the design weights. So the sweeps go on after the refined weights meet the tolerance, as long as they still move cells. The refined weights are the fallback.
- *Status:* refined weights that meet the tolerance give status 0 only when the convergence rule accepts them. With `improvement` or `plateau` as the only criterion, the rule must have fired in or after the check in which the refinement started. With `stop_when = "all"`, the sweeps themselves must meet the tolerance.
- *Budget:* sweeps and refinement steps share `max_iterations`, and `iterations` counts both. The refinement takes the steps that it needs, and the sweeps get the rest.
- *Larger budget:* the proof can end a run at a margin KL up to about .1% above the one that more sweeps would reach. A larger budget can also end higher when its sweeps then meet the tolerance: they win over refined weights with a lower margin KL.

## Architecture

```mermaid
flowchart TD
    A[harvest.R / c_api] --> B[oris_solve]
    B --> D[one margin step per margin]
    D --> F{converged?}
    F -- no --> G[guarded over-relaxed step, stop proof]
    G --> D
    G -- proof --> R[margin-KL refinement]
    F -- stall --> R
    F -- yes --> J
    R --> J[oris_finalize: obs expand + bounds]
    J --> K[finalize_weights_buf: Σw=n then bounds_mode]
```

- **Core loop**: `oris_solve` in `src/oris.cpp` (kept in one TU — it is the hot path; cold code lives in `oris_finalize.cpp` / `oris_trajectory.cpp`, see no-LTO note in `CLAUDE.md`).
- **Margin order**: every sweep takes the margins in the order of the targets.
- **Acceleration**: built in (see *Over-relaxed step*) and always on, so `accelerate = TRUE` is an error.
- **Finalize**: `finalize_weights_buf` (`calib_dispatch.hpp`) enforces Σw = n, then keeps the cell masses in the cell box `[L_c, U_c]` at total n in both modes (`bound_cell_mass`), then expands (cell = one factor per cell; unit = per-cell water-fill onto the bounded mass; the unit box `U_c` counts only rows with design weight above 0 at `max_weight`, a design-weight-0 row sits at `min_weight`).

## ORIS vs. Sinkhorn (+Dykstra)

Both solve the **same KL/IPF fixed point on the margins** — without caps, the ORIS margin step *is* a Sinkhorn step. They diverge on:

| Axis | ORIS (this method) | Sinkhorn (`sinkhorn.md`) |
|------|---------------------|--------------------------|
| **Box constraint `[L_c,U_c]`** | Every margin sum reads each cell within its box. The total can differ from `n` until the exit. | Enforced **jointly each iteration** by **Dykstra** correction vectors `q[c]` + `kl_box_project_all`, the exact projection onto the capacity box in KL geometry. |
| **State carried between iterations** | The log factors `lf`, and the last six sweeps for the longer step. | The Dykstra correction `q[c]` is iterate-history ⇒ **stateful, not SRAA-able**. |
| **Step control** | Plain step on the bounded masses, and one guarded longer step per sweep. **No proximal term.** | Plain Sinkhorn step + Dykstra; no over-relaxation. |
| **Mass `Σw`** | Re-scaled to `n` at finalize (normalize→bounds order). | `Σ = n` after each capacity step (projection onto total `n`). |
| **No capped solution** | A refinement lowers the margin KL after the stall and proves that no solution exists. | See [sinkhorn.md](sinkhorn.md). |
| **Stopping** | The rule of the user (`check_convergence`), or the proof. | The same rule. The proof ends the run only when the fit is flat too. |

**One-line summary**: ORIS = *Sinkhorn on masses within their box, with one guarded longer step per sweep, then a margin-KL refinement*; Sinkhorn = *plain Sinkhorn with a Dykstra projection onto the box and the total `n` in every iteration*. ORIS does less work per sweep, because it does not hold the total at `n`; the exit does.

## Sources of the over-relaxed step

- **Bertrand & Massias (2021)** [bertrandmassias2021anderson] apply Anderson extrapolation to cyclic coordinate descent and accept a point only when the objective does not get worse. ORIS has the same form, on the dual. It tests the slope instead of comparing two objective values.
- **Thibault, Chizat, Dossal & Papadakis (2021)** [thibault2021overrelaxed] over-relax Sinkhorn with two margins and get global convergence by ensuring that a Lyapunov function falls at each step. The guard of ORIS plays that role for any number of margins and with caps.
- **Tibshirani (2017)** [tibshirani2017dykstra] shows that Dykstra's algorithm is block coordinate descent on the dual. The margin steps are such dual steps. The caps need no blocks of their own here, because every sum reads the masses within the box.

**What is proven, and what is measured.**

- *Proven:* no accepted step lowers the dual `h` (see *Guard*), for any number of margins and with caps.
- *Measured only:* the speed. No theorem gives the rate of the longer step, and it is not proven to be optimal.
- *The name:* classic over-relaxation raises each factor to one power `ω`. ORIS extrapolates from earlier sweeps instead, which has the same purpose.

**Why not the optimal `ω`.** `ω = 2/(1 + √(1 − ϑ₂))` gives the fastest local rate for two margins without caps [lehmann2022overrelaxation, Theorem 1]. With more margins or with binding caps, that theorem does not apply. On 65 small problems with the exact `ϑ₂`, the sweeps to a largest share error of 1e-10 were:

| Problems | Plain sweeps | Optimal `ω` of the theorem | ORIS |
|---|---|---|---|
| 2 margins, no caps | 300 | 240 | 220 |
| 3 margins, no caps | 170 | 160 | 100 |
| 5 margins, no caps | 440 | 500 | 240 |
| 2, 3 and 5 margins, caps | 2,310 | 1,570 | 710 |

> **Not the iEPPA paper.** The solver was originally (mis)named "iEPPA" after Chu, Liang, Toh & Yang, *"An efficient implementable inexact entropic proximal point algorithm…"* (arXiv:2011.14312) [chu2022ieppa]. That paper's **headline contribution — an outer inexact entropic-proximal-point loop with a re-centered Bregman term to solve a transport-cost LP (`min⟨C,X⟩`) without `ε → 0` blow-up — is NOT implemented here.** Survey calibration has no transport cost (`C = 0`), at which the outer proximal loop is mathematically inert (it scales the objective but does not move the argmin); only the paper's *inner* Sinkhorn-style scaling sweep survives, and that inner sweep is just IPF. So citing arXiv:2011.14312 as the basis over-claims a contribution the code does not contain. It remains a valid *optimal-transport-context* reference (it wraps the same Sinkhorn/algBCD inner loop), but the canonical sources for what ORIS actually does are the papers above plus the classical IPF/I-projection lineage. The rename `iEPPA → ORIS` records exactly this correction.

## Relation to Sinkhorn and Greenkhorn (one principle, three update schemes)

ORIS, the [Sinkhorn](sinkhorn.md) solver, and [Greenkhorn](greenkhorn.md) are **three update schemes for the same underlying computation**: alternating KL (Bregman) projection of an initial mass onto marginal-constraint sets — equivalently, **block/coordinate dual ascent on the entropic-OT (maximum-entropy) dual**. Fienberg (1970) and Csiszár (1975) [csiszar1975idivergence] established the shared geometric picture; Cuturi (2013) [cuturi2013sinkhorn] recast it as the entropic-OT inner loop on the kernel `K = exp(−C/ε)` (here `C = 0`, so `K` is the design-weight prior). All three converge to the **same fixed point** — the I-projection satisfying every margin — and differ only on **two orthogonal axes**:

**Axis 1 — which/how-many constraints per step (coordinate-selection):**

| Scheme | Per step | Selection |
|--------|----------|-----------|
| **Sinkhorn** (2-marginal) | normalise *all* rows, then *all* columns | full parallel within a margin, strict alternation between the two |
| **Cyclic / Gauss–Seidel IPF = ORIS core** | normalise margins one at a time, round-robin over the K margins | one margin block per step, sweep order matters (Gauss–Seidel) |
| **Greenkhorn** | normalise only the **single margin with the largest KL** to its targets (`argmax_k KL_k`) | greedy coordinate descent on the dual |

In the pure 2-marginal case Sinkhorn and cyclic IPF coincide; with `K > 2` margins they differ in sweep structure. Greenkhorn (Altschuler–Weed–Rigollet 2017 [altschuler2017greenkhorn]) trades the full sweep for a greedy single-coordinate pick and proves the **same asymptotic linear rate** as Sinkhorn with a better near-linear-time constant on sparse problems.

**Axis 2 — step length (relaxation), orthogonal to Axis 1:** over-relaxation raises the multiplicative ratio to the power `ω` instead of `1`. This is independent of *which* coordinate is updated — it rescales *how far* each chosen projection moves. ORIS keeps `ω = 1` in each projection and takes its longer step on the whole vector of log factors, between two sweeps; classical Sinkhorn uses `ω = 1` only.

**Differences in short.**

- **vs. Sinkhorn (+Dykstra)**: the same fixed point. ORIS takes a longer step between sweeps and reads each cell within its box. Sinkhorn projects onto the box and the total `n` in every iteration. (Full table under *ORIS vs. Sinkhorn* above.)
- **vs. Greenkhorn**: each Greenkhorn step takes the margin with the largest KL to its targets. ORIS takes all margins in a fixed order and tries a longer step between two sweeps.

## Advantages

- **Simple, cheap iterations**: each sweep is O(non-zero cell incidences). The longer step solves a system of order at most 5, and no larger one.
- **Robust default**: converges on severely skewed dual landscapes where interior-point/Newton methods stall.
- **Range**: masses that become very small or very large are computed from the log factors again, so no sweep has to restart.
- **Zero targets** never become a factor. In the sweeps, the cells of such a category sit at the lower bound (exactly 0 when `min_weight` is 0), and the other margins count that mass.
- **The over-relaxed step** needs a fifth of the sweeps of the plain iteration on a mixed test set, and it needs no option.

## Drawbacks

- **Linear (first-order) convergence** — slow when margins are highly correlated (ill-conditioned).
- The dual never falls, but the margin KL can be higher than that of the plain sweeps after the same few sweeps.
- When the target of a category lies within about 1e-7 of its capacity, the last digits need many sweeps.
- The sweeps stall above the lowest margin KL when no capped solution exists. The refinement closes that gap for `marginal_kl` only.

## Mathematical guarantees and proofs

| Claim | Status | Basis |
|-------|--------|-------|
| Without caps, converges to the unique KL projection when a solution with positive masses exists | **Strong** | Classical Sinkhorn–Knopp / IPF convergence (Csiszár 1975; Sinkhorn–Knopp 1967); the margin step is exactly IPF, and the guard never lowers the dual |
| Bounded-KL (margins ∩ box) convergence | **Strong** | Csiszár (1975) / Csiszár–Tusnády (1984) cyclic I-projection, linear under Slater (spec §9) |
| Geometric (linear) convergence rate | **Moderate** | Holds for IPF under positivity; rate depends on the contraction modulus of the margin coupling. Not re-derived in-repo |
| Refinement ends within .1% of the lowest margin KL in the box (no missing rows) when it reports the proof | **Strong** | Tangent bound of a convex function over the box at total `n`; the returned point and the bound are both evaluated, not assumed |
| No step lowers the dual `h`, with caps and missing rows | **Strong** | Margin step: the bounded sum ends between its old value and the target. Longer step: the slope at its far end, with a rounding bound; `h` is concave |
| The stop proof is never wrong: no weights within the caps meet the targets | **Strong** | An equation that all solutions satisfy, against its largest value over the box; the test leaves room for the rounding error |
| Fewer sweeps than the plain iteration | **Measured** | 4,500 random problems, a third of them without a solution: a fifth of the sweeps of the version before. Not proven for each problem |

**Appraisal (GRADE-style): Strong for the solution, measured for the speed.** The limit rests on proven IPF and dual ascent. How many sweeps the longer steps save is measured.

## Code references

| Component | File | Key symbols |
|-----------|------|-------------|
| Core loop | `src/oris.cpp` | `oris_solve` |
| Margin step, over-relaxed step, guard, stop proof | `src/dual_sweep.hpp` | `margin_step`, `over_relax`, `dual_move`, `end_sweep` |
| Refinement | `src/oris_finalize.cpp`, `src/calib_dispatch.hpp` | `kl_refine`, `margin_kl_slope`, `tangent_gap` |
| Exit and status | `src/oris_finalize.cpp` | `oris_finalize` |
| Trajectory diagnostics | `src/oris_trajectory.cpp` | — |
| Shared finalize | `src/calib_dispatch.hpp` | `return_best`, `finalize_weights_buf` |
| Sources of the over-relaxed step | [bertrandmassias2021anderson], [thibault2021overrelaxed], [tibshirani2017dykstra] | guarded extrapolation, Lyapunov guard, dual blocks |

## History & seminal sources

The algorithm at the core of this solver — plain Sinkhorn–Knopp / IPF — has been independently discovered across at least three disciplines.

**Earliest recorded use.** J. Kruithof (1937) used what he called the "double factor method" to predict telephone traffic between switching stations, scaling an origin–destination matrix row-by-row then column-by-column [kruithof1937]. G.V. Sheleikhovskii applied a functionally identical procedure to traffic-network analysis around the same period.

**Statistical canonisation.** W.E. Deming and F.F. Stephan (1940) formalized the algorithm to adjust sampled cross-tabulations from the US Census of Population so that internal cells matched updated marginal totals from the full census while preserving the sample correlation structure [demingstephan1940]. Ironically their derivation sought to minimize a Pearson chi-square; the algorithm they constructed actually converges to a maximum-entropy (minimum KL) solution, not chi-square. This paper is conventionally treated as the procedure's birth in the statistical literature.

**Matrix-theoretic analysis.** Richard Sinkhorn (1964) proved that every positive square matrix is diagonally equivalent to a doubly stochastic matrix; Sinkhorn and Knopp (1967) extended this to non-negative matrices and doubly stochastic targets [sinkhorn1967diagonal]. In applied mathematics the procedure is therefore called the *Sinkhorn–Knopp algorithm* or *diagonal scaling*.

**I-divergence geometry.** L.M. Bregman (1967) gave the first proof of necessary and sufficient conditions for convergence of IPF on matrices with zeros using an L1 approach. I. Csiszár (1975) independently established the same conditions via information geometry, showing that IPF computes successive I-projections (KL-projections) onto affine marginal constraint sets [csiszar1975idivergence]. Csiszár and Tusnády (1984) then proved convergence of alternating minimization (the general class containing IPF) from an information-geometry standpoint and derived the linear convergence rate [csiszartusnady1984].

**Optimal-transport context.** Cuturi (2013) recast Sinkhorn iteration as the inner loop for entropy-regularized optimal transport, igniting the modern machine-learning interest in the algorithm and enabling GPU-parallel computation [cuturi2013sinkhorn]. Peyré & Cuturi (2019) [peyrecuturi2019computational] is the standard reference for the entropic-OT view of the whole family.

**Over-relaxation.** Thibault, Chizat, Dossal & Papadakis (2021) [thibault2021overrelaxed] introduced overrelaxed Sinkhorn–Knopp with a factor `ω ∈ (0,2)`; Lehmann, von Renesse, Sambale & Uschmajew (2022) [lehmann2022overrelaxation] derived its local rate and optimal `ω` for two margins; Soma & Uschmajew (2024) [soma2024operator] extended it to operator scaling. Anderson extrapolation of coordinate descent with an objective guard is due to Bertrand & Massias (2021) [bertrandmassias2021anderson]. The Chu–Liang–Toh–Yang iEPPA paper [chu2022ieppa] adds an outer proximal-point driver that ORIS does **not** implement (it is inert at `C = 0`).

## Practitioner implementations & use cases

IPF/raking is the dominant post-survey adjustment method in official statistics and academic survey research. Implementations across ecosystems:

| Package | Language | Function | Algorithm | Bounds support | Citation |
|---------|----------|----------|-----------|----------------|---------|
| `survey` | R | `rake()` / `calibrate()` | Raking (multiplicative IPF) + GREG + logit | Yes — `bounds=` arg; logit mandatory | [lumley2010survey] |
| `ipfp` | R | `ipfp()` | Classical IPF (C implementation) | No | [blocker2022ipfp] |
| `mipfp` | R | `Ipfp()` | IPFP + ML + chi-square + LSQ on N-dimensional arrays | No explicit bounds | [barthelemy2018mipfp] |
| `icarus` | R | `calibration()` | GREG + raking + logit (Calmar-inspired) | Yes — simplex / bisection | [rebecq2017icarus] |
| `ReGenesees` | R | `e.calibrate()` | GREG + raking + logit via Newton–Raphson | Yes — mandatory for logit | [zardetto2015regenesees] |
| `ipfn` | Python | `ipfn()` | Classical multi-dimensional IPFP | No | — |
| `ipfraking` | Stata | `ipfraking` | Raking (outer-inner cycle) | Yes — hard trimming | [kolenikov2014ipfraking] |
| CALMAR/CALMAR2 | SAS macro | `%CALMAR` | GREG + raking + logit (Deville–Särndal) | Yes — `LO=` / `UP=` args | [sautory1993calmar] |

**Use cases.** Three domains account for the vast majority of deployed IPF:

1. **Survey calibration / raking** — adjusting panel or telephone-poll weights to match known demographic margins (age, sex, education, region). Deville and Särndal (1992) [devillesarndal1992] unified the family of calibration estimators, showing that raking corresponds to the multiplicative distance function minimised subject to marginal constraints. This is the exact problem our solver targets.

2. **Population synthesis for agent-based models** — constructing a synthetic individual-level population from aggregate census cross-tabulations so that simulated agents reproduce observed marginal distributions. IPF is the workhorse here; Barthélemy and Toint (2013) provide a practical review [barthelemy2013popsynth].

3. **Input–output table updating (RAS)** — national accounts statisticians use RAS (a synonym for two-dimensional IPF) to update supply/use tables when only new row and column totals are available [holy2019ras].

## Known caveats & concerns (literature)

The following failures are documented across the sources above and in the practitioner literature.

**Zero-cell / structural-zero failures.** IPF preserves the exact zero pattern of the seed matrix by induction: entry $(i,j)$ is zero after any number of iterations iff it was zero initially [csiszar1975idivergence]. If a target margin is strictly positive but the corresponding sample cell is empty (a *sampling zero*), the multiplicative update divides by zero and the algorithm fails. The necessary and sufficient condition for convergence (Bregman 1967; Csiszár 1975) is the existence of a joint distribution that satisfies all margins *and* has the same zero pattern as the seed. If no such distribution exists, the IPF sequence does not converge to a single matrix.

**Oscillation between two accumulation points.** When margins are structurally incompatible (the intersection of the two constraint sets is empty), IPF does not diverge to infinity — it oscillates. Pukelsheim (2012–2014) [pukelsheim2014biproportional] proved that the even-step and odd-step subsequences each converge to their own distinct accumulation points, giving the algorithm a predictable two-cycle behavior. This is the worst case; if only sampling zeros cause incompatibility, convergence is still lost but the oscillation is less structured.

**Bounds and convergence interference.** Hard weight trimming (clipping individual weights to $[L, U]$) restricts the feasible region. If the trimmed feasible set does not intersect the marginal-constraint set, the bounded algorithm cannot converge to a calibrated solution — it will produce a solution that satisfies bounds but misses margins, or iterate without converging [battaglia2009practical]. This is the central trade-off practitioners face: tighter bounds reduce extreme-weight variance inflation but increase the risk of divergence or residual margin error.

**Margin inconsistency across sources.** If control totals are drawn from different surveys, their sums may not agree (e.g., gender margins sum to N₁ while age margins sum to N₂). IPF has no mechanism to detect or resolve such inconsistency; it will cycle forever or fail silently. Battaglia et al. (2009) [battaglia2009practical] flag this as a frequent real-world failure mode.

**Category sparseness.** Categories comprising fewer than ~1–2% of the sample create near-zero denominators in the Sinkhorn ratio, slowing convergence and amplifying rounding errors. Combining sparse categories before fitting is the standard recommendation.

**Variance estimation after raking.** Raking converts fixed design weights into random variables, invalidating naive standard-error formulas. Taylor linearization requires access to the unadjusted design weights and second-order selection probabilities, which are rarely available in public-use files. Replication methods (jackknife, bootstrap) are the practical fallback, but if calibration fails to converge within a replicate subsample the replicate weight is undefined, biasing the variance estimator upward [battaglia2009practical].

**Margin ordering effects.** Because IPF sweeps margins cyclically, the order in which margins are updated affects transient behavior. For decomposable graphical models, Darroch, Lauritzen and Speed showed that an optimal ordering exists under which IPF converges in one or two full sweeps; in general there is no universal ordering rule. Empirically, margins with many fine-grained categories placed last tend to give worse model fit when they have low correlation with other controls.

## How leafblower deviates

The table below maps standard IPF idioms to leafblower's design choices. All claims are grounded in `src/oris.cpp` and the design spec.

| Axis | Standard IPF / common packages | leafblower (this solver) | Better for / Worse for |
|------|-------------------------------|--------------------------|------------------------|
| **Iteration unit** | Observation-level: scale each row/column of the raw weight matrix | **Cell-level**: compress all observations sharing the same covariate pattern into a single mass `X[c]`; only `M_cell ≪ n` cells iterated | Better: O(M_cell·K) vs O(n·K) per sweep — 10–100× faster at high compression. Worse: all obs in a cell receive identical relative adjustment (design weights preserved within cell, not freed), except where row bounds act in unit mode |
| **Step size** | Plain multiplicative ratio in `survey::rake`, `ipfp`, `mipfp` | Plain ratio on the bounded masses, and one guarded longer step between two sweeps | Better: fewer sweeps when margins overlap or caps bind. Worse: one more pass over the cells per sweep |
| **Bounds handling** | Either no bounds (`ipfp`, `mipfp`), or bounds folded into every iteration via bisection or logit transform (`survey`, `icarus`, `ReGenesees`) | Every margin sum reads each cell within its box; `finalize_weights_buf` restores the total `n` within the box at the exit | Better: no inner loop, and a refinement for problems without a capped solution. Worse: the iterates hold the box, but the total `n` only at the exit |
| **Acceleration** | None in most packages; SQUAREM in some R wrappers | Anderson extrapolation of the log factors, accepted only when the dual cannot fall | Better: always on, no option |
| **Zero-cell semantics** | Division-by-zero halts or NaN-propagates | A cell with `X_init[c] = 0` stays at 0. A category with a positive target and no design mass stops the run at entry with `RK_ERR_INFEAS` | Better: the message names the margin and the category, instead of silent NaN. Same fundamental limitation: a zero seed cell cannot be filled |
| **Convergence criterion** | Max absolute margin error < tol | Metric-improvement + plateau detection (`kErrCheckInterval`, best-iterate tracking) | Better: detects stalls that look like slow convergence, and returns the best fit reached (status 6). Worse: slightly more complex stopping logic; can terminate early on a metric plateau that would eventually resolve |
| **Variance estimation** | Replication or Taylor linearization (design-weight aware) | Not provided — leafblower is a weight-production library, not a variance estimator | Out of scope by design; downstream tools must account for calibration |

**Summary.** leafblower combines cell compression, margin steps on bounded masses and a guarded longer step. The iteration cost depends on `M_cell`, not on `n`, so the design pays off when `M_cell ≪ n` — the common case in production survey calibration. When tight caps rule the targets out, the sweeps end with a proof and the refinement lowers the margin KL.

## References

- [demingstephan1940] W.E. Deming and F.F. Stephan, "On a Least Squares Adjustment of a Sampled Frequency Table When the Expected Marginal Totals are Known," *Annals of Mathematical Statistics*, 11(4):427–444, 1940. doi:10.1214/aoms/1177731829
- [sinkhorn1967diagonal] R. Sinkhorn and P. Knopp, "Concerning nonnegative matrices and doubly stochastic matrices," *Pacific Journal of Mathematics*, 21(2):343–348, 1967.
- [csiszar1975idivergence] I. Csiszár, "I-Divergence Geometry of Probability Distributions and Minimization Problems," *Annals of Probability*, 3(1):146–158, 1975. doi:10.1214/aop/1176996454
- [csiszartusnady1984] I. Csiszár and G. Tusnády, "Information Geometry and Alternating Minimization Procedures," *Statistics & Decisions*, Supplement 1:205–237, 1984.
- [chu2022ieppa] H.T.M. Chu, L. Liang, K.-C. Toh, and L. Yang, "An efficient implementable inexact entropic proximal point algorithm for a class of linear programming problems," arXiv:2011.14312v3, 2022. doi:10.48550/arXiv.2011.14312
- [cuturi2013sinkhorn] M. Cuturi, "Sinkhorn Distances: Lightspeed Computation of Optimal Transport Distances," *Advances in Neural Information Processing Systems* 26, 2013. arXiv:1306.0895
- [thibault2021overrelaxed] A. Thibault, L. Chizat, C. Dossal, and N. Papadakis, "Overrelaxed Sinkhorn–Knopp Algorithm for Regularized Optimal Transport," *Algorithms*, 14(5):143, 2021. doi:10.3390/a14050143 (arXiv:1711.01851)
- [lehmann2022overrelaxation] T. Lehmann, M.-K. von Renesse, A. Sambale, and A. Uschmajew, "A note on overrelaxation in the Sinkhorn algorithm," *Optimization Letters*, 16(8):2209–2220, 2022. doi:10.1007/s11590-021-01830-0 (arXiv:2012.12562)
- [soma2024operator] T. Soma and A. Uschmajew, "Accelerating operator Sinkhorn iteration with overrelaxation," arXiv:2410.14104, 2024.
- [altschuler2017greenkhorn] J. Altschuler, J. Weed, and P. Rigollet, "Near-Linear Time Approximation Algorithms for Optimal Transport via Sinkhorn Iteration," *Advances in Neural Information Processing Systems* 30, 2017. arXiv:1705.09634
- [peyrecuturi2019computational] G. Peyré and M. Cuturi, "Computational Optimal Transport," *Foundations and Trends in Machine Learning*, 11(5–6):355–607, 2019. arXiv:1803.00567
- [devillesarndal1992] J.-C. Deville and C.-E. Särndal, "Calibration Estimators in Survey Sampling," *Journal of the American Statistical Association*, 87(418):376–382, 1992. doi:10.1080/01621459.1992.10475217
- [lumley2010survey] T. Lumley, *Complex Surveys: A Guide to Analysis Using R*, Wiley, 2010.
- [blocker2022ipfp] A.W. Blocker, *ipfp: Fast Implementation of the Iterative Proportional Fitting Procedure in C*, CRAN, 2022. doi:10.32614/CRAN.package.ipfp
- [barthelemy2018mipfp] J. Barthélemy and T. Suesse, "mipfp: An R Package for Multidimensional Array Fitting and Simulating Multivariate Bernoulli Distributions," *Journal of Statistical Software, Code Snippets*, 86(2):1–20, 2018. doi:10.18637/jss.v086.c02
- [rebecq2017icarus] A. Rebecq, *icarus: Calibrates and Reweights Units in Samples*, CRAN, 2017.
- [zardetto2015regenesees] D. Zardetto, "ReGenesees: an Advanced R System for Calibration, Estimation and Sampling Error Assessment in Complex Sample Surveys," *Journal of Official Statistics*, 31(2):177–203, 2015.
- [kolenikov2014ipfraking] S. Kolenikov, "Calibrating survey data using iterative proportional fitting (raking)," *Stata Journal*, 14(1):22–59, 2014.
- [sautory1993calmar] O. Sautory, "La macro CALMAR: redressement d'un échantillon par calage sur marges," *Documents de Travail*, INSEE, F9310, 1993.
- [barthelemy2013popsynth] J. Barthélemy and P.L. Toint, "Synthetic Population Generation Without a Sample," *Transportation Science*, 47(2):266–279, 2013.
- [holy2019ras] V. Holý and K. Šafr, "Disaggregating Input-Output Tables by the Multidimensional RAS Method," arXiv:1704.07814, 2019.
- [battaglia2009practical] M.P. Battaglia, D.C. Hoaglin, and M.R. Frankel, "Practical Considerations in Raking Survey Data," *Survey Practice*, 2(5), 2009. doi:10.29115/SP-2009-0019
- [pukelsheim2014biproportional] F. Pukelsheim, "Biproportional Scaling of Matrices and the Iterative Proportional Fitting Procedure," *Annals of Operations Research*, 215(1):269–283, 2014.
- [kruithof1937] J. Kruithof, "Telefoonverkeersrekening," *De Ingenieur*, 52:E15–E25, 1937.
