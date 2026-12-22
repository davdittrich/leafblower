#include "lbw_config.h"
#include "logit_calib.hpp"
#include "calib_dispatch.hpp"
#include "calib_linalg.hpp"
#include "cell_table.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numeric>
#ifndef LBW_NO_R
#  include <R_ext/Print.h>
#  include <R_ext/Lapack.h>
#  include <R_ext/RS.h>     // F77_CALL
#  ifndef FCONE
#    define FCONE
#  endif
#else
#  define Rprintf(...) fprintf(stderr, __VA_ARGS__)
// System LAPACK declaration for the Python build (eb79.18 min-norm warm-start).
extern "C" {
    void dsyevd_(const char* jobz, const char* uplo, int* n, double* A, int* lda,
                 double* w, double* work, int* lwork, int* iwork,
                 int* liwork, int* info);
}
#  define F77_CALL(x) x ## _
#  define FCONE
#endif

namespace lbw {

// GH1-F34: true only when no cell masses u with L <= u <= U and total n meet every margin target
// T = targets * n. For any finite r and nu, with g_c = sum_k r[k, g_ck] (a missing value adds no
// term), such a u has
//   r'T = sum_c g_c u_c <= nu n + sum_c max((g_c - nu) L_c, (g_c - nu) U_c),
// so a larger r'T is a proof (Farkas). nu is the g of the cell where a fill from L toward U in
// descending g reaches n: it makes the right side smallest.
// Rounding, with u = eps / 2 and G_c = sum_k |r[k, g_ck]|: r'T has nct products and sums of terms
// whose T carries one rounding and up to nct more from targets that sum to 1 only after rounding:
// (2 nct + 1) u sum |r| T. The K-term sum g_c and the subtraction of nu err by K u (G_c + |nu|);
// the maximum changes by at most U_c times that (0 <= L <= U). The product, the rounding of U_c
// and the M-term sum add (M + 2) u (G_c + |nu|) U_c; nu n and that sum add (M + 3) u |nu| n.
// The factor (M + nct + K + 4) eps is at least the total in every term, and the factor 2 in
// eps = 2 u covers the second-order terms and the rounding of the bound itself. U = Inf or an
// overflow makes the bound Inf or NaN: no proof.
static bool proven_out_of_reach(const CalibState& st, const CellTable& ct,
                                const std::vector<int>& cat_offset, const std::vector<double>& r,
                                const std::vector<double>& L, const std::vector<double>& U) {
    const int M = ct.M_cell;
    const double n = static_cast<double>(st.n);
    std::vector<double> g(M, 0.0), G(M, 0.0);
    double rT = 0.0, size = 0.0;
    for (int k = 0; k < st.K; k++) {
        const double* rk = r.data() + cat_offset[k];
        for (int j = 0; j < st.cat_counts[k]; j++) {
            const double t = rk[j] * (st.targets[k][j] * n);
            rT += t;
            size += std::fabs(t);
        }
        for (int c = 0; c < M; c++) {
            const int j = ct.g_per_cell[k][c];
            if (j >= 0 && j < st.cat_counts[k]) { g[c] += rk[j]; G[c] += std::fabs(rk[j]); }
        }
    }
    if (!std::isfinite(size)) return false;  // also keeps NaN out of the sort

    std::vector<int> order(M);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return g[a] > g[b]; });
    double room = n, nu = g[order.back()];
    for (int c = 0; c < M; c++) room -= L[c];
    for (int c : order) if ((room -= U[c] - L[c]) <= 0.0) { nu = g[c]; break; }

    double support = nu * n;
    size += std::fabs(support);
    for (int c = 0; c < M; c++) {
        const double f = g[c] - nu;
        support += f * (f > 0.0 ? U[c] : L[c]);
        size += (G[c] + std::fabs(nu)) * U[c];
    }
    return rT - support > (static_cast<double>(M) + r.size() + st.K + 4.0) *
                              std::numeric_limits<double>::epsilon() * size;
}

LogitCalibResult logit_calibrate(CalibState& st) {
    LogitCalibResult res;
    // Logit defaults differ from CalibResult — override here to preserve existing behavior.
    res.base.status                       = RK_ERR_NOCONV;
    res.base.convergence_metric           = static_cast<int>(CalibMetric::CHI2);
    res.base.convergence_rule             = 0;
    res.base.convergence_tol             = 0.0;
    res.base.convergence_iter             = -1;
    res.base.convergence_minimized_metric = static_cast<int>(CalibMetric::CHI2);
    res.base.convergence_solver_objective = std::numeric_limits<double>::infinity();
    res.base.best_iter                    = 1;

    // Input validation: logit with max_weight=Inf blows up
    if (!std::isfinite(st.max_weight) || st.max_weight <= 0.0) {
        res.base.status = RK_ERR_BADARG;
        std::snprintf(res.message, sizeof(res.message),
            "logit: max_weight must be finite and positive");
        return res;
    }
    if (st.min_weight >= st.max_weight) {
        res.base.status = RK_ERR_BADARG;
        std::snprintf(res.message, sizeof(res.message),
            "logit: min_weight (%.4g) >= max_weight (%.4g)",
            st.min_weight, st.max_weight);
        return res;
    }

    CellTable ct;
    std::vector<double> X_init;
    double hi_eff;
    std::vector<double> L_cell, U_cell;
    std::vector<int> cat_offset;
    int nct;
    if (lbw::solver_setup_ct(st, ct, X_init, hi_eff, L_cell, U_cell,
                              cat_offset, nct, res) != RK_OK)
        return res;

    const int M = ct.M_cell;
    const int K = st.K;

    // cells_per_cat[k][j] = list of cell indices in bucket (k,j)
    auto cells_per_cat = lbw::build_cells_per_cat(ct, K, st.cat_counts);

    // Newton state
    std::vector<double> lambda(nct, 0.0);   // dual variables; initialized below from design-weight logit-inverse
    std::vector<double> w(M, 0.0);          // calibrated cell masses
    std::vector<double> D_eff(M, 0.0);      // Newton weights = (U-L)*sigma*(1-sigma)
    std::vector<double> N(nct * nct, 0.0);  // normal equations matrix
    std::vector<double> b(nct, 0.0);        // residuals / Newton RHS
    BestExit be(st, ct, X_init);  // the start point and every Newton iterate are candidates

    const double tol = convergence_abs_tol(st.convergence_cfg, st.tol_abs);
    const char* failed = nullptr;  // the part of a step that failed numerically

    constexpr double kDeffFloor = 1e-6;  // floor prevents D_eff→0 when sig saturates (sig→0 or 1)
    // Rationale: D_eff[c] = max(kDeffFloor*range, range*sig*(1-sig)).
    // At saturation (|z|→∞, sig→0 or 1), sig*(1-sig)→0 and D_eff→0 without this floor,
    // causing the Newton step b/D_eff to blow up. kDeffFloor=1e-6 scales with range
    // (cell capacity), so the absolute floor is proportional to the feasible weight
    // interval — correctly small for tight-bound cells and correctly large for wide ones.
    // Profiling on convergent configs (K=2..4, ranges 0.3–5.0, seeds 1/10/42):
    //   floor=1e-8*range, 1e-6*range (current), 1e-4*range, 1e-4/range (inverse)
    //   all produce identical iters and max_err — the floor is inactive on all
    //   tested convergent configs. On infeasible/near-infeasible tight-bound
    //   configs (where logit hits iter ceiling regardless), none of the variants
    //   changes the budget-exhausted outcome either.
    // Proposed 1e-4/range (inverse scaling) was REJECTED: it scales INVERSELY with
    // range, giving a LARGER absolute floor for tight-bound cells (small range),
    // which would ADD more damping — the opposite of the stated "over-damp" concern.
    // The current 1e-6*range is correct: tight-bound cells get a proportionally
    // small floor, wide-bound cells get a proportionally large one.
    constexpr double kInitSigmaEps = 1e-4;  // clips sigma_target to [eps, 1-eps] bounding z_target
    constexpr int    kMaxHalvings = 10;   // max Armijo halvings; alpha_min = 2^-10 ≈ 1e-3
    constexpr double kArmijoC     = 0.01; // Armijo sufficient-decrease constant
    constexpr double kMaxDeltaZ   = 2.0;  // max z-shift per Newton step (norm guard)
    constexpr double kArmijoHalving = 0.5;
    constexpr double kLambdaInitRejectAbs = 10.0;  // reject lambda_0 if any component exceeds this

    // Layer 2: design-weight initialization — place lambda_0 in convergence basin
    // Solve (AA^T)lambda_0 = Az_target where z_target[c] = logit(sigma_target[c])
    // and sigma_target[c] = clip((X_init[c]-L[c])/(U[c]-L[c]), eps, 1-eps)
    {
        std::vector<double> z_target(M, 0.0);
        for (int c = 0; c < M; c++) {
            double range = U_cell[c] - L_cell[c];
            if (range < 1e-12) { z_target[c] = 0.0; continue; }  // degenerate: L==U
            double sig0 = (X_init[c] - L_cell[c]) / range;
            sig0 = std::clamp(sig0, kInitSigmaEps, 1.0 - kInitSigmaEps);
            z_target[c] = std::log(sig0 / (1.0 - sig0));
        }
        // b_init[cat_offset[k]+j] = sum of z_target over bucket (k,j)
        std::vector<double> b_init(nct, 0.0);
        for (int k = 0; k < K; k++)
            for (int j = 0; j < st.cat_counts[k]; j++)
                for (int c : cells_per_cat[k][j])
                    b_init[cat_offset[k] + j] += z_target[c];
        // Normal equations with D_eff=1 (uniform: purely geometric initialization).
        // N_init = A·A^T is rank-deficient when margins are collinear/redundant
        // (rank < nct). eb79.18: solve (AA^T)λ0 = b_init via a MIN-NORM pseudo-inverse
        // (symmetric eigendecomposition, dsyevd), NOT ridge-Cholesky. The old ridge
        // solve put ≈z_target on EACH redundant dual, so z_c = Σ_k λ0[k] summed the
        // SAME z_target over the R redundant margins ⇒ z_c = R·z_target ⇒ σ→0 ⇒ every
        // cell collapsed to L at iter 0 ⇒ D_eff floor ⇒ non-descent Newton ⇒ STALL
        // (verified: eb79.18 WU1 trace — max|λ0|=2.303=|z_target|, w=[L,L], resid≈90).
        // The min-norm solution distributes z_target across the redundant duals (each
        // = z_target/R), so z_c = z_target and the start sits at the feasible design
        // point. Exact (residual-0) start holds iff z_target ∈ range(A^T); otherwise
        // this is the best L2 projection — still a bounded, well-conditioned start.
        std::vector<double> D_ones(M, 1.0);
        std::vector<double> N_init(static_cast<size_t>(nct) * nct, 0.0);
        if (compute_normal_equations(ct, D_ones.data(), N_init.data(),
                                     cat_offset.data(), K, (size_t)nct) == RK_OK) {
            // Symmetric eigendecomposition N_init = V diag(σ) V^T. dsyevd overwrites
            // N_init with V (column-major: V[:,i] = N_init[i*nct .. i*nct+nct-1]);
            // eigvals ascending in `eigvals`.
            std::vector<double> eigvals(nct, 0.0);
            int dsy_n = nct, dsy_lda = nct, dsy_info = 0;
            double wkopt = 0.0; int iwkopt = 0, lwork = -1, liwork = -1;
            F77_CALL(dsyevd)("V", "U", &dsy_n, N_init.data(), &dsy_lda, eigvals.data(),
                             &wkopt, &lwork, &iwkopt, &liwork, &dsy_info FCONE FCONE);
            if (dsy_info == 0) {
                lwork = static_cast<int>(wkopt); liwork = iwkopt;
                std::vector<double> work(std::max(1, lwork));
                std::vector<int>    iwork(std::max(1, liwork));
                F77_CALL(dsyevd)("V", "U", &dsy_n, N_init.data(), &dsy_lda, eigvals.data(),
                                 work.data(), &lwork, iwork.data(), &liwork, &dsy_info FCONE FCONE);
            }
            if (dsy_info == 0 && eigvals[nct - 1] > 0.0) {
                // Min-norm pseudo-inverse: λ0 = Σ_{σ_i > tol} (v_i^T b_init / σ_i) v_i.
                // tol = kEigRankRtol·σ_max separates the true spectrum from the
                // rank-deficiency null space (machine-noise eigenvalues ~1e-13·σ_max).
                // 1e-10 is a conservative double-precision rank cutoff (well above FP
                // noise, well below any genuine eigenvalue of a scaled A·A^T).
                constexpr double kEigRankRtol = 1e-10;
                const double tol = kEigRankRtol * eigvals[nct - 1];
                std::vector<double> lam0(nct, 0.0);
                for (int i = 0; i < nct; i++) {
                    if (eigvals[i] <= tol) continue;              // null-space direction
                    const double* v = &N_init[static_cast<size_t>(i) * nct];
                    double vtb = 0.0;
                    for (int r = 0; r < nct; r++) vtb += v[r] * b_init[r];
                    const double coef = vtb / eigvals[i];
                    for (int r = 0; r < nct; r++) lam0[r] += coef * v[r];
                }
                // Backstop: reject a still-pathological λ0 (min-norm should not trip
                // this on consistent problems) — lambda stays zero, Armijo handles it.
                double max_lambda_init = 0.0;
                for (double lj : lam0) max_nan(max_lambda_init, std::abs(lj));
                if (max_lambda_init <= kLambdaInitRejectAbs) lambda = std::move(lam0);
            }
        }
        // if eigendecomposition fails or λ0 is ill-conditioned: lambda stays zero.
    }

    // Armijo scratch buffers (pre-allocated to avoid per-halving allocation)
    std::vector<double> w_trial(M, 0.0);        // trial weights for Armijo
    std::vector<double> sig_trial(M, 0.0);      // xc1s.2: trial sigmoids, reused on the accepted step
    std::vector<double> b_trial(nct, 0.0);      // trial residuals for Armijo
    std::vector<double> lambda_trial(nct, 0.0); // trial lambda for Armijo

    // xc1s.2: the logit link's per-cell z-accumulation
    // z_c = clamp(Σ_k λ[cat_offset[k] + g_per_cell[k][c]], ±700)  (±700 guards exp
    // overflow) was triplicated (iter-0 init, Armijo trial, post-step recompute).
    // Fold it into one closure parameterised on the active lambda vector.
    auto cell_z = [&](const std::vector<double>& lam, int c) -> double {
        double z = 0.0;
        for (int k = 0; k < K; k++) {
            int g = ct.g_per_cell[k][c];
            if (g >= 0 && g < st.cat_counts[k]) z += lam[cat_offset[k] + g];
        }
        return std::clamp(z, -700.0, 700.0);
    };

    // Cache for w[]+D_eff[]: L4 writes these after accepting a Newton step; L1 reads them
    // on iter>=1, skipping the redundant O(M*K) recompute. Invalidated only at iter==0.
    std::vector<double> w_cached(M, 0.0);
    std::vector<double> D_eff_cached(M, 0.0);
    bool wDeff_cache_valid = false;

    for (int iter = 0; iter < st.inner_max_iter; iter++) {
        res.base.iterations = iter + 1;

        // (1) Compute w[c] and D_eff[c] from lambda
        if (wDeff_cache_valid) {
            // Cache valid: L4 of prior iter already computed w[]+D_eff[] from the accepted
            // lambda (same vector). Copy instead of recomputing O(M*K) inner products.
            for (int c = 0; c < M; c++) {
                w[c]     = w_cached[c];
                D_eff[c] = D_eff_cached[c];
            }
        } else {
            // iter==0 path: compute w[]+D_eff[] from scratch and fill the cache.
            // CR-C9 (kxna.9): the old ">50% cells saturated (|z|>650) → NOCONV" early-exit
            // was REMOVED as provably dead + misplaced. It ran ONLY here (cache invalid at
            // iter 0), so it inspected the INITIAL z only. z = A^T·λ0 is the orthogonal
            // projection of z_target onto range(A^T) (λ0 = truncated-pinv(AA^T)·A·z_target),
            // so ‖z‖₂ ≤ ‖z_target‖₂, and each z_target component is clipped to
            // ≤ log((1−1e-4)/1e-4) ≈ 9.21. Firing needs |z|>650 on >M/2 cells, i.e.
            // ‖z‖₂² > (M/2)·650² ≈ 2.1e5·M, contradicting ‖z‖₂² ≤ M·9.21² ≈ 85·M — impossible
            // for ANY K, M (a rejected warm-start leaves λ=0, so z=0). The check never saw the
            // LATER iterates where λ grows and cells actually saturate; re-wiring it to run
            // every iteration would spuriously fail TRANSIENT Newton overshoot the next step
            // corrects (and the old exit returned BEFORE best_weights reconstruction, so it
            // would have returned empty weights had it fired). Genuine saturation is already
            // handled: kDeffFloor keeps D_eff>0 (no divide-by-zero as sig→0/1), and a solution
            // pinned at the bounds lands in the STALL/BUDGET constrained-optimum classification.
            for (int c = 0; c < M; c++) {
                double z     = cell_z(lambda, c);
                double sig   = 1.0 / (1.0 + std::exp(-z));
                double range = U_cell[c] - L_cell[c];
                w[c]          = L_cell[c] + range * sig;
                D_eff[c]      = std::max(kDeffFloor * range, range * sig * (1.0 - sig));
                w_cached[c]     = w[c];
                D_eff_cached[c] = D_eff[c];
            }
            wDeff_cache_valid = true;
            be.offer(w, 0);  // no Newton step yet
        }

        // (2) Residuals b[cat_offset[k]+j] = tau*n - sum_{c in bucket} w[c]
        std::fill(b.begin(), b.end(), 0.0);
        for (int k = 0; k < K; k++) {
            for (int j = 0; j < st.cat_counts[k]; j++) {
                double target = st.targets[k][j] * static_cast<double>(st.n);
                double S_kj = 0.0;
                for (int c : cells_per_cat[k][j]) S_kj += w[c];
                b[cat_offset[k] + j] = target - S_kj;
            }
        }

        // Capture ||b_current||² before cholesky_solve overwrites b with delta_lambda
        double resid_sq_0 = 0.0;
        double max_b_mag  = 0.0;
        for (double bj : b) { resid_sq_0 += bj * bj; max_nan(max_b_mag, std::abs(bj)); }

        // (3) Build N = A*diag(D_eff)*A^T and solve N*delta_lambda = b
        std::fill(N.begin(), N.end(), 0.0);
        if (compute_normal_equations(ct, D_eff.data(), N.data(),
                                      cat_offset.data(), K,
                                      static_cast<size_t>(nct)) != RK_OK) {
            failed = "normal equations";
            break;
        }
        // Adaptive eps: bound null-space amplification from rank-deficient AA^T*D
        // (overlapping margins can make N nearly singular even with D_eff > 0).
        // Choosing eps = max_b / kMaxDeltaZ ensures null-space components of delta_lambda
        // remain O(kMaxDeltaZ), keeping alpha_max bounded away from zero.
        double eps_ldlt = std::max(1e-10, max_b_mag / kMaxDeltaZ);
        if (cholesky_factor_inplace(N.data(), static_cast<size_t>(nct), eps_ldlt) != RK_OK) {
            failed = "Cholesky factorization";
            break;
        }
        cholesky_solve(N.data(), static_cast<size_t>(nct), b.data());  // b = delta_lambda

        // (4) Armijo line search with step-norm guard
        // Norm guard: cap alpha so no cell z-coord shifts more than kMaxDeltaZ
        // (b = delta_lambda after cholesky_solve)
        double max_delta_z = 0.0;
        for (int c = 0; c < M; c++) {
            // Cell logit coordinate is the SIGNED margin sum z_c = Σ_k λ[k,g]
            // (matches the z-accumulation at the Armijo recompute below), so the
            // per-step shift is Δz_c = Σ_k Δλ[k,g]. Accumulate signed, |·| once:
            // an abs-per-margin sum over-estimates |Δz_c| (triangle inequality)
            // and throttles alpha smaller than necessary on every K>=2 cell.
            double dz = 0.0;
            for (int k = 0; k < K; k++) {
                int g = ct.g_per_cell[k][c];
                if (g >= 0 && g < st.cat_counts[k]) dz += b[cat_offset[k] + g];
            }
            max_delta_z = std::max(max_delta_z, std::fabs(dz));
        }
        double alpha = (max_delta_z > 0.0) ? std::min(1.0, kMaxDeltaZ / max_delta_z) : 1.0;

        // CR-C8 (kxna.8): remember the best TESTED trial so that if Armijo exhausts
        // all kMaxHalvings we accept the argmin-residual tested step, not the 11th
        // never-evaluated (further-halved) alpha the loop would otherwise leave.
        bool armijo_improved = false;
        double best_trial_alpha = alpha;
        double best_trial_resid_sq = std::numeric_limits<double>::infinity();
        for (int halv = 0; halv < kMaxHalvings; halv++) {
            for (int j = 0; j < nct; j++) lambda_trial[j] = lambda[j] + alpha * b[j];
            // Recompute w_trial (+ retain sig_trial) from lambda_trial (logit link).
            for (int c = 0; c < M; c++) {
                double z = cell_z(lambda_trial, c);
                double sig = 1.0 / (1.0 + std::exp(-z));
                double range = U_cell[c] - L_cell[c];
                sig_trial[c] = sig;
                w_trial[c] = L_cell[c] + range * sig;
            }
            // Compute b_trial residuals from w_trial
            std::fill(b_trial.begin(), b_trial.end(), 0.0);
            for (int k = 0; k < K; k++)
                for (int j = 0; j < st.cat_counts[k]; j++) {
                    double target = st.targets[k][j] * static_cast<double>(st.n);
                    double S_kj = 0.0;
                    for (int c : cells_per_cat[k][j]) S_kj += w_trial[c];
                    b_trial[cat_offset[k] + j] = target - S_kj;
                }
            double resid_sq_trial = 0.0;
            for (double bj : b_trial) resid_sq_trial += bj * bj;
            if (resid_sq_trial < best_trial_resid_sq) {
                best_trial_resid_sq = resid_sq_trial;
                best_trial_alpha = alpha;
            }
            if (resid_sq_trial < resid_sq_0 * (1.0 - kArmijoC * alpha)) {
                armijo_improved = true;
                break;
            }
            alpha *= kArmijoHalving;
        }
        if (!armijo_improved) {
            // Armijo exhausted: apply the best TESTED trial, not the further-halved
            // (never-evaluated) alpha the loop's final halving would leave.
            alpha = best_trial_alpha;
            if (st.verbose >= 1)
                Rprintf("[logit] Newton step: Armijo exhausted, accepting best tested alpha=%.2e\n",
                        alpha);
        }
        // Apply the accepted step and refresh w+D_eff (+ cache) for the convergence
        // check and next iter's L1.
        if (armijo_improved) {
            // xc1s.2: adopt the accepted Armijo trial wholesale. lambda_trial is
            // lambda + alpha*b at the accepted alpha, and w_trial/sig_trial are its
            // logit weights — all computed together, so this is the self-consistent
            // post-step state. Reusing it skips a redundant O(M*K) z-accumulation +
            // O(M) exp per accepted step. Adopting lambda_trial (rather than a
            // separate `lambda += alpha*b`) keeps lambda, w and D_eff mutually
            // consistent; it equals the += form up to FP rounding of the SAME
            // quantity lambda+alpha*b — mathematically equivalent, not a regression.
            std::copy(lambda_trial.begin(), lambda_trial.end(), lambda.begin());
            for (int c = 0; c < M; c++) {
                double range = U_cell[c] - L_cell[c];
                double sig   = sig_trial[c];
                w[c]          = w_trial[c];
                D_eff[c]      = std::max(kDeffFloor * range, range * sig * (1.0 - sig));
                w_cached[c]     = w[c];
                D_eff_cached[c] = D_eff[c];
            }
        } else {
            // Armijo exhausted: alpha (best_trial_alpha) differs from the last
            // trial's alpha, so lambda_trial/w_trial/sig_trial are stale — apply
            // the step and recompute w+D_eff from the updated lambda.
            for (int j = 0; j < nct; j++) lambda[j] += alpha * b[j];
            for (int c = 0; c < M; c++) {
                double z     = cell_z(lambda, c);
                double sig   = 1.0 / (1.0 + std::exp(-z));
                double range = U_cell[c] - L_cell[c];
                w[c]          = L_cell[c] + range * sig;
                D_eff[c]      = std::max(kDeffFloor * range, range * sig * (1.0 - sig));
                w_cached[c]     = w[c];
                D_eff_cached[c] = D_eff[c];
            }
        }
        wDeff_cache_valid = true;
        be.offer(w, iter + 1);

        // (5) Stop on success (the test below the loop), or on a flat step (no tested length lowers
        // the squared residual by 1e-6 of it) together with the proof that the targets are out of
        // reach. A flat step alone is no reason: a reachable problem can stay flat for hundreds of
        // steps. The proof alone is none either: the fit still improves. b_trial is the residual
        // of the last tested trial; the proof takes any vector.
        if (be.best.best_metric < tol) break;
        if (!(best_trial_resid_sq < resid_sq_0 * (1.0 - 1e-6)) &&
            proven_out_of_reach(st, ct, cat_offset, b_trial, L_cell, U_cell)) break;
    }

    if (be.best.best_metric < tol) {
        res.base.status           = RK_OK;
        res.base.convergence_rule = static_cast<int>(CalibRule::THRESHOLD);
        res.base.convergence_tol  = tol;
        res.base.convergence_iter = res.base.iterations;
    } else if (failed) {
        std::snprintf(res.message, sizeof(res.message), "%s, %s at step %d", kLogitFailTag, failed,
                      res.base.iterations);
    } else {
        res.base.status = unmet_status(res.base.iterations, st);
        std::snprintf(res.message, sizeof(res.message),
            "logit: stopped after %d Newton steps, tolerance not met", res.base.iterations);
    }

    // return_best overwrites the design weights; l1_weight_change below needs them.
    const std::vector<double> d(st.weights, st.weights + st.n);
    const double returned = lbw::return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped);

    std::vector<double> w_ret(M, 0.0);  // cell masses of the returned weights
    for (int i = 0; i < st.n; i++) w_ret[ct.cell_of[i]] += st.weights[i];

    // eb79.20: convergence_solver_objective = Σ_c D_L(w_ret[c]), the midpoint-referenced
    // Fermi-Dirac logit distance the solver minimizes, evaluated on the RETURNED cell
    // masses. Its gradient log((w−L)/(U−w)) = z matches the forward map w = L + range·σ(z)
    // (main loop above), so the reference is the MIDPOINT (σ(0)=½ ⇒ w=(L+U)/2), NOT X_init —
    // the sigmoid carries no z_target offset (lambda_0=z_target is a warm start only). Closed
    // form: D_L(w) = range·[p·log p + (1−p)·log(1−p) + log2],  p = (w−L)/range ∈ [0,1]
    // = range·(log2 − H(p)) ∈ [0, range·log2]; convex, 0 at the midpoint. Derivation
    // independently verified (agy).
    double solver_obj = 0.0;
    for (int c = 0; c < M; c++) {
        double range = U_cell[c] - L_cell[c];
        if (range < 1e-12) continue;                  // degenerate L==U cell: contributes 0
        double p = std::clamp((w_ret[c] - L_cell[c]) / range, 0.0, 1.0);
        double t = std::log(2.0);                     // log2 − H(½) = 0 at the midpoint
        if (p > 1e-300)         t += p * std::log(p);           // x·log x → 0 as x → 0
        if (1.0 - p > 1e-300)   t += (1.0 - p) * std::log(1.0 - p);
        solver_obj += range * t;
    }
    res.base.convergence_solver_objective = solver_obj;

    // eb79.20: l1_weight_change = Σ_i|Δw|/n (leafblower.h:133), obs-level calibrated −
    // input design weight. Both vectors are length st.n (obs-level) regardless of
    // bounds_mode, so the n denominator is st.n unambiguously.
    double l1_wc = 0.0;
    for (int i = 0; i < st.n; i++)
        l1_wc += std::fabs(st.weights[i] - d[i]);
    res.base.l1_weight_change = l1_wc / static_cast<double>(st.n);

    regate_on_selected_metric(res.base, st, returned, res.base.iterations);
    return res;
}

} // namespace lbw
