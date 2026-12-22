#include "lbw_config.h"
#include "greenkhorn.hpp"
#include "calib_dispatch.hpp"
#include "calib_validate.hpp"
#include "cell_table.hpp"
#include "sraa.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <limits>
#include <numeric>

namespace lbw {

GreenkornResult greenkhorn_solve(CalibState& st) {
    GreenkornResult res;
    res.base.status = RK_ERR_NOCONV;

    CellTable ct;
    std::vector<double> X_init;
    double hi_eff;
    std::vector<double> L_cell, U_cell;
    std::vector<int> cat_offset;
    int n_cats_total;
    if (lbw::solver_setup_ct(st, ct, X_init, hi_eff, L_cell, U_cell,
                              cat_offset, n_cats_total, res) != RK_OK)
        return res;

    const int M = ct.M_cell;
    const int K = st.K;
    int max_cats = lbw::max_cats_count(K, st.cat_counts);

    // Build cells_per_cat[k][j] = list of cell indices in bucket (k,j)
    auto cells_per_cat = lbw::build_cells_per_cat(ct, K, st.cat_counts);

    // Working copy; clamp to capacity bounds (X_init kept for obs-expansion reference)
    std::vector<double> X(X_init);
    for (int c = 0; c < M; c++)
        X[c] = std::clamp(X[c], L_cell[c], U_cell[c]);

    // Total mass W (maintained incrementally)
    double W = 0.0;
    for (int c = 0; c < M; c++) W += X[c];

    // Bucket sums S_flat[k * S_stride + j]
    const int S_stride = max_cats;
    std::vector<double> S_flat(K * S_stride, 0.0);
    for (int k = 0; k < K; k++)
        for (int j = 0; j < st.cat_counts[k]; j++)
            for (int c : cells_per_cat[k][j]) S_flat[k*S_stride+j] += X[c];

    // Per-margin residuals
    std::vector<double> errRp(K, 0.0);
    auto compute_errRp_k = [&](int k) -> double {
        double e = 0.0;
        for (int j = 0; j < st.cat_counts[k]; j++) {
            double ach = (W > 0.0) ? S_flat[k*S_stride+j] / W : 0.0;
            max_nan(e, std::abs(ach - st.targets[k][j]));
        }
        return e;
    };
    for (int k = 0; k < K; k++) errRp[k] = compute_errRp_k(k);
    auto max_errRp = [&]() -> double {
        double m = 0.0;
        for (double e : errRp) max_nan(m, e);
        return m;
    };

    // GH1-F23: `be` holds the result, on the selected metric. The candidates are the steps 1 to
    // 10 and every 10th step; with accelerate, every evaluation. shortcut: a better step between
    // two multiples of 10 is not seen; scoring each step costs about 20% more run time.
    // `sraa_best` is the oscillation monitor of the loop, on the cheap errRp scale (max marginal
    // residual), updated every iteration and seeded with the first iterate, so that the SRAA
    // revert always has a fallback.
    BestExit be(st, ct, X_init);
    BestIterTracker sraa_best;
    sraa_best.update(max_errRp(), std::numeric_limits<double>::infinity(), 0, X);

    // Convergence state
    std::vector<double> bucket_scratch(max_cats, 0.0);
    double prev_metric = std::numeric_limits<double>::infinity();
    const CalibConvergenceCfg& cfg = st.convergence_cfg;
    constexpr int    kErrCheckInterval   = 10;
    constexpr double kEmptyBucketThreshold = 1e-15;

    // Single Greenkhorn step on margin k_step
    // Updates X, W, S_flat, errRp
    auto greenkhorn_step = [&](int k_step) {
        if (W <= 0.0) return;
        for (int j = 0; j < st.cat_counts[k_step]; j++) {
            double S_kj = S_flat[k_step * S_stride + j];
            if (S_kj < kEmptyBucketThreshold * W) continue;
            const double f_base = st.targets[k_step][j] * W / S_kj;
            const double f = f_base;
            for (int c : cells_per_cat[k_step][j]) {
                double X_old = X[c];
                double X_new = std::clamp(X[c] * f, L_cell[c], U_cell[c]);
                double delta = X_new - X_old;
                X[c] = X_new;
                W += delta;
                if (std::abs(delta) < 1e-300) continue;
                for (int k2 = 0; k2 < K; k2++) {
                    if (k2 == k_step) continue;
                    int g2 = ct.g_per_cell[k2][c];
                    if (g2 >= 0 && g2 < st.cat_counts[k2])
                        S_flat[k2 * S_stride + g2] += delta;
                }
            }
            S_flat[k_step * S_stride + j] = 0.0;
            for (int c : cells_per_cat[k_step][j]) S_flat[k_step*S_stride+j] += X[c];
        }
        for (int k = 0; k < K; k++) errRp[k] = compute_errRp_k(k);
    };

    // SRAA-m state (replaces SQUAREM)
    lbw::SRAAState grk_sraa;
    std::vector<double> Sv_sraa;
    if (st.accelerate && K > 0) {
        grk_sraa.init(M, lbw::kSRAAm);
        Sv_sraa.assign((size_t)K * S_stride, 0.0);
    }
    int n_evals = 0;
    auto f_eval_sraa = [&](std::vector<double>& Xv) -> double {
        // Xv must be grk_sraa.F_cur or grk_sraa.scratch — NEVER the outer X
        double Wv = 0.0;
        std::fill(Sv_sraa.begin(), Sv_sraa.end(), 0.0);
        for (int c = 0; c < M; c++) {
            Wv += Xv[c];
            for (int k = 0; k < K; k++) {
                int g = ct.g_per_cell[k][c];
                if (g >= 0 && g < st.cat_counts[k])
                    Sv_sraa[k * S_stride + g] += Xv[c];
            }
        }
        std::swap(X, Xv); std::swap(S_flat, Sv_sraa); std::swap(W, Wv);
        // K greenkhorn steps: each picks the current argmax-violation margin.
        // F(X) is deterministic (same X → same errRp → same argmax sequence),
        // so the fixed-point map is stationary and SRAA is valid.
        for (int ki = 0; ki < K; ki++) {
            int k_star = (int)(std::max_element(errRp.begin(), errRp.end()) - errRp.begin());
            greenkhorn_step(k_star);
        }
        be.offer(X, ++n_evals);
        std::swap(X, Xv); std::swap(S_flat, Sv_sraa); std::swap(W, Wv);
        // Wv now holds W_after_K_steps. If zero (all cells at lower bound = 0),
        // the AA input was degenerate; return +inf so the NaN guard in sraa_step rejects it.
        if (Wv <= 0.0) return std::numeric_limits<double>::infinity();
        return max_errRp();
    };

    // Main loop
    int outer_stall_count = 0;
    int grk_f_evals = 0;  // CR-C19: SRAA budget/reporting in f_evals (raking-SRAA parity)
    for (int iter = 0; iter < st.inner_max_iter; iter++) {
        // W<=0 guard
        if (W <= 0.0) {
            res.base.status = RK_ERR_INFEAS;
            std::snprintf(res.message, sizeof(res.message),
                "greenkhorn: total mass W<=0 (all cells at zero bound)");
            break;
        }

        if (st.accelerate && K > 0) {
            grk_sraa.F_cur = X;  // seed F_cur with current X before each sraa_step call
            auto r = lbw::sraa_step(f_eval_sraa, X, L_cell, U_cell, grk_sraa,
                                    st.inner_max_iter - grk_f_evals);
            // Rebuild W and S_flat from the accepted X (f_eval_sraa swaps back on exit)
            W = 0.0;
            std::fill(S_flat.begin(), S_flat.end(), 0.0);
            for (int c = 0; c < M; c++) {
                W += X[c];
                for (int k = 0; k < K; k++) {
                    int g = ct.g_per_cell[k][c];
                    if (g >= 0 && g < st.cat_counts[k])
                        S_flat[k * S_stride + g] += X[c];
                }
            }
            for (int k = 0; k < K; k++) errRp[k] = compute_errRp_k(k);
            // CR-C19 (kxna.19): align the SRAA budget + reporting to raking-SRAA
            // (raking.cpp:374) — spend inner_max_iter as FUNCTION EVALUATIONS, not outer
            // sweeps, and report f_evals (was K*f_evals, a ~2K x inflated unit). Each
            // greenkhorn f_eval is one full K-margin sweep = one raking f_eval, so f_evals
            // is the common cross-method budget unit. The f_eval-budget break at the loop
            // tail exits when the budget is spent.
            grk_f_evals += r.f_evals;              // B6: f_evals=1 (plain) or 2 (AA attempted)
            res.base.iterations = grk_f_evals;
        } else {
            // Pure Greenkhorn: single margin per step
            int k_star = (int)(std::max_element(errRp.begin(), errRp.end()) - errRp.begin());
            greenkhorn_step(k_star);
            res.base.iterations = iter + 1;
            if (iter < kErrCheckInterval || (iter + 1) % kErrCheckInterval == 0) be.offer(X, iter + 1);
        }

        // CXX.2: per-iteration errRp oscillation monitor (sraa_best) → SRAA
        // outer-stall revert.
        double curr_max = max_errRp();
        if (curr_max < sraa_best.best_metric) {
            sraa_best.update(curr_max, std::numeric_limits<double>::infinity(),
                             res.base.iterations, X);
        } else if (st.accelerate && K > 0 &&
                   curr_max > sraa_best.best_metric * (1.0 + lbw::kSRAAOuterSlack)) {
            if (++outer_stall_count >= lbw::kSRAAOuterStallWindow) {
                X = sraa_best.best_weights;   // revert to errRp-best (oscillation monitor)
                grk_sraa.clear();             // restart AA history
                outer_stall_count = 0;
                // Rebuild W, S_flat, errRp from reverted X
                W = 0.0; std::fill(S_flat.begin(), S_flat.end(), 0.0);
                for (int c = 0; c < M; c++) {
                    W += X[c];
                    for (int k = 0; k < K; k++) {
                        int g = ct.g_per_cell[k][c];
                        if (g >= 0 && g < st.cat_counts[k])
                            S_flat[k * S_stride + g] += X[c];
                    }
                }
                for (int k = 0; k < K; k++) errRp[k] = compute_errRp_k(k);
                // After revert to sraa_best, errRp matches sraa_best.best_metric — no update needed.
            }
        } else { outer_stall_count = 0; }

        // Convergence check every kErrCheckInterval iters and at the spent budget
        if ((iter + 1) % kErrCheckInterval == 0 || res.base.iterations >= st.inner_max_iter) {
            // CR-C4 (kxna.4): rebuild W from scratch instead of trusting the running
            // W += delta accumulated since iter 0. compute_cell_metrics divides by W;
            // FP drift in the incremental sum would corrupt every derived metric (and
            // the convergence decision). The block already pays O(M) here, the SRAA path
            // rebuilds identically, and re-anchoring W also bounds forward drift.
            W = 0.0;
            for (int c = 0; c < M; c++) W += X[c];
            lbw::CellMetrics m = lbw::compute_cell_metrics(st, ct, X, W, bucket_scratch);
            if (lbw::check_convergence(st, m, prev_metric)) {
                lbw::mark_converged(res, cfg, res.base.iterations, st.tol_abs);
                break;
            }
        }

        // CR-C19: SRAA budget is denominated in f_evals — stop when spent (parity with
        // raking-SRAA). Pure path keeps the outer-iter bound (single greedy margin/step).
        if (st.accelerate && K > 0 && grk_f_evals >= st.inner_max_iter) break;
    }

    const double selected_ret =
        lbw::return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped);
    // GH1-F14: the loop ends without a status only when the step counter is spent.
    if (res.base.status == RK_ERR_NOCONV && res.base.iterations >= st.inner_max_iter) {
        res.base.status = RK_ERR_BUDGET;
        std::snprintf(res.message, sizeof(res.message),
            "greenkhorn: budget exhausted after %d steps; best err=%.4e",
            res.base.iterations, res.base.best_error);
    }
    // Status 0 only when the selected metric on the returned weights meets its tolerance.
    lbw::regate_on_selected_metric(res.base, st, selected_ret, res.base.iterations);

    return res;
}

} // namespace lbw
