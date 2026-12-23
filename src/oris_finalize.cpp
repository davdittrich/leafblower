// Cold post-loop finalization for ORIS, split out of oris.cpp (uu8r.2).
// Called once per oris_solve() after the sweep loop exits: obs
// expansion, bounds enforcement, the one status classification,
// and final diagnostics. Not on the hot path.

#include "oris_internal.hpp"
#include "leafblower.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

namespace lbw {

/// Lowers the margin KL inside the exit box, from the cell masses X0, by entropic mirror descent:
/// X <- the exit projection of X exp(-eta s), s = margin_kl_slope. A step is kept only when it lowers
/// the KL. be: a copy, for its scores. Ends at the tolerance, at a tangent bound of kGap KL, or
/// after max_steps trials.
/// The bound covers every weight in the box, also in the cells of a zero-target category, which the
/// sweeps hold at their minimum.
KlRefined kl_refine(const CalibState& st, BestExit be, const std::vector<double>& X0, int max_steps) {
    constexpr double kGap = 1e-3, kGrow = 1.5, kShrink = 0.3, kEtaMin = 1e-12;
    const CellTable& ct = be.ct;
    const int M = ct.M_cell;
    const double n = st.n;
    const double tol = std::max(convergence_abs_tol(st.convergence_cfg, st.tol_abs),
                                kl_rounding_level(CalibMetric::MARGINAL_KL, st.n, st.K));
    KlRefined r;
    be.score(X0);
    r.X  = be.exit_cells();
    r.kl = be.cm.marginal_kl;
    bool any_na = false;
    for (int k = 0; k < st.K; k++) any_na |= ct.has_na[k] != 0;
    std::vector<int> off;
    const int nc = build_cat_offset(st.K, st.cat_counts, off);
    std::vector<double> dl(nc), s(M), y(M), step(M), S, s0, x0;
    double mean = 0.0;  // of the slope over the free cells
    const auto gap = [&](bool level) {
        margin_kl_slope(st, ct, off.data(), S.data(), n, level, dl.data(), s.data());
        double F = 0.0, Fs = 0.0;
#pragma omp simd reduction(+:F, Fs)
        for (int c = 0; c < M; c++) {
            y[c] = r.X[c] > be.L[c] && r.X[c] < be.U[c] ? r.X[c] : 0.0;
            F += y[c];
            Fs += y[c] * s[c];
        }
        mean = F > 0.0 ? Fs / F : 0.0;
        return tangent_gap(M, s.data(), r.X.data(), y.data(), be.L.data(), be.U.data(), n);
    };
    // Missing rows: the KL is not convex, so its bound proves nothing. The convex form weighs KL_k by
    // D(y) / D <= n / D, so its lower bound must stay above the tolerance times the largest n / D.
    const auto na_proof = [&] {
        double worst = 1.0;
        for (int k = 0; k < st.K; k++)
            if (const double* Sk = S.data() + off[k]; ct.has_na[k])
                worst = std::max(worst, n / std::accumulate(Sk, Sk + st.cat_counts[k], 0.0));
        return r.kl - gap(true) >= tol * worst;  // D = 0: worst = Inf, no proof
    };
    double eta = 1.0;
    bool moved = true;
    while (std::isfinite(r.kl) && !(r.kl < tol)) {
        if (moved) {
            S = be.bucket;
            s0 = s;
            r.gap = gap(false);
            if (!x0.empty()) {  // Barzilai-Borwein: the curvature along the last move, in the entropy metric
                double num = 0.0, den = 0.0;
                for (int c = 0; c < M; c++) {
                    const double dx = r.X[c] - x0[c], m = r.X[c] + x0[c];
                    if (m > 0.0) num += 2.0 * dx * (dx / m);
                    den += dx * (s[c] - s0[c]);
                }
                if (num > 0.0 && den > 0.0) eta = num / den;
            }
            if (r.gap <= kGap * r.kl) {
                r.out_of_reach = (1.0 - kGap) * r.kl >= tol && (!any_na || na_proof());
                break;
            }
            if (!std::isfinite(r.gap)) break;
        }
        if (r.steps == max_steps || eta < kEtaMin) break;
        r.steps++;
        // Counted from the mean, the step keeps the free cells near their mass, so the multiplier that restores
        // the total is near 1. The search for it starts there; from far away it often fails, and the
        // fallback of kl_box_project_all is slow.
        for (int c = 0; c < M; c++) step[c] = -eta * (s[c] - mean);
        bulk_exp_clipped(step.data(), y.data(), M, 600.0);
        // The floor lets a cell at 0 come back. The KL does not show the growth of a cell below the rounding of
        // n, so with a smaller floor such a step would count as a failure.
        // The first trial fills an empty cell to its design mass, which saves the steps of the growth from there.
        double Y = 0.0;
#pragma omp simd reduction(+:Y)
        for (int c = 0; c < M; c++) {
            const double x = r.steps == 1 && r.X[c] == 0.0 ? be.D[c] : std::max(r.X[c], DBL_EPSILON * n);
            y[c] = be.D[c] > 0.0 ? y[c] * x : 0.0;
            Y += y[c];
        }
        moved = be.score(y, Y / n) && be.W > 0.0 && be.cm.marginal_kl < r.kl;
        eta *= moved ? kGrow : kShrink;
        if (moved) { x0 = r.X; r.X = be.exit_cells(); r.kl = be.cm.marginal_kl; }
    }
    return r;
}

void oris_finalize(
    CalibState&                               st,
    ORISResult&                               res,
    const CellTable&                          ct,
    BestExit&                                 be,
    bool                                      absolute_tol_fired,
    const std::vector<std::pair<int,double>>& probe_samples
) {
    constexpr double kInfeasStallRatio = 10.0;

    // ════════════════════ Post-loop: exit (obs expansion + bounds) ════════════════════
    // GH #1 T4b: the best candidate of the selected metric is the result, not the final
    // iterate. be holds its exit INPUT (cell masses X); return_best scales, bounds and
    // expands it.
    // The metric is that of the RETURNED weights; the classification below reads it.
    const double selected_ret =
        lbw::return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped);

    // populate convergence diagnostics at solver exit.
    res.base.convergence_rule               = static_cast<int>(st.convergence_cfg.rule);
    res.base.convergence_tol = (absolute_tol_fired || !(st.convergence_cfg.pct_tol > 0.0))
        ? st.convergence_cfg.absolute_tol : st.convergence_cfg.pct_tol;

    // GH #1 T4b: the ONE status classification of oris; the first match wins.
    // 0 met > 4 budget spent > 6 stopped early. "Met" needs
    // the selected metric of the returned weights under its tolerance AND the user's own
    // criterion: a history rule decides when it is the only criterion or "all" needs it.
    // RK_OK on entry means that the loop's rule fired.
    {
        const auto& cfg = st.convergence_cfg;
        const bool history_gate = cfg.rule != CalibRule::THRESHOLD && cfg.pct_tol > 0.0 &&
                                  (cfg.stop_when == CalibStopWhen::ALL || !(cfg.absolute_tol > 0.0));
        const bool met = std::isfinite(selected_ret) &&
                         selected_ret < convergence_abs_tol(cfg, st.tol_abs) &&
                         (!history_gate || res.base.status == RK_OK);
        const bool budget_spent = res.base.iterations >= st.inner_max_iter;
        res.base.status = met          ? RK_OK
                        : budget_spent ? RK_ERR_BUDGET
                                       : RK_ERR_BEST_REACHED;
        // convergence_iter is the sweep where the rule fired; without one, the winner's sweep.
        if (res.base.status != RK_OK)            res.base.convergence_iter = -1;
        else if (res.base.convergence_iter < 0)  res.base.convergence_iter = res.base.best_iter;
    }

    // PCT stall detection: pct_change < pct_tol (PCT converged) but max_error >> pct_tol
    // signals infeasible problem. Threshold 10x: well-posed problems have
    // errRp/pct_change ratio 1-5x; infeasible stalls show 100x+; 10x separates them.
    // Warning only. Placed AFTER the classification, whose status it reads.
    {
        const auto& cfg = st.convergence_cfg;
        if (res.base.status != RK_OK &&
            (cfg.metric == CalibMetric::MAX_ERR || cfg.metric == CalibMetric::MEAN_ERR) &&
            cfg.pct_tol > 0.0 &&
            res.base.max_error > kInfeasStallRatio * cfg.pct_tol &&
            st.log_fn != nullptr) {
            char msg[256];
            std::snprintf(msg, sizeof(msg),
                "PCT convergence stall: pct_change < %.3g but max_error=%.3g "
                "(%.0fx pct_tol). Possible contradictory or infeasible targets.",
                cfg.pct_tol, res.base.max_error,
                res.base.max_error / cfg.pct_tol);
            st.log_fn(msg, st.log_ctx);
        }
    }

    if (st.verbose >= 1) {
        const char* status_label =
            (res.base.status == RK_OK)         ? "converged" :
            (res.base.status == RK_ERR_BUDGET) ? "budget spent" : "best reached";
        char msg[256];
        std::snprintf(msg, sizeof(msg),
                      "ORIS %s in %d iters, errRp=%.3e",
                      status_label, res.base.iterations, res.base.max_error);
        st.log(msg);
    }

    write_trajectory_csv(probe_samples);
}

}  // namespace lbw
