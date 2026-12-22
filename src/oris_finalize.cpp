// Cold post-loop finalization for ORIS, split out of oris.cpp (uu8r.2).
// Called once per oris_solve() after the homotopy level loop exits: obs
// expansion, bounds enforcement, ALM projection, the one status classification,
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
/// the KL. be: a copy, its box is changed. Ends at the tolerance, at a tangent bound of kGap KL, or
/// after max_steps trials.
/// A cell of a zero-target category that lies at its minimum stays there, as in the sweeps. The bound
/// covers the weights that do the same. An exact solution has no weight there, so out_of_reach is a
/// complete proof that the targets cannot be met; a lower KL with weight there can exist.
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
    for (int k = 0; k < st.K; k++) {
        any_na |= ct.has_na[k] != 0;
        for (int c = 0; c < M; c++) {
            const int j = ct.g_per_cell[k][c];
            if (j >= 0 && !(st.targets[k][j] * ct.W_input > 0.0) && r.X[c] <= be.L[c]) be.U[c] = be.L[c];
        }
    }
    std::vector<int> off;
    const int nc = build_cat_offset(st.K, st.cat_counts, off);
    std::vector<double> dl(nc), s(M), y(M), S, s0, x0;
    const auto gap = [&](bool level) {
        margin_kl_slope(st, ct, off.data(), S.data(), n, level, dl.data(), s.data());
        for (int c = 0; c < M; c++) y[c] = r.X[c] > be.L[c] && r.X[c] < be.U[c] ? r.X[c] : 0.0;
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
        for (int c = 0; c < M; c++) y[c] = -eta * s[c];
        bulk_exp_clipped(y.data(), y.data(), M, 600.0);
        // The floor lets a cell at 0 come back before the projection.
        for (int c = 0; c < M; c++) y[c] *= be.D[c] > 0.0 ? std::max({r.X[c], 1e-20 * be.D[c], DBL_MIN}) : 0.0;
        moved = be.score(y) && be.W > 0.0 && be.cm.marginal_kl < r.kl;
        eta *= moved ? kGrow : kShrink;
        if (moved) { x0 = r.X; r.X = be.exit_cells(); r.kl = be.cm.marginal_kl; }
    }
    return r;
}

void oris_finalize(
    CalibState&                               st,
    ORISResult&                               res,
    const CellTable&                          ct,
    bool                                      alm_active,
    double                                    capacity_mu_adaptive,
    const std::vector<double>&                lambda_cell,
    BestExit&                                 be,
    bool                                      absolute_tol_fired,
    bool                                      log_overflow,
    double                                    sor_min_omega,
    int                                       sor_n_damped,
    double                                    sor_omega_mean,
    int                                       sor_any_latched,
    int                                       sor_n_pinned_fb,
    int                                       sor_n_warmup_fb,
    int                                       sor_n_conv_fb,
    int                                       sor_n_resid_grew,
    int                                       sor_n_monotone_cd,
    const std::vector<std::pair<int,double>>& probe_samples
) {
    constexpr double kInfeasStallRatio = 10.0;

    // ════════════════════ Post-loop: exit (ALM projection + obs expansion + bounds) ════════════════════
    // GH #1 T4b: the best candidate of the selected metric is the result, not the final
    // iterate. be holds its exit INPUT (cell masses X). The oris_soft projection runs on it
    // first; return_best then scales, bounds and expands it.
    std::vector<double>& X = be.best.best_weights;
    if (alm_active) {
        std::vector<int> idx(ct.M_cell);
        oris_alm_project(X, idx, be.L, be.U, st.n);
    }
    // The metric is that of the RETURNED weights; the classification below reads it.
    const double selected_ret =
        lbw::return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped);

    // ALM: on a mass-saturated (infeasible) problem the exit projection leaves X
    // at its bounds and sum X != n; alm_sum_drift = |sum X - n| keeps that signal.
    if (alm_active) {
        double final_total = 0.0;
        for (int c = 0; c < ct.M_cell; c++) final_total += X[c];
        res.alm_sum_drift = std::abs(final_total - static_cast<double>(st.n));
        if (res.alm_sum_drift > 1e-6 * st.n && st.verbose >= 1) {
            char msg[256];
            std::snprintf(msg, sizeof(msg), "[oris_soft] final projection sum drift = %.2e", res.alm_sum_drift);
            st.log(msg);
        }

        // Populate ALM diagnostics.
        res.alm_capacity_mu_final = capacity_mu_adaptive;
        double max_dual = 0.0;
        for (int c = 0; c < ct.M_cell; c++)
            max_nan(max_dual, std::abs(lambda_cell[c]));
        res.alm_max_dual_norm = max_dual;
        // alm_n_growth_events populated incrementally above.
    }

    // populate convergence diagnostics at solver exit.
    res.base.convergence_rule               = static_cast<int>(st.convergence_cfg.rule);
    res.base.convergence_tol = (absolute_tol_fired || !(st.convergence_cfg.pct_tol > 0.0))
        ? st.convergence_cfg.absolute_tol : st.convergence_cfg.pct_tol;
    res.base.convergence_minimized_metric   = static_cast<int>(st.convergence_cfg.metric);

    // GH #1 T4b: the ONE status classification of oris and oris_soft; the first match wins.
    // INFEAS (the loop) > 1 overflow > 0 met > 4 budget spent > 6 stopped early. "Met" needs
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
        if (res.base.status != RK_ERR_INFEAS)
            res.base.status = log_overflow ? RK_ERR_NOCONV
                            : met          ? RK_OK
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
            (res.base.status == RK_ERR_NOCONV) ? "log-factor overflow" :
            (res.base.status == RK_ERR_INFEAS) ? "infeasible" :
            (res.base.status == RK_ERR_BUDGET) ? "budget spent" : "best reached";
        char msg[256];
        std::snprintf(msg, sizeof(msg),
                      "ORIS %s in %d iters, errRp=%.3e",
                      status_label, res.base.iterations, res.base.max_error);
        st.log(msg);
    }

    // store SOR diagnostics in result.
    res.sor_min_omega    = sor_min_omega;
    res.sor_n_damped     = sor_n_damped;
    res.sor_omega_mean   = sor_omega_mean;
    res.sor_any_latched  = sor_any_latched;
    res.sor_n_pinned_fb  = sor_n_pinned_fb;
    res.sor_n_warmup_fb  = sor_n_warmup_fb;
    res.sor_n_conv_fb    = sor_n_conv_fb;
    res.sor_n_resid_grew = sor_n_resid_grew;
    res.sor_n_monotone_cd = sor_n_monotone_cd;

    write_trajectory_csv(probe_samples);
}

}  // namespace lbw
