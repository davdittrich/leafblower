// Cold post-loop finalization for ORIS, split out of oris.cpp (uu8r.2).
// Called once per oris_solve() after the homotopy level loop exits: obs
// expansion, bounds enforcement, ALM projection, the one status classification,
// and final diagnostics. Not on the hot path.

#include "oris_internal.hpp"
#include "leafblower.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

namespace lbw {

// GH #1 S2b: the ONE ORIS exit. Writes to w the weights for cell masses X: the
// oris_soft ALM projection (oris_alm_project, X in place), then finalize_weights_buf
// (scale to n, bounds_mode, one expansion) with d = st.weights (w may alias
// st.weights). Check scores are its cell sums (oris_exit_cells).
static void oris_exit(const CalibState& st, const CellTable& ct, std::vector<double>& X,
                      const std::vector<double>& X_init, const std::vector<double>& L_cell,
                      const std::vector<double>& U_cell, bool alm_active, double* w,
                      int& n_bounds_violated, int& n_bounds_clamped) {
    if (alm_active) {
        std::vector<int> idx(ct.M_cell);
        double g = 1.0;
        oris_alm_project(X, idx, L_cell, U_cell, st.n, g);
    }
    // Sanctioned order: scale to n → bounds dispatch; no rescale after it. Unit
    // mode: a cell with no room keeps its bounds (GH #1 N1). Cell mode: bound_cell_mass
    // keeps every cell mass within [L_c, U_c] (GH #1 T4a), which also catches the
    // rounding of the oris_soft projection above.
    finalize_weights_buf(X.data(), X_init.data(), st.weights, w, st, ct,
                         n_bounds_violated, n_bounds_clamped);
}

void oris_finalize(
    CalibState&                               st,
    ORISResult&                               res,
    const CellTable&                          ct,
    const std::vector<double>&                X_init,
    const std::vector<double>&                L_exit,
    const std::vector<double>&                U_exit,
    bool                                      alm_active,
    double                                    capacity_mu_adaptive,
    const std::vector<double>&                lambda_cell,
    BestIterTracker&                          best,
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
    // iterate. best holds its exit INPUT (cell masses X); oris_exit runs on it once. The start
    // is always a candidate, so there is always one.
    std::vector<double> X = std::move(best.best_weights);
    res.base.best_error = best.best_metric;
    res.base.best_iter  = best.best_iter;
    {
        std::vector<double> ratio(ct.M_cell), weight(ct.M_cell);
        res.base.convergence_solver_objective =
            compute_weight_kl(X, X_init, ct.M_cell, st.n, ratio.data(), weight.data());
    }
    oris_exit(st, ct, X, X_init, L_exit, U_exit, alm_active, st.weights,
              res.n_bounds_violated, res.n_bounds_clamped);
    res.base.best_weights.assign(st.weights, st.weights + st.n);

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
    res.base.convergence_metric             = static_cast<int>(st.convergence_cfg.metric);
    res.base.convergence_rule               = static_cast<int>(st.convergence_cfg.rule);
    res.base.convergence_tol = (absolute_tol_fired || !(st.convergence_cfg.pct_tol > 0.0))
        ? st.convergence_cfg.absolute_tol : st.convergence_cfg.pct_tol;
    res.base.convergence_minimized_metric   = static_cast<int>(st.convergence_cfg.metric);

    // GH #1 T1/S2c: report max_error, mean_error, kl, chi2 and grake_norm from the
    // RETURNED weights, once (bounds_mode-agnostic), and keep the selected metric on
    // them for the classification below. l1_weight is no function of the weights: report the
    // winner's own one-sweep change.
    if (st.convergence_cfg.metric == CalibMetric::L1_WEIGHT)
        res.base.l1_weight_change = best.best_metric;
    const double selected_ret = lbw::report_returned_metrics(st, ct, st.weights, res.base);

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
        else if (res.base.convergence_iter < 0)  res.base.convergence_iter = best.best_iter;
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
