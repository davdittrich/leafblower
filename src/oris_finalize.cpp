// Cold post-loop finalization for ORIS, split out of oris.cpp (uu8r.2).
// Called once per oris_solve() after the homotopy level loop exits: obs
// expansion, bounds enforcement, ALM projection, best-iterate fallback, and
// final diagnostics. Not on the hot path. Body is byte-identical to the former
// file-static definition in oris.cpp.

#include "oris_internal.hpp"
#include "leafblower.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

namespace lbw {

// GH #1 S2b: the ONE ORIS exit. Writes to w the weights for cell masses X: the
// oris_soft ALM projection (oris_alm_project, X in place), the obs expansion
// w_i = d_i * X_c / X_init_c with d = st.weights (w may alias st.weights), then
// finalize_weights_buf (normalize, then bounds_mode). Check scores are its cell
// sums (oris_exit_cells).
static void oris_exit(const CalibState& st, const CellTable& ct, std::vector<double>& X,
                      const std::vector<double>& X_init, const std::vector<double>& L_cell,
                      const std::vector<double>& U_cell, bool alm_active, double* w,
                      int& n_bounds_violated, int& n_bounds_clamped) {
    if (alm_active) {
        std::vector<int> idx(ct.M_cell);
        oris_alm_project(X, idx, L_cell, U_cell, st.n);
    }
    std::vector<double> mult(ct.M_cell);
    for (int c = 0; c < ct.M_cell; c++) {
        mult[c] = (X_init[c] > 0.0) ? X[c] / X_init[c] : 0.0;
    }
    for (int i = 0; i < st.n; i++) {
        w[i] = st.weights[i] * mult[ct.cell_of[i]];
    }
    // Sanctioned order: normalize (Σw=n) → bounds dispatch; no rescale after it. Unit
    // mode: a cell with no room keeps its bounds (GH #1 N1). Cell mode: bound_cell_mass
    // keeps every cell mass within [L_c, U_c] (GH #1 T4a), which also catches the
    // rounding of the oris_soft projection above.
    finalize_weights_buf(w, st.n, st, ct, n_bounds_violated, n_bounds_clamped);
}

void oris_finalize(
    CalibState&                               st,
    ORISResult&                               res,
    const CellTable&                          ct,
    std::vector<double>&                      X,
    const std::vector<double>&                X_init,
    const std::vector<double>&                L_cell,
    const std::vector<double>&                U_cell,
    bool                                      alm_active,
    double                                    capacity_mu_adaptive,
    const std::vector<double>&                lambda_cell,
    const BestIterTracker&                    best,
    bool                                      absolute_tol_fired,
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
    // GH #1 S2b: oris_exit runs once on the best input snapshot (the cell masses
    // X of the best check, whose score is this exit's metric) and once on the
    // final X. The best exit runs first: it reads the design weights that the
    // final exit overwrites. No best (exit before the first check): all zeros.
    res.base.best_error = best.best_metric;
    res.base.best_iter  = best.best_iter;
    res.base.best_weights.assign(st.n, 0.0);
    if (best.has_best()) {
        std::vector<double> X_best = best.best_weights;
        int best_nbv = 0, best_nbc = 0;
        oris_exit(st, ct, X_best, X_init, L_cell, U_cell, alm_active,
                  res.base.best_weights.data(), best_nbv, best_nbc);
    }
    oris_exit(st, ct, X, X_init, L_cell, U_cell, alm_active, st.weights,
              res.n_bounds_violated, res.n_bounds_clamped);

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
            max_dual = std::max(max_dual, std::abs(lambda_cell[c]));
        res.alm_max_dual_norm = max_dual;
        // alm_n_growth_events populated incrementally above.
    }

    // Classify RK_ERR_NOCONV → BUDGET or STALL.
    // RK_ERR_BUDGET (4): metric improved at some point → increase max_iterations.
    // RK_ERR_STALL  (5): metric never improved from initial → at constrained optimum.
    if (res.base.status == RK_ERR_NOCONV) {
        res.base.status = best.has_best() ? RK_ERR_BUDGET : RK_ERR_STALL;
        if (res.base.status == RK_ERR_STALL) {
            // ORIS has no accelerated path: its STALL is always the plain-BCD loss plateau.
            res.base.stall_kind = 2;  // 2=kl (plain-BCD)
        }
    }

    // populate convergence diagnostics at solver exit.
    res.base.convergence_metric             = static_cast<int>(st.convergence_cfg.metric);
    res.base.convergence_rule               = static_cast<int>(st.convergence_cfg.rule);
    res.base.convergence_tol = absolute_tol_fired
        ? st.convergence_cfg.absolute_tol : st.convergence_cfg.pct_tol;
    // za9r: convergence_iter is pinned at the firing site (terminal convergence
    // block). Do NOT clobber it with res.base.iterations
    // here; only reset to -1 when the solve did not converge.
    if (res.base.status != RK_OK) res.base.convergence_iter = -1;
    res.base.convergence_solver_objective   = best.best_objective;
    res.base.convergence_minimized_metric   = static_cast<int>(st.convergence_cfg.metric);

    // GH #1 T1/S2c: report max_error, mean_error, kl, chi2 and grake_norm from the
    // RETURNED weights, once (bounds_mode-agnostic), and keep the selected metric on
    // them for the status gate below. Before this, oris_soft reported the
    // pre-projection iterate (ALM clamp and rescale, unit water-fill).
    const double selected_ret = lbw::report_returned_metrics(st, ct, st.weights, res.base);

    // PCT stall detection: pct_change < pct_tol (PCT converged) but max_error >> pct_tol
    // signals infeasible problem. Threshold 10x: well-posed problems have
    // errRp/pct_change ratio 1-5x; infeasible stalls show 100x+; 10x separates them.
    // Warning only — status unchanged for backward compatibility. Placed AFTER the
    // returned-weights metrics above so it sees the honest constrained error.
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

    // kxna.20 (CR-C7c), GH #1 S2c: owner decision 2026-12-21: RK_OK only when the selected
    // metric on the RETURNED weights meets its tolerance, in either bounds_mode (a relative
    // stopping rule can set RK_OK while a cell stays off-target). Demoted to STALL until
    // GH1-T4b adds ORIS status 6.
    lbw::regate_on_selected_metric(res.base, st, selected_ret);

    if (st.verbose >= 1) {
        const char* status_label =
            (res.base.status == RK_OK) ? "converged" :
            (res.base.status == RK_ERR_NOCONV) ? "max_iter exhausted (NOCONV)" :
            (res.base.status == RK_ERR_INFEAS) ? "infeasible" : "error";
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
