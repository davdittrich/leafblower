#include "lbw_config.h"
#include "lbw_math.hpp"
#include "oris.hpp"
#include "calib_dispatch.hpp"
#include "cell_table.hpp"
#include "dual_sweep.hpp"
#include "leafblower.h"
#include "oris_internal.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <deque>
#include <limits>
#include <vector>

namespace lbw {

// ORIS: cyclic margin steps on the log factors, each on the masses within the caps, with one guarded
// over-relaxed step before a sweep. The steps and their proofs live in dual_sweep.hpp.
// The cold parts live in oris_finalize.cpp and oris_trajectory.cpp (oris_internal.hpp).

ORISResult oris_solve(CalibState& st) {
    constexpr int    kErrCheckInterval = 10;

    ORISResult res;
    res.base.status = RK_ERR_NOCONV;
    res.base.iterations = 0;
    res.base.max_error = 1.0;
    res.n_bounds_violated = 0;
    res.n_bounds_clamped  = 0;

    // Build cell table.
    CellTable ct;
    {
        int rc = build_cell_table(st.n, st.K, st.group_ids,
                                  st.cat_counts, st.weights, ct);
        if (rc != 0) {
            res.base.status = RK_ERR_BADARG;
            return res;
        }
    }

    // Cell-aggregate initial weights.
    std::vector<double> X_init(ct.M_cell, 0.0);
    for (int i = 0; i < st.n; i++) {
        X_init[ct.cell_of[i]] += st.weights[i];
    }

    // CR-D4 (j7x8.4): run the same capacity/negativity feasibility check the 6
    // full-setup solvers run (via solver_setup_ct). ORIS builds its own cell table,
    // so it did not previously call it — a negative start
    // weight or a structurally-infeasible bound set would reach log()/the sweep and
    // burn the full NOCONV budget instead of returning instant INFEAS/BADARG.
    // n_cats_total=0 skips the cat-count-limit gate (ORIS is the high-cardinality
    // fallback). tmp.message is copied to res.message (surfaced by dispatch_solver).
    {
        rk_result_t tmp = {};
        const int vrc = calib_validate_preentry(ct, st, &tmp, X_init.data(), /*n_cats_total=*/0);
        if (vrc != RK_OK) {
            res.base.status = tmp.status;
            std::snprintf(res.message, sizeof(res.message), "%s", tmp.message);
            return res;
        }
    }

    DualSweep s(st, ct, X_init);
    std::vector<double> X(ct.M_cell);

    if (st.verbose >= 1) {
        char msg[256];
        // Caller (c_api.cpp) sets st.oris_auto_selected=true when routing came
        // via AUTO; solver prepends [AUTO->ORIS] marker. Otherwise plain entry.
        const char* prefix = (st.oris_auto_selected ? "[AUTO->ORIS] " : "");
        std::snprintf(msg, sizeof(msg),
                      "%sORIS: n=%d K=%d M_cell=%d compression=%.1fx",
                      prefix, st.n, st.K, ct.M_cell,
                      (double)st.n / (double)std::max(ct.M_cell, 1));
        st.log(msg);
    }

    // Trajectory probe state (internal-only; driven by LBW_TRAJECTORY_AT env var).
    const std::vector<int> probe_targets = parse_trajectory_iters();
    std::deque<int> probe_queue(probe_targets.begin(), probe_targets.end());
    std::vector<std::pair<int,double>> probe_samples;

    // X_prev tracks X[c] at the last convergence check for l1_weight_change.
    // Initialized from X_init.
    std::vector<double> X_prev(ct.M_cell);
    for (int c = 0; c < ct.M_cell; c++) X_prev[c] = X_init[c];

    // improvement/plateau rule — track active metric across kErrCheckInterval checks.
    // Initialized to +∞ so first check never triggers convergence.
    double prev_metric_for_rule = std::numeric_limits<double>::infinity();

    const CalibMetric metric = st.convergence_cfg.metric;
    const bool l1_metric = (metric == CalibMetric::L1_WEIGHT);
    // GH #1 S2b, T4b: every sweep is a candidate, scored on the weights the exit would return
    // for the live X. In the start, zero-target cells sit at their lower bound, as in every sweep.
    std::vector<double> X_start = X_init;
    for (int c = 0; c < ct.M_cell; c++)
        if (s.hold[c]) X_start[c] = s.L[c];
    BestExit be(st, ct, X_init, &X_start);

    bool absolute_tol_fired = false;  // set when absolute_tol triggers convergence
    // GH1-F64: at `mark`, kl_refine starts from the best masses. That is the regular check where the best
    // margin KL b misses the tolerance and either fell by less than 0.1% since the last check or the stop
    // rule fired, or the sweep after which over_relax proved the targets out of reach. The choice of `mark`
    // does not read the budget.
    KlRefined ref;
    int mark = 0;
    double best_prev = std::numeric_limits<double>::infinity();
    const double tol_met = convergence_abs_tol(st.convergence_cfg, st.tol_abs);

    for (int iter = 1; iter <= st.inner_max_iter; iter++) {
        if (iter > 1 && over_relax(s) && l1_metric)
            for (int c = 0; c < ct.M_cell; c++)  // the change of the next sweep counts from its own start
                be.X_prev[c] = std::min(std::max(s.X[c], s.L[c]), s.U[c]);
        if (s.unreachable && metric == CalibMetric::MARGINAL_KL && !(be.best.best_metric < tol_met)) {
            if (mark == 0) {
                mark = iter - 1;
                ref  = kl_refine(st, be, be.best.best_weights, st.inner_max_iter - mark);
            }
            break;
        }
        s.lf_in = s.lf;
        res.base.iterations = iter;

        for (int k = 0; k < st.K; k++) margin_step(s, k);
        end_sweep(s, X);

        // GH #1 T4b: score every sweep, on the weights the exit returns for this X. A cadence that
        // depends on the budget would make the candidate set depend on it too. The check below reads
        // the same score.
        be.score(X);
        be.keep(X, iter);
        const CellMetrics& cm = be.cm;

        // Convergence check.
        if (iter == 1 || iter % kErrCheckInterval == 0 || iter == st.inner_max_iter) {
            const double errRp   = cm.errRp;
            if (be.W > 0.0) res.base.max_error = errRp;

            // l1_weight = Σ|ΔX| / W_input (normalized absolute shift in cell mass).
            double l1_weight = 0.0;
            for (int c = 0; c < ct.M_cell; c++)
                l1_weight += std::fabs(X[c] - X_prev[c]);
            if (ct.W_input > 0.0) l1_weight /= ct.W_input;

            // oris_finalize reports the other metrics from the returned weights.
            res.base.l1_weight_change = l1_weight;    // real Σ|ΔX|/W_input

            // Update X_prev AFTER computing l1_weight.
            for (int c = 0; c < ct.M_cell; c++) X_prev[c] = X[c];

            // Trajectory probe: capture at requested iterations (captured on the
            // nearest check-interval iter >= requested iter, since errRp is only
            // computed at kErrCheckInterval boundaries, iter==1, and last iter).
            if (!probe_queue.empty() && iter >= probe_queue.front()) {
                bool first_write = true;
                while (!probe_queue.empty() && iter >= probe_queue.front()) {
                    if (first_write) {
                        probe_samples.push_back({iter, errRp});
                        first_write = false;
                    }
                    probe_queue.pop_front();
                }
            }
            if (st.verbose >= 1) {
                char msg[256];
                std::snprintf(msg, sizeof(msg),
                              "ORIS iter %d: errRp=%.3e", iter, errRp);
                st.log(msg);
            }
            if (st.verbose >= 2) {
                // verbose=2: log10 max/min of f[k][j] per margin for ill-conditioning debug.
                char msg[256];
                for (int k = 0; k < st.K; k++) {
                    double lf_max = -std::numeric_limits<double>::infinity();
                    double lf_min =  std::numeric_limits<double>::infinity();
                    for (int j = 0; j < st.cat_counts[k]; j++) {
                        const double v = s.lf[s.off[k] + j];
                        if (v > lf_max) lf_max = v;
                        if (v < lf_min) lf_min = v;
                    }
                    // log10(exp(v)) = v / ln(10)
                    static constexpr double kLn10 = 2.302585092994046;  // std::log(10.0)
                    std::snprintf(msg, sizeof(msg),
                                  "  margin=%d: log10(f) range [%.2f, %.2f]",
                                  k + 1,
                                  lf_min / kLn10,
                                  lf_max / kLn10);
                    st.log(msg);
                }
            }

            // metric + rule dispatch.
            // Select the active metric value, apply the stopping rule, then combine
            // with the optional secondary absolute threshold via stop_when semantics.
            {
                const auto& cfg = st.convergence_cfg;

                // Step 1: active metric value of this check.
                const double curr_metric = l1_metric ? l1_weight : lbw::select_metric(metric, cm);
                // Step 2: apply stopping rule. apply_rule(prev&) updates prev_metric_for_rule
                // in-place (sets prev=curr). This is the ONLY update inside the loop body.
                const double kl_level = lbw::kl_rounding_level(metric, st.n, st.K);
                const bool converged_primary = lbw::apply_rule(
                    cfg.rule, curr_metric, prev_metric_for_rule, cfg.pct_tol, kl_level);

                // Step 3: secondary (or sole) absolute threshold on the active metric.
                // absolute_tol applies to curr_metric (the selected metric), not always errRp.
                bool converged_abs = (cfg.absolute_tol > 0.0) &&
                                     (curr_metric < std::max(cfg.absolute_tol, kl_level));

                bool converged = false;
                if (cfg.absolute_tol > 0.0) {
                    converged = (cfg.stop_when == lbw::CalibStopWhen::ALL)
                                ? (converged_primary && converged_abs)
                                : (converged_primary || converged_abs);
                } else {
                    converged = converged_primary;
                }
                if (converged && converged_abs) absolute_tol_fired = true;

                const double b = be.best.best_metric;
                if (metric == CalibMetric::MARGINAL_KL && mark == 0 &&
                    iter % kErrCheckInterval == 0 && !(b < tol_met) &&
                    (converged || b > (1.0 - 1e-3) * best_prev)) {
                    mark = iter;
                    ref  = kl_refine(st, be, be.best.best_weights, st.inner_max_iter - mark);
                    if (ref.out_of_reach) break;  // the targets cannot be met: the sweeps end, no rule fired
                }
                best_prev = b;

                if (converged) {
                    res.base.status = RK_OK;
                    res.base.convergence_iter = iter;
                    break;
                }
            }
        }
    }

    if (mark > 0 && !(be.best.best_metric < tol_met)) {
        // Sweeps that meet the tolerance win: their weights are the closest to the design weights.
        res.base.iterations = std::max(res.base.iterations, mark + ref.steps);
        be.offer(ref.X, mark + ref.steps);
    }

    // ════════════════════ Post-loop: obs expansion + bounds ════════════════════
    oris_finalize(st, res, ct,
                   be, absolute_tol_fired,
                   probe_samples);
    return res;
}

} // namespace lbw
