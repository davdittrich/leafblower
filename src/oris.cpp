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
    std::vector<double> X(X_init);

    if (st.verbose >= 1) {
        char msg[256];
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

    // improvement/plateau rule — track active metric across kErrCheckInterval checks.
    // Initialized to +∞ so first check never triggers convergence.
    double prev_metric_for_rule = std::numeric_limits<double>::infinity();

    const CalibMetric metric = st.convergence_cfg.metric;
    // GH #1 S2b, T4b: every sweep is a candidate, scored on the weights the exit would return
    // for the live X. In the start, zero-target cells sit at their lower bound, as in every sweep.
    std::vector<double> X_start = X_init;
    if (s.n_live > 0)  // else every row has a target of 0, and the start keeps the design masses
        for (int c = 0; c < ct.M_cell; c++)
            if (s.hold[c]) X_start[c] = s.L[c];
    MarginGroups sum_A(ct, st.K, st.cat_counts);
    BestExit be(st, ct, X_init, &X_start, &sum_A);
    be.X_prev.resize(ct.M_cell);

    // Sweeps and refinement steps share one budget; candidates have the count at their end as time stamp.
    int& used = res.base.iterations;
    // GH1-F64: kl_refine runs once, from the best masses: at the regular check where the best margin KL b misses
    // the tolerance and either fell by less than 0.1% since the last check or the stop rule fired, or after the sweep
    // where over_relax proved the targets out of reach. The choice does not read the budget. The refinement takes the
    // steps that it needs and the sweeps get the rest. So a larger budget can end with a higher margin KL in one case:
    // its sweeps then meet the tolerance, and they win over a refinement that went below it.
    KlRefined ref;
    int ref_end = 0;  // the count at the end of the refinement; 0 before it
    const auto refine = [&] {
        ref = kl_refine(st, be, be.best.best_weights, st.inner_max_iter - used);
        ref_end = used += ref.steps;
        res.base.out_of_reach = ref.out_of_reach;
    };
    double best_prev = std::numeric_limits<double>::infinity();
    FlatFit fit_flat;
    const double tol_met = convergence_abs_tol(st.convergence_cfg, st.tol_abs);
    int measured = 0;  // the last sweep whose weight change is in the result

    for (int iter = 1; used < st.inner_max_iter; iter++) {
        const bool check = iter == 1 || iter % kErrCheckInterval == 0 || used + 1 == st.inner_max_iter;
        be.X_prev.swap(X);  // the sweep starts from the end of the last one
        if (iter > 1 && over_relax(s) && (check || be.l1))
            s.bound(s.X.data(), be.X_prev.data(), 0, ct.M_cell);  // or from the masses after the longer step
        if (s.unreachable && metric == CalibMetric::MARGINAL_KL && !(be.best.best_metric < tol_met)) {
            if (ref_end == 0) refine();
            if (measured < iter - 1) {  // the masses at the end of the last sweep are in X_prev, its start is lf_in
                X.swap(be.X_prev);
                s.lf = s.lf_in;
                rebuild(s);
                s.bound(s.X.data(), be.X_prev.data(), 0, ct.M_cell);
                res.base.l1_weight_change = be.change(X);
            }
            break;
        }
        s.lf_in = s.lf;
        const int now = ++used;

        for (int k = 0; k < st.K; k++) margin_step(s, k);
        end_sweep(s, X);

        // GH #1 T4b: score every sweep, on the weights the exit returns for this X. A cadence that
        // depends on the budget would make the candidate set depend on it too. The check below reads
        // the same score.
        be.score(X);
        if (check || be.l1) be.cm.l1 = be.change(X);
        be.keep(X, now);
        const CellMetrics& cm = be.cm;

        // Convergence check.
        if (check) {
            const double errRp   = cm.errRp;
            if (be.W > 0.0) res.base.max_error = errRp;

            measured = iter;
            res.base.l1_weight_change = cm.l1;  // oris_finalize reports the other metrics from the returned weights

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
            {
                // The stop predicate, shared with the other solvers.
                bool rule_fired = false;  // a history rule fired and the sweeps miss the tolerance
                const bool converged = check_convergence(st, cm, prev_metric_for_rule, [&] {
                    rule_fired = true;
                    std::vector<double> r(s.lf);
                    for (std::size_t i = 0; i < r.size(); i++) r[i] -= s.lf_in[i];
                    return still_moving(st, ct, s.off, r, 1.0, s.L, s.U); });

                const double b = be.best.best_metric;
                if (metric == CalibMetric::MARGINAL_KL && ref_end == 0 &&
                    iter % kErrCheckInterval == 0 && !(b < tol_met) &&
                    (converged || b > (1.0 - 1e-3) * best_prev)) {
                    refine();
                    if (ref.out_of_reach) break;  // the targets cannot be met: the sweeps end, no rule fired
                }
                best_prev = b;
                // The rule accepts the refined weights. They are not the closest ones to the design weights, so
                // the sweeps still go on while they move.
                if (rule_fired && ref_end > 0 && ref.kl < tol_met) res.base.status = RK_OK;

                if (converged) {
                    res.base.status = RK_OK;
                    res.base.convergence_iter = now;
                    break;
                }
                // A tolerance alone ends no run that cannot meet it. Stop when the fit is flat since the last check
                // and the factors prove that no weights within the caps meet the tolerance. A proof for the exact targets
                // is not enough: a loose tolerance can still be met. The KL runs end in kl_refine.
                if (metric != CalibMetric::MARGINAL_KL && iter > 1 && fit_flat(be) &&
                    proven_out_of_reach(st, ct, s.off, s.lf, be.L, be.U, false, tolerance_mass(st, tol_met))) break;
            }
        }
    }

    // Sweeps that meet the tolerance win: their weights are the closest to the design weights.
    if (ref_end > 0 && !(be.best.best_metric < tol_met)) be.offer(ref.X, ref_end);

    // ════════════════════ Post-loop: obs expansion + bounds ════════════════════
    oris_finalize(st, res, be);
    write_trajectory_csv(probe_samples);
    return res;
}

} // namespace lbw
