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
#include <cstdlib>
#include <cstring>
#include <deque>
#include <limits>
#include <numeric>
#include <vector>

namespace lbw {

// ORIS: cyclic margin steps on the log factors, each on the masses within the caps, with one guarded
// over-relaxed step before a sweep. The steps and their proofs live in dual_sweep.hpp.
// The cold parts live in oris_finalize.cpp and oris_trajectory.cpp (oris_internal.hpp).

ORISResult oris_solve(CalibState& st) {
    constexpr int    kErrCheckInterval = 10;
    // Intermediate homotopy levels stop early once errRp drops below this loose
    // threshold; only the final level uses the user's tol_abs for full precision.
    constexpr double kHomotopyIntermediateTol = 1e-5;
    constexpr double kAlphaBeta          = 0.5;   // P2.1 stress→alpha mapping: alpha = 1/(1+β·stress)

    ORISResult res;
    res.base.status = RK_ERR_NOCONV;
    res.base.iterations = 0;
    res.base.max_error = 1.0;
    res.M_cell = 0;
    res.n_cap_active = 0;
    res.min_alpha_seen = 1.0;
    res.final_alpha = 1.0;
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
    res.M_cell = ct.M_cell;

    // Cell-aggregate initial weights.
    std::vector<double> X_init(ct.M_cell, 0.0);
    for (int i = 0; i < st.n; i++) {
        X_init[ct.cell_of[i]] += st.weights[i];
    }

    // CR-D4 (j7x8.4): run the same capacity/negativity feasibility check the 6
    // full-setup solvers run (via solver_setup_ct). ORIS builds its own cell table
    // for the homotopy path, so it did not previously call it — a negative start
    // weight or a structurally-infeasible bound set would reach log()/the sweep and
    // burn the full NOCONV budget instead of returning instant INFEAS/BADARG.
    // n_cats_total=0 skips the cat-count-limit gate (ORIS is the high-cardinality
    // fallback). tmp.message is copied to res.message (surfaced by dispatch_solver).
    // GH #1 F18: the last homotopy level is exactly max_weight, so the returned weights
    // obey max_weight and the capacity check reads max_weight (no start/end lift).
    // The per-cell min<=max relation must hold at the TIGHTEST level the solver runs:
    // min(start_factor, 1) * max_weight.
    if (st.homotopy.n_levels > 1 &&
        st.min_weight > st.max_weight * std::min(st.homotopy.start_factor, 1.0)) {
        res.base.status = RK_ERR_BADARG;
        return res;
    }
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

    constexpr int kInfeasPersistence = 5;  // the streak that damps most
    // P2.1 adaptive damping schedule. alpha = 1 / (1 + β · stress); stress = the most sweeps in a row
    // in which a category with a target had no mass. β = 0.5: at stress=2, alpha=0.5. It recovers when
    // the streaks reset and keeps alpha in (0, 1].
    // β is mutable so eta_schedule can vary it per homotopy level.
    double beta  = kAlphaBeta;
    double alpha = 1.0;
    // Test-only override: "on"|"off"|unset.
    // Always compiled; microsecond getenv cost. Enables falsifiable
    // min_alpha_seen assertion (spec §7, CTO B5).
    const char* force_damp = std::getenv("LBW_ORIS_FORCE_DAMPING");
    bool force_damping_on  = (force_damp != nullptr && std::strcmp(force_damp, "on")  == 0);
    bool force_damping_off = (force_damp != nullptr && std::strcmp(force_damp, "off") == 0);
    auto compute_alpha = [&]() -> double {
        if (force_damping_on)  return 0.5;
        if (force_damping_off) return 1.0;
        int stress = 0;
        for (int v : s.streak) stress = std::max(stress, v);
        if (stress == 0) return 1.0;
        // Cap stress at kInfeasPersistence to prevent unbounded streak growth from
        // driving alpha to near-zero on inputs with long transient infeasibility.
        // At stress=kInfeasPersistence/2=2 (original trigger point), alpha=0.5;
        // at stress=kInfeasPersistence=5, alpha≈0.29. Bounded, recoverable.
        int capped = std::min(stress, kInfeasPersistence);
        return 1.0 / (1.0 + beta * static_cast<double>(capped));
    };

    // Trajectory probe state (internal-only; driven by LBW_TRAJECTORY_AT env var).
    // Probe deque + samples are shared across homotopy levels so iter counts are global.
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
    for (int c = 0; c < ct.M_cell; c++) {
        double U;
        if (s.hold[c]) cell_box(ct, c, st.min_weight, resolve_hi(st), st.bounds_mode, X_start[c], U);
    }
    BestExit be(st, ct, X_init, &X_start);

    // ── Homotopy outer driver ──
    // N=1 (default) degenerates to single level at max_weight — bit-identical to
    // prior flat-loop behaviour (net-zero identity). N>1 progressively tightens
    // max_weight from start_factor*max_weight down to max_weight (factor 1) over
    // N levels with Chizat-inspired budget split (∝ (lvl+1)^p).
    // Drive homotopy from n_levels alone; enabled is derived from n_levels in the
    // bridge and checking it here is tautological (and creates a latent inconsistency
    // if callers query enabled independently, e.g. eta_schedule N>1 branch).
    const int    N_levels = (st.homotopy.n_levels > 1)
                            ? st.homotopy.n_levels : 1;
    const double k_start  = st.homotopy.start_factor;
    const double p_budget = st.homotopy.budget_split_p;
    // GH #1 T4b: all levels share the one max_iterations allowance. The early levels keep the shares they get at the default max_iterations, so
    // a larger budget extends the run and never changes its first sweeps.
    double budget_weight_sum = 0.0;
    for (int lvl = 0; lvl < N_levels; lvl++) {
        budget_weight_sum += std::pow(lvl + 1.0, p_budget);
    }
    int total_iters = 0;
    bool homotopy_break = false;
    bool absolute_tol_fired = false;  // set when absolute_tol triggers convergence
    bool log_overflow = false;        // a log-space overflow ended the run
    // GH1-F64: at `mark`, kl_refine starts from the best masses. That is the regular check where the best
    // margin KL b misses the tolerance and either fell by less than 0.1% since the last check or the stop
    // rule fired, or the sweep after which over_relax proved the targets out of reach. The choice of `mark`
    // does not read the budget.
    KlRefined ref;
    int mark = 0;
    double best_prev = std::numeric_limits<double>::infinity();
    const double tol_met = convergence_abs_tol(st.convergence_cfg, st.tol_abs);

    // The greedy scheduler takes the margin with the largest share error first. Its order has no fixed
    // sweep map, so it takes no over-relaxed steps.
    const bool greedy = st.scheduler.mode == SchedulerMode::GREEDY;
    std::vector<double> margin_err(st.K);
    auto margin_error = [&](int k) -> double {
        margin_sums(s, k);
        const int nj = st.cat_counts[k];
        const double W = std::accumulate(s.sums.begin(), s.sums.begin() + nj + 1, 0.0);
        if (!(W > 0.0)) return std::numeric_limits<double>::infinity();
        const double tot = margin_total(ct, k, s.sums.data(), nj, W);
        double err = 0.0;
        for (int j = 0; j < nj; j++) max_nan(err, std::fabs(s.sums[j] / tot - st.targets[k][j]));
        return err;
    };

    for (int lvl = 0; lvl < N_levels && !homotopy_break; lvl++) {
        const double frac   = (N_levels == 1) ? 0.0
            : static_cast<double>(lvl) / static_cast<double>(N_levels - 1);
        const double factor = (lvl == N_levels - 1) ? 1.0
            : k_start * std::pow(1.0 / k_start, frac);
        const double current_max_weight = st.max_weight * factor;
        const int remaining = st.inner_max_iter - total_iters;
        if (remaining <= 0) break;
        const int budget_lvl = (lvl == N_levels - 1) ? remaining
            : std::min(remaining, std::max(1, static_cast<int>(std::round(
                static_cast<double>(kDefaultMaxIter) *
                std::pow(lvl + 1.0, p_budget) / budget_weight_sum))));
        // Loose intermediate tol until final level (enables warm-jump mid-level exit).
        const double tol_lvl = (lvl == N_levels - 1) ? st.tol_abs : kHomotopyIntermediateTol;

        // Tang 2024 (arxiv:2403.05054 §4) dynamic-eta schedule.
        // Geometric interpolation: eta_i = eta_start * (eta_end/eta_start)^(frac^power).
        // frac=0 at lvl=0 → eta_i=eta_start; frac=1 at lvl=N-1 → eta_i=eta_end.
        // It scales the damping β, so early levels apply stronger per-step smoothing and the
        // final level uses β=0.5.
        if (st.eta_schedule.mode == EtaScheduleMode::TANG_DYNAMIC && N_levels > 1) {
            const double scaled_frac = std::pow(frac, st.eta_schedule.schedule_power);
            const double eta_i = st.eta_schedule.eta_start *
                std::pow(st.eta_schedule.eta_end / st.eta_schedule.eta_start, scaled_frac);
            res.eta_final = eta_i;
            beta = 0.5 * eta_i;
        }

        s.set_cap(resolve_hi(current_max_weight));

        res.homotopy_levels_used  = lvl + 1;
        res.homotopy_final_factor = factor;

        bool level_converged = false;

        // reset X_prev at the start of each homotopy level so that
        // l1_weight_change measures iteration-to-iteration shift within a level,
        // not cross-level drift from the previous level's final X.
        // B11: At lvl=0, X is still all-zeros (not yet populated); the X_prev
        // initialization from X_init above is the correct baseline. Only reset
        // for subsequent levels where X holds the warm-start from the prior level.
        if (lvl > 0) {
            for (int c = 0; c < ct.M_cell; c++) X_prev[c] = X[c];
        }
        // reset improvement/plateau baseline at each homotopy level.
        prev_metric_for_rule = std::numeric_limits<double>::infinity();

        double nat_metric_prev_nonavec = std::numeric_limits<double>::infinity();
        int    nat_iter_prev_nonavec   = -1;
        for (int iter_in_lvl = 1; iter_in_lvl <= budget_lvl; iter_in_lvl++) {
        const int iter = total_iters + iter_in_lvl;
        if (!greedy) {
            if (iter_in_lvl > 1 && over_relax(s) && l1_metric)
                for (int c = 0; c < ct.M_cell; c++)  // the change of the next sweep counts from its own start
                    be.X_prev[c] = std::min(std::max(s.X[c], s.L[c]), s.U[c]);
            if (s.unreachable && metric == CalibMetric::MARGINAL_KL && lvl == N_levels - 1 &&
                !(be.best.best_metric < tol_met)) {
                if (mark == 0) {
                    mark = iter - 1;
                    ref  = kl_refine(st, be, be.best.best_weights, st.inner_max_iter - mark);
                }
                break;
            }
            s.lf_in = s.lf;
        }
        res.base.iterations = iter;
        alpha = compute_alpha();
        if (alpha < res.min_alpha_seen) res.min_alpha_seen = alpha;

        if (greedy) {
            double sum = 0.0;
            for (int k = 0; k < st.K; k++) sum += margin_err[k] = margin_error(k);
            const double stop_threshold = st.scheduler.residual_recheck_fraction * sum;
            for (int step = 0; step < st.K; step++) {
                const int k = static_cast<int>(std::max_element(margin_err.begin(), margin_err.end()) - margin_err.begin());
                margin_step(s, k, alpha);
                res.greedy_sweeps_taken++;
                margin_err[k] = margin_error(k);
                sum = 0.0;
                for (double e : margin_err) sum += e;
                if (sum < stop_threshold) break;
            }
        } else {
            for (int k = 0; k < st.K; k++) margin_step(s, k, alpha);
        }
        if (!end_sweep(s, X, res.n_cap_active)) {
            log_overflow = true;
            res.base.max_error = std::numeric_limits<double>::infinity();  // stops the level loop
            // harvest() turns this message into the status-1 warning (kLogOverflowTag).
            std::snprintf(res.message, sizeof(res.message),
                          "%s an unbounded cell mass left the log-space range "
                          "(max log mass %.1f > 700); the best weights reached before that are returned",
                          kLogOverflowTag, s.log_max);
            if (st.verbose >= 2) {
                char msg[128];
                std::snprintf(msg, sizeof(msg),
                              "ORIS: log-factor overflow (max log mass = %.1f > 700)", s.log_max);
                st.log(msg);
            }
            break;
        }

        // GH #1 T4b: score every sweep, on the weights the exit returns for this X. A cadence that
        // depends on the budget would make the candidate set depend on it too. The check below reads
        // the same score.
        be.score(X);
        be.keep(X, iter);
        const CellMetrics& cm = be.cm;

        // Convergence check.
        if (iter == 1 || iter % kErrCheckInterval == 0 || iter_in_lvl == budget_lvl) {
            const double errRp   = cm.errRp;
            if (be.W > 0.0) {  // a sweep without a score does not stop the levels
                res.marginal_kl_at_iter = cm.marginal_kl;
                res.base.max_error = errRp;
            }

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
                // Per design §8b: verbose=1 reports only errRp; n_cap lives in verbose=2.
                std::snprintf(msg, sizeof(msg),
                              "ORIS iter %d: errRp=%.3e", iter, errRp);
                st.log(msg);
            }
            if (st.verbose >= 2) {
                // verbose=2: n_cap_active + log10 max/min of f[k][j] per margin for ill-conditioning debug.
                char msg[256];
                std::snprintf(msg, sizeof(msg),
                              "  n_cap_active=%d", res.n_cap_active);
                st.log(msg);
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
            // Intermediate homotopy levels additionally allow warm-jump when errRp < tol_lvl.
            {
                const auto& cfg = st.convergence_cfg;

                // Step 1: active metric value of this check.
                const double curr_metric = l1_metric ? l1_weight : lbw::select_metric(metric, cm);
                if (res.base.metric_first_check == std::numeric_limits<double>::infinity())
                    res.base.metric_first_check = curr_metric;
                if (std::isfinite(nat_metric_prev_nonavec)) {
                    res.base.metric_prev_check = nat_metric_prev_nonavec;
                    res.base.prev_check_iter   = nat_iter_prev_nonavec;
                }
                nat_metric_prev_nonavec = curr_metric;
                nat_iter_prev_nonavec   = iter;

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
                if (metric == CalibMetric::MARGINAL_KL && lvl == N_levels - 1 && mark == 0 &&
                    iter % kErrCheckInterval == 0 && !(b < tol_met) &&
                    (converged || b > (1.0 - 1e-3) * best_prev)) {
                    mark = iter;
                    ref  = kl_refine(st, be, be.best.best_weights, st.inner_max_iter - mark);
                    if (ref.out_of_reach) {  // the targets cannot be met: the sweeps end, no rule fired
                        res.final_alpha = alpha;
                        break;
                    }
                }
                best_prev = b;

                // Intermediate homotopy levels: allow warm-jump when errRp is loose.
                if (!converged && lvl < N_levels - 1) {
                    converged = (errRp < tol_lvl);
                }

                if (converged) {
                    // Early exit from this homotopy level. If this is the final level,
                    // set terminal status; else warm-jump to the next (tighter) level.
                    level_converged = true;
                    if (lvl == N_levels - 1) {
                        res.base.status = RK_OK;
                        // za9r: pin the convergence-firing iter here rather than
                        // letting oris_finalize read res.base.iterations at exit
                        // (robust if any post-convergence work advances the counter).
                        res.base.convergence_iter = res.base.iterations;
                    }
                    res.final_alpha = alpha;
                    break;
                }
            }
        }
        res.final_alpha = alpha;
    }  // end for (iter_in_lvl)
        // Log-space overflow: the inner loop sets log_overflow and res.base.max_error = +inf
        // via `break`. Must not proceed to next level.
        if (!std::isfinite(res.base.max_error)) {
            homotopy_break = true;
        }
        total_iters = res.base.iterations;  // global iter counter; picks up partial level
        if (level_converged && lvl == N_levels - 1) {
            homotopy_break = true;
        }
    }  // end homotopy level loop

    if (mark > 0 && !(be.best.best_metric < tol_met)) {
        // Sweeps that meet the tolerance win: their weights are the closest to the design weights.
        res.base.iterations = std::max(res.base.iterations, mark + ref.steps);
        be.offer(ref.X, mark + ref.steps);
    }

    // ════════════════════ Post-loop: obs expansion + bounds ════════════════════
    oris_finalize(st, res, ct,
                   be, absolute_tol_fired, log_overflow,
                   probe_samples);
    return res;
}

} // namespace lbw
