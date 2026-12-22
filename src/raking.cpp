// raking.cpp — bounded raking via cyclic IPF with water-filling box projections.
//
// Algorithm: F_eval performs one complete IPF sweep with per-category water-filling
// (autumn single_adjust) that enforces X[c] ∈ [L_c, U_c] within each margin step.
// No Dykstra correction vectors; bounds are enforced inline by project_cat.
//
// Both the flat loop and SRAA-m-accelerated path call F_eval directly.
// Water-filling convergence: cyclic KL projections onto bounded margin constraints
// converge to the bounded KL minimum (Csiszar-Tusnady 1984).
//
// References (classical IPF family):
//   Deming W. E. & Stephan F. F. (1940), "On a Least Squares Adjustment of
//     a Sampled Frequency Table", Ann. Math. Stat. 11, 427-444.
//   Csiszar I. (1975), "I-Divergence Geometry of Probability Distributions
//     and Minimization Problems", Ann. Probab. 3, 146-158.

#include "lbw_config.h"
#include "lbw_math.hpp"
#include "raking.hpp"
#include "cell_table.hpp"
#include "calib_dispatch.hpp"
#include "sraa.hpp"
#include "leafblower.h"
#include <cmath>
#include <cfloat>
#include <cstdio>
#include <algorithm>
#include <limits>
#include <numeric>
#include <vector>

namespace lbw {

// Constrained raking solver: cyclic IPF with per-category water-filling box projections.
// Each margin step applies project_cat() — exact KL box projection onto
// {Σ_c Xv[c]=T_kj, L_c≤Xv[c]≤U_c} (Csiszar-Tusnady 1984; autumn single_adjust).
// No Dykstra correction vectors; stateless F enables SRAA-m Anderson Acceleration.
// inner_max_iter is the single iteration budget.
RakingResult raking_solve(CalibState& st) {
    static constexpr int    kErrCheckInterval     = 10;
    static constexpr int    kMaxNoImprove         = 5;
    // CR-C5b (jy0m): feasibility bar for accepting a metric-plateau as RK_OK.
    // errRp = max_kj |S_p − T| (compute_cell_metrics: fabs(S_p−T)) is the max
    // ABSOLUTE proportion-point margin miss, NOT a relative residual. A calibration
    // is USABLE when every marginal constraint is met to within 1 percentage point —
    // a standard practical acceptance tolerance for survey weighting. This clears the
    // structural floor of feasible problems (stepstone K=9 flat plateaus at
    // errRp≈1.6–2.3e-3; near-identity fixtures at ≈4e-4) with margin, while catching
    // bounds-blocked plateaus (errRp≈0.1–0.5). NOT tol_abs (1e-6): that would force
    // feasible runs to over-iterate and mislabel usable structural-floor results as
    // STALL. LIMITATION (jy0m.1): being absolute, a rare-category infeasibility whose
    // pp miss is < 1pp (e.g. target 0.005 pinned at 0.014) still passes — tracked.
    static constexpr double kRakingFeasTol        = 1e-2;  // 1 percentage point

    RakingResult res;
    res.base.status     = RK_ERR_NOCONV;
    res.base.iterations = 0;
    res.base.max_error  = 1.0;

    // Build cell table + initial masses + bounds.
    CellTable ct;
    std::vector<double> X_init;
    double hi_eff;
    std::vector<double> L_cell, U_cell;
    if (lbw::solver_setup_ct_base(st, ct, X_init, hi_eff, L_cell, U_cell, res) != RK_OK)
        return res;

    // Working copy of cell masses.
    std::vector<double> X(X_init);

    // Per-(margin, category) cell index lists for water-filling.
    // cells_per_cat[k][j] = cells where g_per_cell[k][c] == j.
    // Built once: O(M_cell × K). Memory: ~M_cell × K ints.
    auto cells_per_cat = lbw::build_cells_per_cat(ct, st.K, st.cat_counts);
    // The cells without a category in a margin follow its categories as one more list.
    std::vector<NamedRange> range(st.K);
    for (int k = 0; k < st.K; k++) {
        if (!ct.has_na[k]) continue;
        cells_per_cat[k].emplace_back();
        for (int c = 0; c < ct.M_cell; c++) if (ct.g_per_cell[k][c] < 0) cells_per_cat[k].back().push_back(c);
        range[k] = named_range(st, ct, k, L_cell.data(), U_cell.data(), st.n);
    }

    // Pre-allocated scratch for water-filling inner loop.
    // jy0m.1 (CR-C5b.1) box-feasibility certificate: fold a per-margin infeasibility
    // scan into the same (k,j) pass. Margin (k,j) is PROVABLY infeasible iff its
    // target mass T_kj·n lies outside the achievable band [Σ L_cell, Σ U_cell] over
    // its cells — a rigorous NECESSARY condition with ZERO fitted threshold, reusing
    // L_cell/U_cell/cells_per_cat already built above. A box-infeasible margin denies
    // RK_OK even at errRp≤1pp ⇒ the run falls through to the STALL detector
    // (stopped without progress, weights valid), never a false convergence. Uses the
    // ACTUAL L_cell/U_cell arrays (not a min_w·n_kj approximation). Necessary-not-
    // sufficient (misses JOINT infeasibility) but a strict superset over the errRp-
    // only gate. Analogous to oris preentry sum_U (oris.cpp) which raking lacked.
    int wf_max_cat = 0;
    bool any_box_infeasible = false;
    for (int k = 0; k < st.K; k++)
        for (int j = 0; j < st.cat_counts[k]; j++) {
            const auto& cells_kj = cells_per_cat[k][j];
            wf_max_cat = std::max(wf_max_cat, (int)cells_kj.size());
            double box_lo = 0.0, box_hi = 0.0;
            for (int ci = 0; ci < (int)cells_kj.size(); ci++) {
                box_lo += L_cell[cells_kj[ci]];
                box_hi += U_cell[cells_kj[ci]];
            }
            const double target_mass = st.targets[k][j] * static_cast<double>(st.n);
            const double box_eps = 1e-9;
            if (ct.has_na[k]) any_box_infeasible |= range[k].empty();
            else if (target_mass < box_lo * (1.0 - box_eps) ||
                target_mass > box_hi * (1.0 + box_eps))
                any_box_infeasible = true;
        }
    for (int k = 0; k < st.K; k++)
        if (ct.has_na[k]) wf_max_cat = std::max(wf_max_cat, (int)cells_per_cat[k].back().size());
    std::vector<int> wf_idx(wf_max_cat);

    const double hi = hi_eff;

    // No Dykstra correction vectors: water-filling enforces bounds within F_eval.

    // Pre-computed reciprocals: n_per_cell is constant; avoids division per cell per super-step.
    std::vector<double> inv_n_per_cell(ct.M_cell);
    for (int c = 0; c < ct.M_cell; c++)
        inv_n_per_cell[c] = 1.0 / static_cast<double>(ct.n_per_cell[c]);

    int max_cats = lbw::max_cats_count(st.K, st.cat_counts);
    std::vector<double> bucket(max_cats + 1);

    // Descent monitor — tracks solver loss function (weight KL for flat loop, errRp for SRAA-m).
    double min_loss_window = std::numeric_limits<double>::infinity();
    int n_no_improve = 0;

    // pct/l1 tracking at cell level
    std::vector<double> X_prev(X);

    // Convergence rule state
    double prev_metric_for_rule = std::numeric_limits<double>::infinity();

    // GH1-F23: every sweep is a candidate, the plain and the trial sweep of SRAA included.
    BestExit be(st, ct, X_init);

    // SOR: wire st.sor_cfg into raking's IPF step (same API as oris).
    // Apply only when bounds are active (oscillation risk).
    const bool sor_active  = st.sor_cfg.enabled &&
                              (st.min_weight > 0.0 || hi < kUnboundedSentinel);
    const bool sor_auto    = st.sor_cfg.adaptive();
    const double omega_min = st.sor_cfg.omega_min;    // default 0.3
    std::vector<double> sor_omega(st.K, st.sor_cfg.start_omega());
    std::vector<double> sor_prev_errRp(st.K, std::numeric_limits<double>::infinity());

    // Greedy scheduler: per-margin residuals + sort order.
    // errRp_k[k] updated each iter during sweep using bucket[] sums.
    // Survives across iterations — first iter uses uniform priority (1/K init).
    std::vector<double> errRp_k(st.K, 1.0 / st.K);
    std::vector<int> margin_order(st.K);
    std::iota(margin_order.begin(), margin_order.end(), 0);
    const bool use_greedy = (st.scheduler.mode == SchedulerMode::GREEDY);
    // R8: greedy reordering breaks SRAA-m's fixed-point geometry; demote silently.
    bool use_greedy_effective = use_greedy;
    if (st.accelerate && use_greedy_effective) {
        use_greedy_effective = false;
        res.sraa_demoted = true;
        st.log("[raking] greedy scheduler disabled under SRAA-m acceleration; using round_robin");
    }


    // project_cat: exact KL box projection of category j (margin k) onto
    // {Σ_{c∈j} Xv[c] = T_kj, L_cell[c] ≤ Xv[c] ≤ U_cell[c]} via the shared
    // kl_box_project kernel (calib_dispatch.hpp). Cells with Xv = 0 go to L_cell;
    // T_kj = 0 sends every cell to L_cell. wf_idx is reusable index scratch
    // (the kernel reorders it), so cells_per_cat stays untouched.
    auto project_cat = [&](int k, int j, double T_kj, std::vector<double>& Xv, double* mult = nullptr) {
        const auto& cells = cells_per_cat[k][j];
        const int n = static_cast<int>(cells.size());
        if (n == 0) return;
        std::copy(cells.begin(), cells.end(), wf_idx.begin());
        kl_box_project(Xv.data(), wf_idx.data(), n, T_kj,
                       [&](int c) { return L_cell[c]; },
                       [&](int c) { return U_cell[c]; }, nullptr, mult);
    };
    std::vector<double> trial(ct.M_cell);

    // last_F_metrics: populated by F_eval via compute_cell_metrics; reused in SRAA-m convergence check.
    // Declared here (outer scope) so the [&] lambda capture includes it.
    lbw::CellMetrics last_F_metrics;

    // 773f.6: F_eval refreshes last_F_metrics only when true: at the check iterations, and always
    // for SRAA. Nothing reads its value or last_F_metrics at the other sweeps.
    bool f_eval_full_metrics = false;

    std::vector<int> cat_offset;
    std::vector<double> lf(build_cat_offset(st.K, st.cat_counts, cat_offset), 0.0);  // the log factors of the last checked sweep
    const auto moving = [&] { return still_moving(st, ct, cat_offset, lf, 1.0, L_cell, U_cell); };
    // The rule ends no run with a larger miss or a full box (below), so only the stall count asks there.
    const auto rule_waits = [&] { return last_F_metrics.errRp <= kRakingFeasTol && !any_box_infeasible && moving(); };

    // F_eval: one complete bounded IPF iteration using water-filling.
    // Water-filling enforces X[c] ∈ [L[c], U[c]] within each margin step.
    // No correction vectors — F is stateless: enables SRAA-m L2 halving.
    // Mathematical basis: cyclic KL projections onto bounded margin constraints
    // converge to the bounded KL minimum (Csiszar-Tusnady 1984).
    auto F_eval = [&](std::vector<double>& Xv) -> double {
        double W_total = 0.0;
        for (int c = 0; c < ct.M_cell; c++) W_total += Xv[c];
        if (f_eval_full_metrics) std::fill(lf.begin(), lf.end(), 0.0);  // a skipped margin adds no factor

        if (use_greedy_effective)
            std::sort(margin_order.begin(), margin_order.end(),
                      [&](int a, int b){ return errRp_k[a] > errRp_k[b]; });

        for (int ki = 0; ki < st.K; ki++) {
            const int k = use_greedy_effective ? margin_order[ki] : ki;

            // Compute pre-water-fill bucket (needed for errRp_k and SOR)
            std::fill(bucket.begin(), bucket.begin() + st.cat_counts[k], 0.0);
            for (int c = 0; c < ct.M_cell; c++) {
                int g = ct.g_per_cell[k][c];
                if (g >= 0 && g < st.cat_counts[k]) bucket[g] += Xv[c];
            }

            double tot = lbw::margin_total(ct, k, bucket.data(), st.cat_counts[k], W_total);
            // errRp_k for Greedy: pre-water-fill residual (how bad margin is NOW).
            // Must be computed BEFORE water-fill — post-fill residual is always near zero.
            // CR-H13(i): the greedy margin-sort above is the ONLY consumer of
            // errRp_k, so skip the O(cat) residual scan when greedy is inactive
            // (default round_robin; greedy is also force-demoted under SRAA).
            if (use_greedy_effective && W_total > 0.0) {
                double ek = 0.0;
                for (int j = 0; j < st.cat_counts[k]; j++) {
                    double e = std::fabs(bucket[j] / tot - st.targets[k][j]);
                    if (e > ek) ek = e;
                }
                errRp_k[k] = ek;
            }

            // SOR effective omega (under-relaxation toward current bucket)
            const double eff_omega = sor_active ? sor_omega[k] : 1.0;

            // The missing cells of a margin are one more group: c and W_total - c are the masses of
            // the KL projection, held inside the box.
            const int n_groups = static_cast<int>(cells_per_cat[k].size());
            NamedMass m{};
            m.c = W_total;
            if (ct.has_na[k]) {
                double& na = bucket[st.cat_counts[k]] = 0.0;
                for (int c : cells_per_cat[k].back()) na += Xv[c];
                if (!lbw::named_mass(st.targets[k], bucket.data(), st.cat_counts[k], na, W_total, m)) continue;
                double d = 0.0;
                const auto odds = [&](double c) { return std::log(c) - std::log(st.n - c); };
                if (!range[k].empty()) m.odds = named_root(odds(range[k].lo), odds(range[k].hi), m.odds, [&](double u, double& size) {
                    trial = Xv;
                    double s = 0.0, g = 1.0;
                    for (int j = 0; j <= st.cat_counts[k]; j++) {
                        const double t = j < st.cat_counts[k] ? st.targets[k][j] : -1.0;
                        project_cat(k, j, t < 0.0 ? W_total * odds_share(-u) : t * (W_total * odds_share(u)), trial, &g);
                        if (t == 0.0) continue;
                        s += t * std::log(g);
                        size += std::fabs(t * std::log(g));
                    }
                    return s;
                }, d);
                m.c       = W_total * odds_share(m.odds);
                m.missing = W_total * odds_share(-m.odds);
            }
            // Apply the exact box projection per category
            for (int j = 0; j < n_groups; j++) {
                double Tkj = j < st.cat_counts[k] ? st.targets[k][j] * m.c : m.missing;
                if (eff_omega != 1.0 && bucket[j] > 0.0) {
                    // SOR: under-relax target — equivalent to pow(scale, omega) at cell level
                    const double s0 = Tkj / bucket[j];
                    Tkj = bucket[j] * std::pow(s0, eff_omega);
                }
                double g = 1.0;
                project_cat(k, j, Tkj, Xv, &g);
                if (f_eval_full_metrics && j < st.cat_counts[k])
                    lf[cat_offset[k] + j] = g > 0.0 && g <= DBL_MAX ? std::log(g) : 0.0;
                // 67sk: recompute bucket[j] from the output for the SOR ek-loop
                bucket[j] = 0.0;
                {
                    const auto& cells_kj_wf = cells_per_cat[k][j];
                    for (int ci2 = 0; ci2 < (int)cells_kj_wf.size(); ci2++)
                        bucket[j] += Xv[cells_kj_wf[ci2]];
                }
            }

            // SOR adaptation: post-water-fill residual for omega adjustment
            if (sor_active && sor_auto && W_total > 0.0) {
                double ek = 0.0;
                tot = lbw::margin_total(ct, k, bucket.data(), st.cat_counts[k], W_total);
                for (int j = 0; j < st.cat_counts[k]; j++) {
                    double e = std::fabs(bucket[j] / tot - st.targets[k][j]);
                    max_nan(ek, e);
                }
                if (sor_prev_errRp[k] < ek)
                    sor_omega[k] = std::max(omega_min, sor_omega[k] * 0.7);
                else
                    sor_omega[k] = std::min(1.0, sor_omega[k] * 1.05);
                sor_prev_errRp[k] = ek;
            }
        }

        // Hyperplane: normalize sum to n (no correction vector needed;
        // water-fill preserves category sums, so this is near-no-op for feasible problems)
        double s_hp = 0.0;
        for (int c = 0; c < ct.M_cell; c++) s_hp += Xv[c];
        if (s_hp > 0.0) {
            const double sc_hp = static_cast<double>(st.n) / s_hp;
            for (int c = 0; c < ct.M_cell; c++) Xv[c] *= sc_hp;
        }

        if (f_eval_full_metrics)
            last_F_metrics = lbw::compute_cell_metrics(st, ct, Xv, static_cast<double>(st.n), bucket);
        return last_F_metrics.errRp;
    };

    // SRAA-m state (replaces SRAA-m step-halving while-loop)
    lbw::SRAAState rk_sraa;
    if (st.accelerate) rk_sraa.init(ct.M_cell, lbw::kSRAAm);

    if (st.accelerate) {
        // 773f.6: SRAA always needs full metrics (last_F_metrics reused in convergence check below).
        f_eval_full_metrics = true;
        // SRAA-m replaced by SRAA-m. X_prev_sq (stall detection) removed — SRAA-m-specific.
        // Loop mirrors greenkhorn: sraa_step called once per outer iteration until budget exhausted.
        int f_eval_budget = st.inner_max_iter;
        int f_evals_used = 0;
        int n_sweeps = 0;
        // The revert monitor of this loop, on the iterate's own metric; `be` holds the result.
        BestIterTracker best;
        int rk_outer_stall_count = 0;
        // GH1-F13: a discarded step (AA rejection, outer revert) must leave no trace in
        // what the loop judges, counts, adapts and publishes. F_eval writes last_F_metrics
        // and the adaptive-SOR state on every sweep, so the plain step's copy is taken when
        // sraa_step hands F_eval the trial buffer (after the plain sweep, before the trial
        // sweep), and the best iterate keeps the SOR state it was reached with.
        lbw::CellMetrics plain_metrics;
        std::vector<double> plain_sor_omega, plain_sor_prev, plain_lf;
        double reverted_to = std::numeric_limits<double>::infinity();  // the best metric at the last revert
        bool cycle = false;  // two reverts to one best iterate would repeat for ever: plain sweeps follow
        std::vector<double> best_sor_omega = sor_omega, best_sor_prev = sor_prev_errRp;
        auto F_step = [&](std::vector<double>& Xv) {
            if (&Xv == &rk_sraa.scratch) {
                plain_metrics = last_F_metrics;
                plain_sor_omega = sor_omega;
                plain_sor_prev = sor_prev_errRp;
                plain_lf = lf;
            }
            if (be.l1) be.X_prev = Xv;  // the change of this one sweep
            const double err = F_eval(Xv);
            be.offer(Xv, ++n_sweeps);
            return err;
        };
        while (f_evals_used + 1 <= f_eval_budget) {
            if (cycle) rk_sraa.clear();  // without a history the step is one plain sweep
            rk_sraa.F_cur = X;  // seed F_cur with current X before each sraa_step call
            auto r = lbw::sraa_step(F_step, X, L_cell, U_cell, rk_sraa,
                                    f_eval_budget - f_evals_used);
            // A rejected or NaN trial returns X = F(X_k): its metrics and SOR state are the
            // plain sweep's, not the trial's.
            if (!r.aa_accepted && r.f_evals == 2) {
                last_F_metrics = plain_metrics;
                sor_omega = plain_sor_omega;
                sor_prev_errRp = plain_sor_prev;
                lf = plain_lf;
            }
            f_evals_used += r.f_evals;
            // The pre-step X: sraa_step swaps it into scratch when AA is accepted and into
            // F_cur on every other return.
            const std::vector<double>& X_k = r.aa_accepted ? rk_sraa.scratch : rk_sraa.F_cur;
            auto l1_to_Xk = [&] {
                double sum = 0.0;
                for (int c = 0; c < ct.M_cell; c++) sum += std::fabs(X[c] - X_k[c]);
                return sum / static_cast<double>(st.n);
            };
            // jy0m.3 (CR-C5b.3): compute l1 (obs-level Σ|ΔX|/n) and write it into
            // last_F_metrics BEFORE any select_metric read below. compute_cell_metrics
            // never sets CellMetrics.l1 (stays 0), so metric="l1_weight"/"pct" +
            // absolute_tol>0 would read a phantom 0 < tol ⇒ spurious convergence that
            // bypasses the feasibility gate. CR-C6 (kxna.6) also surfaces l1 on the
            // SRAA path. The value is the change from the pre-step X (the swap buffer,
            // X_k) to the kept X, so it needs no per-step copy.
            res.base.l1_weight_change = last_F_metrics.l1 = l1_to_Xk();

            // hhmk: use last_F_metrics.errRp (accepted iterate) instead of removed
            // r.err_rp fast-proxy. select_metric() honors cfg.metric.
            const double sraa_metric_val = lbw::select_metric(st.convergence_cfg.metric, last_F_metrics);
            res.base.max_error  = last_F_metrics.errRp;
            res.base.iterations = f_evals_used;

            // Best kept step, for the revert below (uses cfg-specified metric, not max_err proxy)
            if (sraa_metric_val < best.best_metric) {
                best.update(sraa_metric_val, sraa_metric_val, f_evals_used, X);
                best_sor_omega = sor_omega;
                best_sor_prev = sor_prev_errRp;
            }

            // Outer revert: if quality has degraded significantly, revert to best.
            // The reverted step is dropped: no convergence check, no STALL count, and
            // everything the loop published or adapts from is the restored iterate's.
            {
                double curr_quality_rk = sraa_metric_val;
                if (!cycle && curr_quality_rk > best.best_metric * (1.0 + lbw::kSRAAOuterSlack)) {
                    if (++rk_outer_stall_count >= lbw::kSRAAOuterStallWindow) {
                        X = best.best_weights;    // revert; no S_flat rebuild — F_eval handles it
                        rk_sraa.clear();
                        rk_outer_stall_count = 0;
                        cycle = best.best_metric == reverted_to;
                        reverted_to = best.best_metric;
                        sor_omega = best_sor_omega;
                        sor_prev_errRp = best_sor_prev;
                        // Same call and W=n as F_eval's: the values it computed for this X.
                        last_F_metrics = lbw::compute_cell_metrics(st, ct, X, static_cast<double>(st.n), bucket);
                        res.base.l1_weight_change = last_F_metrics.l1 = l1_to_Xk();
                        prev_metric_for_rule = lbw::select_metric(st.convergence_cfg.metric, last_F_metrics);
                        continue;
                    }
                } else { rk_outer_stall_count = 0; }
            }

            // Convergence check
            {
                lbw::CellMetrics m_conv = last_F_metrics;
                // m_conv.errRp already populated by F_eval (accepted iterate);
                // no need to override with proxy.
                if (lbw::check_convergence(st, m_conv, prev_metric_for_rule, rule_waits)) {
                    // CR-C5b (jy0m): same feasibility gate as the flat loop — a
                    // scale-blind metric plateau is only RK_OK if margins are met
                    // (errRp ≤ 1pp) or the user's explicit absolute tol is met.
                    // A bounds-blocked plateau here does NOT mark_converged; the SRAA
                    // loop then runs to f_evals exhaustion → BUDGET (this path has no
                    // STALL emitter; promoting it to STALL(5) like the flat path is
                    // tracked in jy0m.2). Either way the false RK_OK is removed.
                    // m_conv is last_F_metrics with the measured l1 (set above), so
                    // user_abs_met reads a real value.
                    const bool user_abs_met =
                        st.convergence_cfg.absolute_tol > 0.0 &&
                        lbw::select_metric(st.convergence_cfg.metric, m_conv)
                            < st.convergence_cfg.absolute_tol;
                    // jy0m.1: a box-infeasible margin (target mass outside [ΣL,ΣU])
                    // denies RK_OK even at errRp≤1pp — falls through to the SRAA STALL
                    // detector (jy0m.2): stopped without progress.
                    if ((last_F_metrics.errRp <= kRakingFeasTol || user_abs_met) && !any_box_infeasible) {
                        lbw::mark_converged(res, st.convergence_cfg, f_evals_used, st.tol_abs);
                        break;
                    }
                }
            }

            // jy0m.2 (CR-C5b.2): STALL detector for the SRAA path, mirroring the flat
            // loop (:597-620). A bounds-blocked / box-infeasible plateau (metric frozen,
            // margins unmet) exits STALL(5) — stopped without progress, weights valid —
            // instead of running to f_evals exhaustion → BUDGET(4). mark_converged
            // above fires first on genuine convergence (and breaks), so this only trips
            // on real plateaus (no feasible-run regression). Reuses the function-scope
            // min_loss_window/n_no_improve (init :121-122); the flat path is the sibling
            // branch and never co-runs. Like the flat STALL, this suppresses the
            // method="auto" newton_kl fallback (gated on 1, 4 and 6, not STALL):
            // a box-infeasible plateau shares the same bounds, so
            // newton_kl cannot recover — STALL best-effort weights are returned instead.
            if (!std::isfinite(min_loss_window)) {
                min_loss_window = sraa_metric_val; n_no_improve = 0;
            } else if (sraa_metric_val < min_loss_window * (1.0 - st.convergence_cfg.pct_tol)) {
                min_loss_window = sraa_metric_val; n_no_improve = 0;
            } else {
                if (++n_no_improve >= kMaxNoImprove && moving()) n_no_improve = 0;
            }
            if (n_no_improve >= kMaxNoImprove && f_evals_used < f_eval_budget) {
                res.base.status     = RK_ERR_STALL;
                if (st.verbose >= 1) {
                    char smsg[256];
                    std::snprintf(smsg, 256,
                        "raking[sraa]: stalled for %d consecutive checks "
                        "(metric=%.2e); aborting at f_evals=%d.",
                        n_no_improve, sraa_metric_val, f_evals_used);
                    st.log(smsg);
                }
                break;
            }

            if (st.verbose >= 1) {
                char msg[256];
                std::snprintf(msg, 256, "raking[sraa] f_evals=%d errRp=%.2e aa=%d",
                              f_evals_used, last_F_metrics.errRp, (int)r.aa_accepted);
                st.log(msg);
            }
        }
    } else {
        for (int iter = 1; iter <= st.inner_max_iter; iter++) {
            res.base.iterations = iter;

            f_eval_full_metrics = (iter == 1 || iter % kErrCheckInterval == 0 || iter == st.inner_max_iter);
            double errRp = F_eval(X);
            be.offer(X, iter);

            if (f_eval_full_metrics) {
                res.base.max_error = errRp;

                // L1 weight change from previous check
                double l1_weight = 0.0;
                for (int c = 0; c < ct.M_cell; c++)
                    l1_weight += std::fabs(X[c] - X_prev[c]);
                l1_weight /= static_cast<double>(st.n);
                for (int c = 0; c < ct.M_cell; c++) X_prev[c] = X[c];

                // xc1s.4: F_eval already computed the full metrics of this post-hyperplane X
                // (normalized by W=st.n, errRp's basis). compute_cell_metrics never sets .l1
                // (it needs the previous check's X), so the measured change joins them here;
                // the convergence check below then reads a real value.
                last_F_metrics.l1 = l1_weight;
                const lbw::CellMetrics& m = last_F_metrics;
                res.base.l1_weight_change = l1_weight;

                if (st.verbose >= 1) {
                    char msg[256];
                    std::snprintf(msg, 256, "raking iter %d: errRp=%.2e", iter, errRp);
                    st.log(msg);
                }

                if (lbw::check_convergence(st, m, prev_metric_for_rule, rule_waits)) {
                    // CR-C5b (jy0m): the improvement/pct rule fires on a metric
                    // PLATEAU, which is scale-blind — it cannot tell a feasibly-
                    // converged run (margins met) from a bounds-blocked one whose
                    // metric froze because weights are pinned at their bounds
                    // (X≈X_init from iter 1, residual never falls). Mirroring the
                    // logit eb79.22 fix: accepting the plateau as RK_OK requires
                    // feasibility — the max abs marginal margin miss errRp within the
                    // practical bar kRakingFeasTol (1pp). Feasible IPF plateaus with
                    // margins met well inside 1pp (stepstone ≈2.3e-3, near-identity
                    // ≈4e-4), so this never demotes a genuine convergence; a plateau
                    // with materially unmet margins (errRp≫1pp, e.g. bounds-blocked at
                    // 0.1–0.5) falls through to the STALL detector below (constrained
                    // optimum, status=5), instead of a false RK_OK. user_abs_met: an
                    // EXPLICIT user absolute tolerance that is genuinely met is the
                    // user's own feasibility bar — respect it, do NOT override with 1pp
                    // (else convergence=list(absolute=0.05) on errRp=0.03 wrongly STALLs).
                    const bool user_abs_met =
                        st.convergence_cfg.absolute_tol > 0.0 &&
                        lbw::select_metric(st.convergence_cfg.metric, m)
                            < st.convergence_cfg.absolute_tol;
                    // jy0m.1: box-infeasible margin denies RK_OK even at errRp≤1pp —
                    // falls through to the STALL detector below (stopped without progress).
                    if ((errRp <= kRakingFeasTol || user_abs_met) && !any_box_infeasible) {
                        // Converged — do NOT override with INFEAS here. project_cat may
                        // transiently set is_infeasible when cells temporarily hit U_cell during
                        // convergence. INFEAS only overrides on stall (post-loop check below).
                        lbw::mark_converged(res, st.convergence_cfg, iter, st.tol_abs);
                        break;
                    }
                    // else: metric plateaued but margins unmet — fall through to STALL.
                    // prev_metric_for_rule is intentionally left frozen here: the STALL
                    // detector below tracks its OWN independent min_loss_window/n_no_improve,
                    // so termination does not depend on advancing the improvement-rule
                    // baseline; the rule simply re-fires (≈0 improvement) each check and is
                    // re-gated on errRp until n_no_improve trips.
                }

                // Stall detection: track the active convergence metric (not always wkl).
                // wkl is monotone for KL-configured runs (Csiszar-Tusnady); for other metrics
                // (MAX_ERR, MEAN_ERR, etc.) use select_metric so stall detection matches the
                // user's convergence criterion.
                // CR-C5 (kxna.5): removed the `metric==KL && wkl_flat <= tol_abs`
                // RK_OK shortcut. wkl_flat = Σ X·log(X/X_init)/n measures distance
                // FROM the design weights, not the achieved-margin KL, so when
                // max_weight clamps bind (X ≈ X_init ⇒ wkl_flat ≈ 0) it declared
                // RK_OK on grossly unmet margins and bypassed mark_converged. Real
                // convergence is already caught by check_convergence above; unmet
                // margins now correctly fall through to STALL detection below.
                const double active_metric = lbw::select_metric(st.convergence_cfg.metric, m);
                if (!std::isfinite(min_loss_window)) {
                    min_loss_window = active_metric; n_no_improve = 0;
                } else if (active_metric < min_loss_window * (1.0 - st.convergence_cfg.pct_tol)) {
                    min_loss_window = active_metric; n_no_improve = 0;
                } else {
                    if (++n_no_improve >= kMaxNoImprove && moving()) n_no_improve = 0;
                }

                if (n_no_improve >= kMaxNoImprove && iter < st.inner_max_iter) {
                    res.base.status           = RK_ERR_STALL;
                    if (st.verbose >= 1) {
                        char msg[256];
                        std::snprintf(msg, 256,
                            "raking: stalled for %d consecutive checks "
                            "(metric=%.2e); aborting at iter %d.",
                            n_no_improve, active_metric, iter);
                        st.log(msg);
                    }
                    break;
                }
            }
        }
    }  // end else flat loop
    if (res.base.status == RK_ERR_NOCONV && res.base.iterations >= st.inner_max_iter)
        res.base.status = RK_ERR_BUDGET;

    // Water-filling detects partial infeasibility (some categories can't reach targets
    // within bounds). With Dykstra this was silently masked by bound violations.
    // For stalled iterations: return STALL (status=5) + best weights rather than
    // hard-erroring — caller can use the best achievable calibration.

    // Note: is_infeasible (project_cat capacity exhaustion) is intentionally
    // NOT promoted to RK_ERR_INFEAS here. Upper-bound capacity capping is normal
    // bounded calibration — the solver returns the best achievable constrained
    // optimum with binding capacity constraints, not an infeasibility error.
    // True structural INFEAS (lower bounds exceed target) is caught at validation.

    // Status 0 only when the selected metric on the returned weights meets its tolerance.
    lbw::regate_on_selected_metric(res.base, st,
        lbw::return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped),
        res.base.iterations);

    return res;
}
} // namespace lbw
