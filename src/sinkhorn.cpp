#include "sinkhorn.hpp"
#include "lbw_math.hpp"
#include "calib_dispatch.hpp"
#include "calib_validate.hpp"
#include "leafblower.h"
#include <cfloat>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <limits>

namespace lbw {

SinkhornResult sinkhorn_solve(CalibState& st) {
    static constexpr int    kErrCheckInterval = 10;
    static const double     kQmax             = std::exp(30.0);  // ≈1e13 >> max practical weight ratio

    SinkhornResult res;
    res.base.status               = RK_ERR_NOCONV;
    res.base.convergence_rule     = 0;    // sinkhorn: no improvement criterion
    // CR-C10 (kxna.10): report the tolerance that actually governs the run on EVERY
    // exit path (STALL/BUDGET/INFEAS), not a hardcoded 0.001. Precedence mirrors
    // check_convergence (used at the convergence check below): pct_tol, else
    // absolute_tol, else the st.tol_abs fallback. mark_converged overwrites this on OK.
    res.base.convergence_tol      = st.convergence_cfg.pct_tol > 0.0
                                        ? st.convergence_cfg.pct_tol
                                        : (st.convergence_cfg.absolute_tol > 0.0
                                               ? st.convergence_cfg.absolute_tol
                                               : st.tol_abs);
    res.base.convergence_solver_objective = std::numeric_limits<double>::infinity();

    CellTable ct;
    std::vector<double> X_init;
    double hi_eff;
    std::vector<double> L_cell, U_cell;
    std::vector<int> cat_offset;
    int n_cats_total;
    if (lbw::solver_setup_ct(st, ct, X_init, hi_eff, L_cell, U_cell,
                              cat_offset, n_cats_total, res) != RK_OK)
        return res;
    RowBounds rows;  // shortcut: q holds at most kQmax, so a row lighter than 1 / kQmax of its cell counts as that heavy
    rows.build(ct, st.n, st.weights, st.min_weight, hi_eff, st.bounds_mode, L_cell, U_cell, 1.0 / kQmax);
    std::vector<double> X(X_init);  // working copy; X_init kept for obs-expansion

    // Dykstra correction of the capacity box: 1 on a free cell, above 1 at a cap, below 1 at a floor.
    // GH1-F17: 0, for the whole run, on a cell of a zero-target category.
    std::vector<double> q(ct.M_cell, 1.0);
    bool q_is_one = true;  // no cell was at a bound yet: the steps skip q, which costs up to 10%
    for (int k = 0; k < st.K; k++)
        for (int c = 0; c < ct.M_cell; c++) {
            const int j = ct.g_per_cell[k][c];
            if (j >= 0 && st.targets[k][j] == 0.0) { q[c] = 0.0; q_is_one = false; }
        }

    int max_cats = lbw::max_cats_count(st.K, st.cat_counts);

    // GH1-F23: the candidates are sweeps 1 to 10 and every 10th sweep. shortcut: a better sweep
    // between two multiples of 10 is not seen; scoring each sweep costs up to 11% more run time.
    BestExit be(st, ct, X_init);

    std::vector<double> bucket(max_cats);
    std::vector<double> scale(max_cats + 1);
    std::vector<double> r(n_cats_total, 0.0);  // the log factors of the last checked sweep
    std::vector<double> X_q(ct.M_cell), X_proj(ct.M_cell);
    std::vector<int> idx(ct.M_cell);  // scratch of the projection
    double g = 1.0;                   // its multiplier, the start of the next one
    std::vector<double> X_prev(X);
    double prev_metric_for_rule = std::numeric_limits<double>::infinity();

    for (int iter = 1; iter <= st.inner_max_iter; iter++) {
        res.base.iterations = iter;
        const bool candidate = iter <= kErrCheckInterval || iter % kErrCheckInterval == 0;
        const bool check = iter == 1 || iter % kErrCheckInterval == 0 || iter == st.inner_max_iter;
        if (candidate && be.l1) be.X_prev = X;  // the change of this one sweep

        if (check) std::fill(r.begin(), r.end(), 0.0);  // a skipped margin adds no factor
        // The start (entry scaling) and every projection have the total n.
        for (int k = 0; k < st.K; k++) {
            lbw::aggregate_to_margin(ct, X, k, st.cat_counts[k], bucket.data());
            std::fill(scale.begin(), scale.begin() + st.cat_counts[k], 1.0);
            NamedMass m{};
            m.c = st.n;
            if (ct.has_na[k]) {
                double na = 0.0;
                for (int c = 0; c < ct.M_cell; c++) if (ct.g_per_cell[k][c] < 0) na += X[c];
                if (!named_mass(st.targets[k], bucket.data(), st.cat_counts[k], na, st.n, m)) continue;
                for (int c = 0; c < ct.M_cell; c++) if (ct.g_per_cell[k][c] < 0) X[c] *= m.na_factor;
            }
            for (int j = 0; j < st.cat_counts[k]; j++) {
                if (!(bucket[j] > 0.0)) continue;
                // A ratio above DBL_MAX: this sweep takes a part of it, the next one the rest.
                double ratio = std::min(st.targets[k][j] * m.c / bucket[j], DBL_MAX);
                if (ratio <= 0.0) continue;  // target 0: the capacity step empties these cells
                scale[j] = ratio;
            }
            if (check) for (int j = 0; j < st.cat_counts[k]; j++) r[cat_offset[k] + j] = std::log(scale[j]);
            for (int c = 0; c < ct.M_cell; c++) {
                int g = ct.g_per_cell[k][c];
                if (g < 0 || g >= st.cat_counts[k]) continue;
                // A product below the smallest double would round to 0, and an empty cell never comes back.
                X[c] = X[c] > 0.0 ? std::max(X[c] * scale[g], DBL_TRUE_MIN) : 0.0;
            }
        }

        // Capacity step: the KL projection of X * q onto sum n within the cell box. The sum is n,
        // not the sweep's total, which drifts from n when a sweep loses mass. A zero-target cell
        // goes to its floor. Only when the other cells cannot hold n even at their caps do the
        // zero-target cells share the rest, in the shape of X, which fits the other margins.
        if (!q_is_one)
            for (int c = 0; c < ct.M_cell; c++) X_q[c] = X[c] * q[c];
        const double* in = q_is_one ? X.data() : X_q.data();
        double left = 0.0;
        if (rows.on) {
            rows.project(in, nullptr, ct.M_cell, static_cast<double>(st.n), X_proj.data(), g);
            left = st.n;
            for (int c = 0; c < ct.M_cell; c++) left -= X_proj[c];
        }
        // left > 0: every other row is on its cap. Zero-target cells then need only their box: they have no factor.
        if (!rows.on || left > 1e-9 * st.n)
            lbw::kl_box_project_all(in, 1.0, X_proj.data(), idx.data(), ct.M_cell,
                                    static_cast<double>(st.n), L_cell.data(), U_cell.data(), g,
                                    X.data());
        // Dykstra: the next projection starts from the point before this one, so q = input / output.
        // The factor g only sets the scale (it cancels in the projection) and gives q = 1 on a
        // free cell. A cell without input keeps its q.
        if (q_is_one) {
            double bound = 0.0;  // the cells on a bound (a free cell holds exactly g * in)
#pragma omp simd reduction(+:bound)
            for (int c = 0; c < ct.M_cell; c++) bound += (g * in[c] != X_proj[c]) ? 1.0 : 0.0;
            q_is_one = bound == 0.0;
        }
        if (!q_is_one) {
#pragma omp simd
            for (int c = 0; c < ct.M_cell; c++) {
                const double r = std::min(std::max(g * in[c] / X_proj[c], 1.0 / kQmax), kQmax);
                q[c] = (in[c] > 0.0 && X_proj[c] > 0.0) ? r : q[c];
            }
        }
        X.swap(X_proj);

        if (candidate) be.offer(X, iter);

        if (check) {
            // B10: recompute W after the capacity step — X mass may have shifted
            double W_current = 0.0;
            for (int c = 0; c < ct.M_cell; ++c) W_current += X[c];
            const double W = W_current;
            auto m = lbw::compute_cell_metrics(st, ct, X, W, bucket);

            double l1_sum = 0.0;
            for (int c = 0; c < ct.M_cell; c++)
                l1_sum += std::fabs(X[c] - X_prev[c]);
            m.l1 = l1_sum / static_cast<double>(st.n);

            res.base.l1_weight_change = m.l1;
            for (int c = 0; c < ct.M_cell; c++) X_prev[c] = X[c];

            if (lbw::check_convergence(st, m, prev_metric_for_rule, [&] {
                    return lbw::still_moving(st, ct, cat_offset, r, 1.0, L_cell, U_cell); })) {
                lbw::mark_converged(res, st.convergence_cfg, iter, st.tol_abs);
                break;
            }
        }
    }

    if (res.base.status == RK_ERR_NOCONV && res.base.iterations >= st.inner_max_iter)
        res.base.status = RK_ERR_BUDGET;

    // Status 0 only when the selected metric on the returned weights meets its tolerance.
    lbw::regate_on_selected_metric(res.base, st,
        lbw::return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped),
        res.base.iterations);
    return res;
}

} // namespace lbw
