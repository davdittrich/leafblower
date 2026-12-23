#include "lbw_config.h"
#include "logit_calib.hpp"
#include "calib_dispatch.hpp"
#include "calib_linalg.hpp"
#include "cell_table.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <numeric>

namespace lbw {

LogitCalibResult logit_calibrate(CalibState& st) {
    LogitCalibResult res;
    // Logit defaults differ from CalibResult — override here to preserve existing behavior.
    res.base.status                       = RK_ERR_NOCONV;
    res.base.convergence_iter             = -1;
    res.base.convergence_solver_objective = std::numeric_limits<double>::infinity();
    res.base.best_iter                    = 1;

    // Input validation: logit with max_weight=Inf blows up
    if (!std::isfinite(st.max_weight) || st.max_weight <= 0.0) {
        res.base.status = RK_ERR_BADARG;
        std::snprintf(res.message, sizeof(res.message),
            "logit: max_weight must be finite and positive");
        return res;
    }
    if (st.min_weight >= st.max_weight) {
        res.base.status = RK_ERR_BADARG;
        std::snprintf(res.message, sizeof(res.message),
            "logit: min_weight (%.4g) >= max_weight (%.4g)",
            st.min_weight, st.max_weight);
        return res;
    }

    CellTable ct;
    std::vector<double> X_init;
    double hi_eff;
    std::vector<double> L_cell, U_cell;
    std::vector<int> cat_offset;
    int nct;
    if (lbw::solver_setup_ct(st, ct, X_init, hi_eff, L_cell, U_cell,
                              cat_offset, nct, res) != RK_OK)
        return res;

    const int M = ct.M_cell;
    const int K = st.K;

    // One row per category, and one for the total when every margin has missing rows (then no
    // margin fixes the total).
    const bool any_na = std::count(ct.has_na.begin(), ct.has_na.end(), 1) > 0;
    const bool total_row = std::count(ct.has_na.begin(), ct.has_na.end(), 1) == K;
    const int nr = nct + total_row;
    std::vector<double> mult(nr), e(nr);
    // cells_per_cat[k][j] = list of cell indices in bucket (k,j)
    auto cells_per_cat = lbw::build_cells_per_cat(ct, K, st.cat_counts);

    // The link w = L + (U - L) s(z), s(z) = 1 / (1 + exp(-z)), z = z0 + sum_k lambda[k, g_k], has the
    // design mass D at lambda = 0: exp(z0) = (D - L) / (U - D). Each slack is at least kEdge D, because
    // a design mass at or outside a bound has no finite z0. The logs are taken before the product:
    // kEdge D can round to 0. A cell with L = U keeps its mass at z0 = Inf.
    constexpr double kEdge = 1e-2;
    auto log_slack = [](double slack, double D) {
        return slack > kEdge * D ? std::log(slack) : std::log(kEdge) + std::log(D);
    };
    // Units of the link: the cells, or, when the row bounds act inside a cell, its groups of rows with equal design
    // weight. The groups are in the order of the cells, so a pass over them reads the memory in order.
    const bool rows = rows_differ(ct, st.n, st.weights, st.bounds_mode);
    const std::vector<double> design(st.weights, st.weights + st.n);
    std::vector<int> unit(rows ? st.n : 0), cell, size;  // the unit of a row; the cell and the row count of a unit
    std::vector<double> D(X_init), lo_u(L_cell), hi_u(U_cell);
    if (rows) {
        std::vector<int> put(M + 1, 0);
        std::vector<std::pair<double, int>> order(st.n);  // the design weight and the index of a row
        for (int c = 0; c < M; c++) put[c + 1] = put[c] + ct.n_per_cell[c];
        for (int i = 0; i < st.n; i++) order[put[ct.cell_of[i]]++] = {design[i], i};
        for (auto* v : {&D, &lo_u, &hi_u}) v->clear();
        for (int c = 0, b = 0; c < M; b = put[c++]) {
            std::sort(order.begin() + b, order.begin() + put[c]);
            for (int t = b; t < put[c]; t++) {
                const auto [d, i] = order[t];
                if (t == b || d != D.back()) { cell.push_back(c); size.push_back(0); D.push_back(d); }
                unit[i] = static_cast<int>(cell.size()) - 1;
                size.back()++;
            }
        }
        for (std::size_t u = 0; u < D.size(); u++) {
            lo_u.push_back(size[u] * st.min_weight);
            hi_u.push_back(size[u] * (row_has_support(D[u]) ? st.max_weight : st.min_weight));
            D[u] *= size[u];
        }
    }
    const int m = static_cast<int>(D.size());
    std::vector<double> z0(m, std::numeric_limits<double>::infinity());
    for (int i = 0; i < m; i++)
        if (hi_u[i] > lo_u[i]) z0[i] = log_slack(D[i] - lo_u[i], D[i]) - log_slack(hi_u[i] - D[i], D[i]);
    // Calls use(i, y, dy) for each unit: its weight y and dy = dw/dz. z per cell: with z0, or without it when a cell
    // has several units. In blocks that stay in the L1 cache.
    const auto link = [&](const std::vector<double>& z, auto&& use) {
        constexpr int kBlock = 512;
        double y[kBlock], dy[kBlock], neg[kBlock];
        for (int b = 0; b < m; b += kBlock) {
            const int len = std::min(kBlock, m - b);
            const double *l = lo_u.data() + b, *h = hi_u.data() + b;
            for (int i = 0; i < len; i++) neg[i] = -std::fabs(y[i] = rows ? z0[b + i] + z[cell[b + i]] : z[b + i]);
            if (rows) bulk_exp_clipped(neg, dy, len, 700.0);
            else for (int i = 0; i < len; i++) dy[i] = std::exp(neg[i]);
#pragma omp simd
            for (int i = 0; i < len; i++) {
                // The smaller of s and 1 - s comes from exp(-|z|), not from a difference.
                const double e = dy[i], hi = 1.0 / (1.0 + e), lo = e * hi, range = h[i] - l[i];
                y[i]  = l[i] + range * (y[i] < 0.0 ? lo : hi);
                dy[i] = range * lo * hi;
            }
            for (int i = 0; i < len; i++) use(b + i, y[i], dy[i]);
        }
    };

    // A dual point: one multiplier per category, and there z and w per cell, dw/dz, residuals T - A w.
    struct Point { std::vector<double> lambda, z, w, dw, b; };
    Point at{std::vector<double>(nr, 0.0), std::vector<double>(M), std::vector<double>(M),
             std::vector<double>(M), std::vector<double>(nr)};
    std::vector<double> N(static_cast<size_t>(nr) * nr);  // normal equations matrix
    BestExit be(st, ct, X_init);  // the start point and every Newton iterate are candidates

    const double tol = convergence_abs_tol(st.convergence_cfg, st.tol_abs);
    const char* failed = nullptr;  // the part of a step that failed numerically

    auto evaluate = [&](Point& p) {
        mult = p.lambda;
        row_multipliers(st, ct, cat_offset.data(), mult.data());
        for (int c = 0; c < M; c++) {
            double z = (rows ? 0.0 : z0[c]) + (total_row ? mult[nct] : 0.0);
            for (int k = 0; k < K; k++) {
                const int g = ct.g_per_cell[k][c];
                if (g >= 0 && g < st.cat_counts[k]) z += mult[cat_offset[k] + g];
            }
            p.z[c] = z;
        }
        if (rows) { std::fill(p.w.begin(), p.w.end(), 0.0); std::fill(p.dw.begin(), p.dw.end(), 0.0); }
        link(p.z, [&](int i, double y, double dy) {
            if (rows) { p.w[cell[i]] += y; p.dw[cell[i]] += dy; }
            else      { p.w[i] = y; p.dw[i] = dy; }
        });
        for (int k = 0; k < K; k++) {
            double* S = p.b.data() + cat_offset[k];
            for (int j = 0; j < st.cat_counts[k]; j++) {
                S[j] = 0.0;
                for (int c : cells_per_cat[k][j]) S[j] += p.w[c];
            }
            const double tot = margin_total(ct, k, S, st.cat_counts[k], static_cast<double>(st.n));
            for (int j = 0; j < st.cat_counts[k]; j++) S[j] = st.targets[k][j] * tot - S[j];
        }
        if (total_row) p.b[nct] = st.n - std::accumulate(p.w.begin(), p.w.end(), 0.0);
    };
    auto dot = [](const std::vector<double>& x, const std::vector<double>& y) {
        return std::inner_product(x.begin(), x.end(), y.begin(), 0.0);
    };

    auto norm = [](const std::vector<double>& x) {  // the squares of a residual below 1e-162 are 0
        double top = 0.0, s = 0.0;
        for (double v : x) top = std::max(top, std::fabs(v));
        if (top > 0.0) for (double v : x) s += (v / top) * (v / top);
        return top * std::sqrt(s);
    };

    // Newton on the concave dual F(lambda) = T'lambda - sum_c [L z + (U - L) log(1 + exp(z))]. Its
    // gradient is b and its Hessian is -N, N = A diag(dw/dz) A'.
    evaluate(at);
    Point trial = at;
    std::vector<double> best_z;  // of the best point of the link; empty while the start weights win
    if (be.offer(at.w, 0)) best_z = at.z;  // no Newton step yet
    std::vector<double> d(nr), J(nr);
    const double damp = any_na ? std::max(0.25, std::sqrt(2.0 * K + 1.0) / 33.0) : 0.25;
    double resid_sq = dot(at.b, at.b);
    for (int iter = 0; iter < st.inner_max_iter; iter++) {
        res.base.iterations = iter + 1;

        // (1) The step d from (N + eps I) d = b. eps = |b| / 4 keeps |d| <= 4, so no z moves by more
        // than 4 sqrt(K) <= 32, and eps goes to 0 with b. Without it, a run on targets out of reach
        // follows one ray and ends with a poor fit.
        if (compute_normal_equations(ct, at.dw.data(), N.data(), cat_offset.data(), K,
                                     static_cast<size_t>(nr)) != RK_OK) {
            failed = "normal equations";
            break;
        }
        if (any_na) {
            for (int a = 0; a < nct; a++) e[a] = N[static_cast<size_t>(a) * nr + a];
            normal_rows(st, ct, cat_offset.data(), N.data(), nr, e.data(), nullptr, 0.0);
            if (total_row) {
                for (int a = 0; a < nct; a++) N[static_cast<size_t>(a) * nr + nct] = N[static_cast<size_t>(nct) * nr + a] = e[a];
                N[static_cast<size_t>(nr) * nr - 1] = std::accumulate(at.dw.begin(), at.dw.end(), 0.0);
            }
        }
        // Unit diagonal: a light category keeps its digits next to a heavy one. A diagonal of 0 is an
        // empty row without a residual.
        const double eps = damp * norm(at.b);
        for (int a = 0; a < nr; a++) {
            const double diag = N[static_cast<size_t>(a) * nr + a] + eps;
            J[a] = diag > 0.0 ? 1.0 / std::sqrt(diag) : 0.0;
        }
        for (int a = 0; a < nr; a++) {
            double* Na = N.data() + static_cast<size_t>(a) * nr;
            Na[a] = 1.0;
            for (int b = a + 1; b < nr; b++)  // the larger factor first: a subnormal entry keeps its digits
                Na[b] = Na[b] * std::max(J[a], J[b]) * std::min(J[a], J[b]);
            d[a] = at.b[a] * J[a];
        }
        if (cholesky_factor_shifted(N.data(), static_cast<size_t>(nr)) != RK_OK) {
            failed = "Cholesky factorization";
            break;
        }
        cholesky_solve(N.data(), static_cast<size_t>(nr), d.data());
        for (int a = 0; a < nr; a++) d[a] *= J[a];

        // (2) Halve the step while the slope of F at its end, b_trial'd, is below -0.1 times the slope
        // at its start. dw/dz changes by at most the factor exp(|dz|) along the step, and a step that
        // passes raises F when no z moves by more than 33. The squared residual is no merit function:
        // near a bound N is almost singular and |b|^2 is flat far from the solution, where F still rises.
        const double slope = dot(at.b, d);
        for (double alpha = 1.0;; alpha *= 0.5) {
            for (int j = 0; j < nr; j++) trial.lambda[j] = at.lambda[j] + alpha * d[j];
            evaluate(trial);
            if (!(dot(trial.b, d) < -0.1 * slope)) break;  // also ends on NaN
        }
        const double trial_sq = dot(trial.b, trial.b);
        if (!std::isfinite(trial_sq)) {
            failed = "line search";
            break;
        }
        if (trial.z == at.z) break;  // the step is below the rounding of every z
        const bool flat = !(trial_sq < resid_sq * (1.0 - 1e-6));
        std::swap(at, trial);
        resid_sq = trial_sq;
        if (be.offer(at.w, iter + 1)) best_z = at.z;

        // (3) Stop on success (the test below the loop), or on a flat step (the squared residual does
        // not fall by 1e-6 of it) together with the proof that the targets are out of reach. Neither
        // alone is a reason: a solvable problem can have flat steps, and the fit still improves after
        // the proof.
        if (be.best.best_metric < tol) break;
        if (flat && proven_out_of_reach(st, ct, cat_offset, at.b, L_cell, U_cell)) break;
    }

    if (be.best.best_metric < tol) {
        mark_converged(res, res.base.iterations);
    } else if (failed) {
        std::snprintf(res.message, sizeof(res.message), "%s, %s at step %d", kLogitFailTag, failed,
                      res.base.iterations);
    } else {
        res.base.status = unmet_status(res.base.iterations, st);
        std::snprintf(res.message, sizeof(res.message),
            "logit: stopped after %d Newton steps, tolerance not met", res.base.iterations);
    }

    if (rows && !best_z.empty()) {  // the exit then keeps the shares that the link gives the rows of a cell
        std::vector<double> y(m);
        link(best_z, [&](int i, double v, double) { y[i] = v; });
        std::fill(X_init.begin(), X_init.end(), 0.0);
        for (int i = 0; i < st.n; i++) {  // a row with design weight 0 stays 0 here: the exit then holds it at min_weight
            const int u = unit[i];
            X_init[cell[u]] += st.weights[i] = row_has_support(D[u]) ? y[u] / size[u] : 0.0;
        }
    }
    const double returned = lbw::return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped, false);

    std::vector<double> w_ret(m, 0.0);  // the returned weights of the units
    for (int i = 0; i < st.n; i++) w_ret[rows ? unit[i] : ct.cell_of[i]] += st.weights[i];

    // The distance the solver minimizes, on the returned weights, with a = w - L, b = U - w and
    // a0, b0 their values at z0: sum_c a log(a / a0) + b log(b / b0). Because a + b = a0 + b0 it is a
    // sum of two weight_kl_terms, each >= 0; 0 at the design point. x is the slack that is smaller at z0.
    double solver_obj = 0.0;
    for (int c = 0; c < m; c++) {
        const double range = hi_u[c] - lo_u[c];
        if (!(range > 0.0)) continue;  // L == U: the mass is fixed
        const double e = std::exp(-std::fabs(z0[c])), hi = 1.0 / (1.0 + e), x0 = range * (e * hi);
        const double x = std::clamp(z0[c] < 0.0 ? w_ret[c] - lo_u[c] : hi_u[c] - w_ret[c], 0.0, range);
        solver_obj += weight_kl_term(range - x, range * hi, x - x0);
        // Where exp(-|z0|) underflows, log x0 = log(range) - |z0|.
        solver_obj += x == 0.0 || (std::isnormal(e) && std::isnormal(x0))
                    ? weight_kl_term(x, x0, x0 - x)
                    : x * (std::log(x) - std::log(range) + std::fabs(z0[c])) - x + x0;
    }
    res.base.convergence_solver_objective = solver_obj;

    // eb79.20: l1_weight_change = Σ_i|Δw|/n (leafblower.h:133), obs-level calibrated −
    // input design weight. Both vectors are length st.n (obs-level) regardless of
    // bounds_mode, so the n denominator is st.n unambiguously.
    double l1_wc = 0.0;
    for (int i = 0; i < st.n; i++)
        l1_wc += std::fabs(st.weights[i] - design[i]);
    res.base.l1_weight_change = l1_wc / static_cast<double>(st.n);

    regate_on_selected_metric(res.base, st, returned, res.base.iterations);
    return res;
}

} // namespace lbw
