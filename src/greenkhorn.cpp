#include "lbw_config.h"
#include "greenkhorn.hpp"
#include "calib_dispatch.hpp"
#include "calib_validate.hpp"
#include "cell_table.hpp"
#include "sraa.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>

namespace lbw {

GreenkornResult greenkhorn_solve(CalibState& st) {
    GreenkornResult res;
    res.base.status = RK_ERR_NOCONV;

    CellTable ct;
    std::vector<double> X_init;
    double hi_eff;
    std::vector<double> L_cell, U_cell;
    std::vector<int> cat_offset;
    int n_cats_total;
    if (lbw::solver_setup_ct(st, ct, X_init, hi_eff, L_cell, U_cell,
                              cat_offset, n_cats_total, res) != RK_OK)
        return res;

    const int M = ct.M_cell;
    const int K = st.K;

    // Build cells_per_cat[k][j] = list of cell indices in bucket (k,j)
    auto cells_per_cat = lbw::build_cells_per_cat(ct, K, st.cat_counts);

    // GH1-N2: the state is lam, one log factor per category and one for the total (its last
    // entry). Z = D * exp(sum of the factors of the cell) is the uncapped mass, X the mass in the
    // box. Every step starts from Z, so a cell that leaves its bound keeps its factor, and the
    // solution does not depend on the order of the steps.
    // No solution can hold mass in a category with target 0, and no cell can hold more than n.
    const double n_mass = static_cast<double>(st.n);
    constexpr double kNoMass = -std::numeric_limits<double>::infinity();
    std::vector<double> log_D(M);
    for (int c = 0; c < M; c++) {
        log_D[c]  = std::log(X_init[c]);  // kNoMass without design mass
        U_cell[c] = std::min(U_cell[c], n_mass);
    }
    for (int k = 0; k < K; k++)
        for (int j = 0; j < st.cat_counts[k]; j++)
            if (st.targets[k][j] == 0.0)
                for (int c : cells_per_cat[k][j]) {
                    log_D[c]  = kNoMass;
                    U_cell[c] = L_cell[c];
                }
    std::vector<double> lam(n_cats_total + 1, 0.0), Z(M), X(M);

    // GH1-F23: `be` holds the result, on the selected metric. The candidates are the steps 1 to
    // 10 and every 10th step; with accelerate, every evaluation. shortcut: a better step between
    // two multiples of 10 is not seen; scoring each step costs about 20% more run time.
    BestExit be(st, ct, X_init);

    // The margin KL of X per margin, for the greedy pick.
    double W = 0.0;
    std::vector<double> S(n_cats_total), na(K), margin_kl(K);
    const auto refresh = [&] {
        lbw::aggregate_all_margins(st, ct, X.data(), S.data(), na.data());
        W = std::accumulate(S.begin(), S.begin() + st.cat_counts[0], na[0]);
        for (int k = 0; k < K; k++) {
            margin_kl[k] = lbw::kl_bin(na[k], W, 0.0);
            for (int j = 0; j < st.cat_counts[k]; j++)
                margin_kl[k] += lbw::kl_bin(S[cat_offset[k] + j], W, st.targets[k][j]);
        }
    };
    // Z from lam. A Z out of [e^-690, e^690] is held at the end of that range, so that a
    // tiny start weight keeps its support. lam is exact, so Z is then formed again after every
    // step (`held`), and no factor is lost; otherwise a step multiplies Z.
    constexpr double kLogRange = 690.0;
    const double z_max = std::exp(kLogRange), z_min = 1.0 / z_max;
    bool held = false;
    std::vector<double> log_Z(M);
    const auto load_Z = [&] {
        for (int c = 0; c < M; c++) log_Z[c] = log_D[c] + lam[n_cats_total];
        for (int k = 0; k < K; k++) {
            const double* f = lam.data() + cat_offset[k];
            for (int c = 0; c < M; c++) {
                const int g = ct.g_per_cell[k][c];
                if (g >= 0 && g < st.cat_counts[k]) log_Z[c] += f[g];
            }
        }
        lbw::bulk_exp_clipped(log_Z.data(), Z.data(), M, kLogRange);
        held = false;
        for (int c = 0; c < M; c++) {
            if (log_D[c] == kNoMass) Z[c] = 0.0;
            else held |= std::fabs(log_Z[c]) > kLogRange;
        }
    };
    const auto rebuild = [&] {
        load_Z();
        for (int c = 0; c < M; c++) X[c] = std::clamp(Z[c], L_cell[c], U_cell[c]);
        refresh();
    };
    rebuild();

    const auto scale_Z = [&](int c, double m) {
        Z[c] *= m;
        held |= log_D[c] != kNoMass && !(Z[c] >= z_min && Z[c] <= z_max);
    };
    // Exact step on one category: X = clamp(m Z) with sum T, then Z *= m.
    std::vector<int> idx(M);
    std::vector<double> z(M), x(M), l(M), u(M);  // the cells of one category, side by side
    const auto project = [&](const std::vector<int>& cells, double T, double& log_f) {
        if (T == 0.0) return;  // the cells stay at the lower bound
        double sum = 0.0;
        for (int c : cells) sum += Z[c];
        double m = T / sum;
        bool inside = std::isfinite(m) && m > 0.0;
        for (std::size_t t = 0; t < cells.size() && inside; t++) {
            const int c = cells[t];
            X[c] = m * Z[c];
            inside = X[c] >= L_cell[c] && X[c] <= U_cell[c];
        }
        if (!inside) {
            const std::size_t nc = cells.size();
            for (std::size_t t = 0; t < nc; t++) {
                z[t] = Z[cells[t]];
                l[t] = L_cell[cells[t]];
                u[t] = U_cell[cells[t]];
            }
            double g = 1.0;
            lbw::kl_box_project_all(z.data(), 1.0, x.data(), idx.data(), static_cast<int>(nc), T,
                                    l.data(), u.data(), g, nullptr, &m);
            for (std::size_t t = 0; t < nc; t++) X[cells[t]] = x[t];
        }
        for (int c : cells) scale_Z(c, m);
        log_f += std::log(m);
    };
    // One step: the margin with the largest KL goes to its targets, then the total to n when a
    // bound or an NA row kept it off n.
    double g_total = 1.0;
    const auto greenkhorn_step = [&] {
        const int k = static_cast<int>(
            std::max_element(margin_kl.begin(), margin_kl.end()) - margin_kl.begin());
        for (int j = 0; j < st.cat_counts[k]; j++)
            project(cells_per_cat[k][j], st.targets[k][j] * n_mass, lam[cat_offset[k] + j]);
        if (held) rebuild(); else refresh();
        if (!held && std::fabs(W - n_mass) <= 1e-12 * n_mass) return;
        double m = 1.0;
        lbw::kl_box_project_all(Z.data(), 1.0, X.data(), idx.data(), M, n_mass,
                                L_cell.data(), U_cell.data(), g_total, nullptr, &m);
        for (int c = 0; c < M; c++) scale_Z(c, m);
        lam[n_cats_total] += std::log(m);
        if (held) load_Z();  // X stays the projection: its total is n
        refresh();
    };

    // accelerate: SRAA on lam. F(lam) = K greedy steps from lam. Without a solution the factors
    // grow, and an unbounded extrapolation takes them to 1e15, where rounding hides a step. So an
    // extrapolated factor stays within the range of Z.
    bool accel = st.accelerate;
    lbw::SRAAState sraa;
    std::vector<double> lam_lo, lam_hi;
    if (accel) {
        sraa.init(n_cats_total + 1, lbw::kSRAAm);
        lam_lo.assign(lam.size(), -kLogRange);
        lam_hi.assign(lam.size(), kLogRange);
    }
    int n_evals = 0;
    auto f_eval = [&](std::vector<double>& v) -> double {
        std::swap(lam, v);
        rebuild();
        for (int i = 0; i < K; i++) greenkhorn_step();
        be.offer(X, ++n_evals);
        std::swap(lam, v);
        return lbw::select_metric(be.metric, be.cm);
    };

    constexpr int kErrCheckInterval = 10;
    const double tol = lbw::convergence_abs_tol(st.convergence_cfg, st.tol_abs);
    double prev_metric = std::numeric_limits<double>::infinity(), prev_best = prev_metric;
    int& steps = res.base.iterations;  // greedy steps; with accelerate, evaluations of F
    bool last_steps = false;
    for (int iter = 1; steps < st.inner_max_iter; iter++) {
        // An evaluation is K steps, so the accelerated loop checks at every history window.
        const bool check = iter % (accel ? lbw::kSRAAm : kErrCheckInterval) == 0;
        if (accel) {
            sraa.F_cur = lam;
            steps += lbw::sraa_step(f_eval, lam, lam_lo, lam_hi, sraa,
                                    st.inner_max_iter - steps).f_evals;
        } else {
            greenkhorn_step();
            ++steps;
            if (iter <= kErrCheckInterval || check) be.offer(X, steps);
        }
        if (!check && steps < st.inner_max_iter) continue;
        if (accel) rebuild();  // the last evaluation can be a rejected trial
        if (accel || !check) be.score(X);
        // Stop on success, or when the factors prove that the targets are out of reach. The plain
        // loop also waits until the best fit is flat: on 16 large problems that gives an 8% lower KL
        // and is still faster than before GH1-N2. With accelerate the wait costs 2.7 times the time
        // for 2%, so the proof is enough. A flat fit alone is no reason, as in logit.
        const bool met  = lbw::check_convergence(st, be.cm, prev_metric);
        const bool flat = !(be.best.best_metric < prev_best * (1.0 - 1e-6));
        prev_best = be.best.best_metric;
        if (!met && !last_steps &&
            !((accel || flat) && lbw::proven_out_of_reach(st, ct, cat_offset, lam, L_cell, U_cell))) continue;
        if (met || be.best.best_metric < tol)
            lbw::mark_converged(res, st.convergence_cfg, steps, st.tol_abs);
        if (!accel || be.best.best_metric < tol) break;
        // The accelerated run ends without a fit: the first plain steps from the start weights are
        // candidates too, so it does not end at a worse fit than they do.
        accel = false;
        last_steps = true;
        res.base.status = RK_ERR_NOCONV;
        std::fill(lam.begin(), lam.end(), 0.0);
        rebuild();
        iter = 0;
    }

    const double selected_ret =
        lbw::return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped);
    // GH1-F14: 4 when the step counter is spent, 5 when the proof ended the run before that.
    if (res.base.status == RK_ERR_NOCONV) res.base.status = lbw::unmet_status(res.base.iterations, st);
    if (res.base.status == RK_ERR_BUDGET) {
        std::snprintf(res.message, sizeof(res.message),
            "greenkhorn: budget exhausted after %d steps; best err=%.4e",
            res.base.iterations, res.base.best_error);
    }
    // Status 0 only when the selected metric on the returned weights meets its tolerance.
    lbw::regate_on_selected_metric(res.base, st, selected_ret, res.base.iterations);

    return res;
}

} // namespace lbw
