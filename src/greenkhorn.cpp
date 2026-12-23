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
    RowBounds rows;
    rows.build(ct, st.n, st.weights, st.min_weight, hi_eff, st.bounds_mode, L_cell, U_cell);
    std::vector<double> lam(n_cats_total + 1, 0.0), Z(M), X(M);
    // A margin with missing rows: the log factor of its missing cells is sum_j t_j lam_j.
    std::vector<std::vector<int>> na_cells(K);
    std::vector<NamedRange> range(K);
    for (int k = 0; k < K; k++) {
        if (!ct.has_na[k]) continue;
        for (int c = 0; c < M; c++) if (ct.g_per_cell[k][c] < 0) na_cells[k].push_back(c);
        range[k] = named_range(st, ct, k, L_cell.data(), U_cell.data(), n_mass);
    }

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
            margin_kl[k] = 0.0;
            const double tot = lbw::margin_total(ct, k, S.data() + cat_offset[k], st.cat_counts[k], W);
            for (int j = 0; j < st.cat_counts[k]; j++)
                margin_kl[k] += lbw::kl_bin(S[cat_offset[k] + j], tot, st.targets[k][j]);
        }
    };
    // Z from lam. A Z out of [e^-690, e^690] is held at the end of that range, so that a
    // tiny start weight keeps its support. lam is exact, so Z is then formed again after every
    // step (`held`), and no factor is lost; otherwise a step multiplies Z.
    constexpr double kLogRange = 690.0;
    const double z_max = std::exp(kLogRange), z_min = 1.0 / z_max;
    bool held = false;
    std::vector<double> log_Z(M);
    // Adds the category factors of v to `out`, per cell.
    const auto add_factors = [&](const std::vector<double>& v, std::vector<double>& out) {
        for (int k = 0; k < K; k++) {
            const double* f = v.data() + cat_offset[k];
            for (int c = 0; c < M; c++) {
                const int g = ct.g_per_cell[k][c];
                if (g >= 0 && g < st.cat_counts[k]) out[c] += f[g];
            }
            if (!na_cells[k].empty()) {
                const double s = std::inner_product(f, f + st.cat_counts[k], st.targets[k], 0.0);
                for (int c : na_cells[k]) out[c] += s;
            }
        }
    };
    const auto load_Z = [&] {
        for (int c = 0; c < M; c++) log_Z[c] = log_D[c] + lam[n_cats_total];
        add_factors(lam, log_Z);
        lbw::bulk_exp_clipped(log_Z.data(), Z.data(), M, kLogRange);
        held = false;
        for (int c = 0; c < M; c++) {
            if (log_D[c] == kNoMass) Z[c] = 0.0;
            else held |= std::fabs(log_Z[c]) > kLogRange;
        }
    };
    const auto bounded = [&](int c, double v) { return rows.on ? rows.mass(c, v) : std::clamp(v, L_cell[c], U_cell[c]); };
    bool stale = false;  // X was formed from a held Z, so it can differ from the masses of lam
    const auto rebuild = [&] {
        load_Z();
        stale = false;
        for (int c = 0; c < M; c++) X[c] = bounded(c, Z[c]);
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
    // Returns m; Z keeps its values, so a second T can be tried.
    const auto project = [&](const std::vector<int>& cells, double T) {
        if (T == 0.0) return 1.0;  // the cells stay at the lower bound
        double sum = 0.0;
        for (int c : cells) sum += Z[c];
        double m = T / sum;
        bool inside = std::isfinite(m) && m > 0.0;
        for (std::size_t t = 0; t < cells.size() && inside; t++) {
            const int c = cells[t];
            X[c] = m * Z[c];
            inside = rows.on ? X[c] >= rows.in0[c] && X[c] <= rows.in1[c] : X[c] >= L_cell[c] && X[c] <= U_cell[c];
        }
        if (!inside) {
            const std::size_t nc = cells.size();
            for (std::size_t t = 0; t < nc; t++) {
                z[t] = Z[cells[t]];
                l[t] = L_cell[cells[t]];
                u[t] = U_cell[cells[t]];
            }
            double g = 1.0;
            if (rows.on) rows.project(z.data(), cells.data(), static_cast<int>(nc), T, x.data(), m);
            else lbw::kl_box_project_all(z.data(), 1.0, x.data(), idx.data(), static_cast<int>(nc), T,
                                         l.data(), u.data(), g, nullptr, &m);
            for (std::size_t t = 0; t < nc; t++) X[cells[t]] = x[t];
        }
        return m;
    };
    std::vector<double> mult(n_cats_total), below, above;
    // One step: the margin with the largest KL goes to its targets, then the total to n when a
    // bound or an NA row kept it off n.
    double g_total = 1.0;
    const auto greenkhorn_step = [&] {
        const int k = static_cast<int>(
            std::max_element(margin_kl.begin(), margin_kl.end()) - margin_kl.begin());
        double* f = lam.data() + cat_offset[k];
        const auto step = [&](double c, double& size) {
            double d = 0.0;
            for (int j = 0; j < st.cat_counts[k]; j++) {
                mult[j] = project(cells_per_cat[k][j], st.targets[k][j] * c);
                if (na_cells[k].empty()) continue;
                const double t = st.targets[k][j] * std::log(mult[j]);
                d += t;
                size += std::fabs(t);
            }
            return d;
        };
        double d = 0.0, unused = 0.0;
        int end = -1;  // the category that sets the end of the range at c, -1 for none
        if (na_cells[k].empty()) step(n_mass, unused);
        else {  // the missing cells keep their masses here (the total step moves them): m_na = 1
            const NamedRange& r = range[k];
            const double lo = std::log(r.lo), hi = std::log(r.hi);
            NamedMass nm{};
            named_mass(st.targets[k], S.data() + cat_offset[k], st.cat_counts[k], na[k], n_mass, nm);
            if (r.hi <= 0.0) d = step(std::exp(nm.log_c0), unused);  // no c in the box
            else {
                double d_below = 0.0, d_above = 0.0;
                const double u = named_root(lo, hi, nm.log_c0, [&](double u, double& size) {
                    const double d = step(u >= hi ? r.hi : u <= lo ? r.lo : std::exp(u), size);
                    if (d < 0.0) { d_below = d; below = mult; }
                    if (d > 0.0) { d_above = d; above = mult; }
                    return d;
                }, d);
                // GH1-F105: d jumps where all cells of a category sit on their bounds: a range of its
                // factor gives the same masses. The exact step is the point between both sides with
                // d = 0. X follows from the factors, so both agree where the sides are not yet equal.
                if (std::fabs(d) > 1e-9 && d_below < 0.0 && d_above > 0.0) {
                    const double share = d_below / (d_below - d_above);
                    for (int j = 0; j < st.cat_counts[k]; j++) {
                        const double b = std::log(below[j]);
                        mult[j] = std::exp(b + share * (std::log(above[j]) - b));
                        for (int c : cells_per_cat[k][j])
                            X[c] = bounded(c, mult[j] * Z[c]);
                    }
                    d = 0.0;
                }
                // The sign of d names the end: with a range of one point, u is at both.
                end = d < 0.0 && u >= hi ? r.at_hi : d > 0.0 && u <= lo ? r.at_lo : -1;
            }
        }
        for (int j = 0; j < st.cat_counts[k]; j++) {
            if (st.targets[k][j] == 0.0) continue;
            for (int c : cells_per_cat[k][j]) scale_Z(c, mult[j]);
            f[j] += std::log(mult[j]);
        }
        // At an end of the range the cells that set the end all sit on their bound: they take the rest
        // of d, their masses stay, and the factors stay a dual point.
        if (d != 0.0) {
            const double rest = end < 0 ? d : -d / st.targets[k][end];
            const double m = std::exp(rest);
            for (int c : end < 0 ? na_cells[k] : cells_per_cat[k][end]) {
                scale_Z(c, m);
                X[c] = bounded(c, Z[c]);  // the total step can be left out
            }
            if (end >= 0) f[end] += rest;
        }
        if (held) rebuild(); else refresh();
        if (!held && std::fabs(W - n_mass) <= 1e-12 * n_mass) return;
        double m = 1.0;
        if (rows.on) rows.project(Z.data(), nullptr, M, n_mass, X.data(), m);
        else lbw::kl_box_project_all(Z.data(), 1.0, X.data(), idx.data(), M, n_mass,
                                     L_cell.data(), U_cell.data(), g_total, nullptr, &m);
        for (int c = 0; c < M; c++) scale_Z(c, m);
        lam[n_cats_total] += std::log(m);
        if (held) { load_Z(); stale = true; }  // X stays the projection: its total is n
        refresh();
    };

    // accelerate: SRAA on lam. F(lam) = K greedy steps from lam. Without a solution the factors
    // grow, and an unbounded extrapolation takes them to 1e15, where rounding hides a step. So an
    // extrapolated factor stays within the range of Z. Plain steps have no such bound.
    bool accel = st.accelerate > 0;
    lbw::SRAAState sraa;
    std::vector<double> lam_lo, lam_hi;
    if (accel) {
        sraa.init(n_cats_total + 1, lbw::kSRAAm);
        lam_lo.assign(lam.size(), -kLogRange);
        lam_hi.assign(lam.size(), kLogRange);
    }
    // GH1-F113: the greedy steps maximize the dual h of the capped problem, so a trial is kept only when
    // its h is above that of the plain step (`from`). The metric cannot judge this: it is flat while a
    // tiny cell grows, and a trial that undoes the plain steps then looks equal. With d = lam - from,
    //   h(lam) - h(from) = slope + sum_c gap_c,
    //   slope = d_total (n - W) + sum_kj d_kj (t_kj (n - na_k) - S_kj), the slope of h at lam along d,
    //   gap_c = the integral of clamp(e^s, L, U) - X_c over s, from the log mass at lam to that at `from`.
    // No gap_c is negative, because h is concave. Two values of h are never subtracted: near the
    // solution rounding would decide the sign.
    std::vector<double> log_L, log_U, d(accel ? lam.size() : 0);
    double log_D_max = 0.0;
    if (accel) {
        log_L.resize(M);
        log_U.resize(M);
        for (int c = 0; c < M; c++) {
            log_L[c] = std::log(L_cell[c]);
            log_U[c] = std::log(U_cell[c]);
            if (log_D[c] != kNoMass) log_D_max = std::max(log_D_max, std::fabs(log_D[c]));
        }
    }
    const auto dual_above = [&](const std::vector<double>& from) {
        if (stale) rebuild();
        for (std::size_t i = 0; i < d.size(); i++) d[i] = lam[i] - from[i];
        const double d_total = d[n_cats_total];
        double slope = d_total * (n_mass - W), size = std::fabs(d_total) * (n_mass + W);
        // They bound the sum of the factors of a cell, and of their changes.
        double reach = log_D_max + std::fabs(lam[n_cats_total]), d_reach = std::fabs(d_total);
        for (int k = 0; k < K; k++) {
            double f_max = 0.0, d_max = 0.0;
            for (int j = 0; j < st.cat_counts[k]; j++) {
                const int i = cat_offset[k] + j;
                const double t = st.targets[k][j];
                slope += d[i] * (t * (n_mass - na[k]) - S[i]);
                size += std::fabs(d[i]) * (t * (n_mass + na[k]) + S[i]);
                f_max = std::max(f_max, std::fabs(lam[i]));
                d_max = std::max(d_max, std::fabs(d[i]));
            }
            reach += f_max;
            d_reach += d_max;
        }
        // Rounding bound: a mass is the exp of a sum of factors, so its relative error is at most
        // eps, and so is that of every sum here. An error e of a log mass moves gap_c by at most
        // e d_reach max(X_c at lam, X_c at from).
        const double eps = std::numeric_limits<double>::epsilon() *
                           (M + n_cats_total + 8.0 + (K + n_cats_total) * (reach + d_reach));
        if (slope > eps * size) return true;  // the gaps only add to it

        // Per cell: z = the change of the log mass from `from` to lam. On the way back, r is the
        // part inside the box, which ends at the log mass b, and rest the part beyond that bound.
        std::vector<double>&r = z, &b = x, &rest = l, &X_from = u;
        if (!held) lbw::bulk_log(Z.data(), log_Z.data(), M);  // held: load_Z has just formed log_Z
        std::fill(z.begin(), z.end(), d_total);
        add_factors(d, z);
        for (int c = 0; c < M; c++) {
            const double E = log_Z[c], E_from = E - z[c];
            const double a = std::min(std::max(E, log_L[c]), log_U[c]);
            b[c] = std::min(std::max(E_from, log_L[c]), log_U[c]);
            rest[c] = E_from - b[c];
            r[c] = a == E && b[c] == E_from ? -z[c] : b[c] - a;
        }
        lbw::bulk_exp_clipped(b.data(), X_from.data(), M, kLogRange);
        double gain = slope, mass = 0.0;
        // With row bounds the loop below holds where the mass is Z at both ends; the pieces give the other cells.
        for (int c = 0; rows.on && c < M; c++) {
            if (log_D[c] == kNoMass) continue;
            const double z0 = Z[c], z1 = std::exp(std::min(b[c] + rest[c], 700.0));
            if (std::min(z0, z1) >= rows.in0[c] && std::max(z0, z1) <= rows.in1[c]) continue;
            const int p = rows.piece(c, z0);
            double rise = 0.0;
            rows.walk(p, rows.piece(c, z1), z0, z1 - z0, [&](int i, double a, double b, double len) {
                const double v = lbw::log_ratio(b, a);
                const double bend = std::fabs(v) < 0.5 ? lbw::exp_series2(v) * v * v : std::expm1(v) - v;
                gain += rise * v + rows.slope[i] * a * bend;
                rise += rows.slope[i] * len;
            });
            X_from[c] = rows.mass(c, z1);
            r[c] = rest[c] = 0.0;
        }
        for (int c = 0; c < M; c++) {
            // rise = X_from - X, bend = X (e^r - 1 - r); by series where the subtraction cancels.
            const double v = r[c];
            const double series = X[c] * lbw::exp_series2(v) * v * v;
            const bool small = std::fabs(v) < 0.5;
            const double rise = small ? X[c] * v + series : X_from[c] - X[c];
            const double bend = small ? series : rise - X[c] * v;
            const bool live = log_D[c] != kNoMass;
            gain += live ? bend + rise * rest[c] : 0.0;
            mass += live ? std::max(X[c], X_from[c]) : 0.0;
        }
        return gain > eps * (size + d_reach * mass);
    };
    int n_evals = 0;
    // The value that sraa_step compares: 0 for the plain step, 1 for a trial to reject.
    auto f_eval = [&](std::vector<double>& v) -> double {
        const bool trial = &v == &sraa.scratch;
        std::swap(lam, v);
        rebuild();
        for (int i = 0; i < K; i++) greenkhorn_step();
        be.offer(X, ++n_evals);
        const bool keep = !trial || dual_above(sraa.F_cur);
        std::swap(lam, v);
        return keep ? 0.0 : 1.0;
    };

    constexpr int kErrCheckInterval = 10;
    const double tol = lbw::convergence_abs_tol(st.convergence_cfg, st.tol_abs);
    double prev_metric = std::numeric_limits<double>::infinity();
    lbw::FlatFit fit_flat;
    int& steps = res.base.iterations;  // greedy steps; with accelerate, evaluations of F
    bool last_steps = false;
    // The category factors: their change since the last check. The factor of the total moves no two cells apart.
    std::vector<double> moved(n_cats_total), lam_check(n_cats_total, 0.0);
    for (int iter = 1; steps < st.inner_max_iter; iter++) {
        // An evaluation is K steps, so the accelerated loop checks at every history window.
        const bool check = iter % (accel ? lbw::kSRAAm : kErrCheckInterval) == 0;
        if (accel) {
            sraa.F_cur = lam;
            steps += lbw::sraa_step(f_eval, lam, lam_lo, lam_hi, sraa,
                                    st.inner_max_iter - steps);
        } else {
            greenkhorn_step();
            ++steps;
            if (iter <= kErrCheckInterval || check) be.offer(X, steps);
        }
        if (!check && steps < st.inner_max_iter) continue;
        if (accel) rebuild();  // the last evaluation can be a rejected trial
        if (accel || !check) be.score(X);
        // Stop on success, or when the factors prove that the targets are out of reach. The plain
        // loop also waits until the fit is flat: on 16 large problems that gives an 8% lower KL
        // and is still faster than before GH1-N2. With accelerate the wait costs 2.7 times the time
        // for 2%, so the proof is enough. A flat fit alone is no reason, as in logit.
        for (int i = 0; i < n_cats_total; i++) moved[i] = lam[i] - lam_check[i];
        std::copy(lam.begin(), lam.begin() + n_cats_total, lam_check.begin());
        const bool met  = lbw::check_convergence(st, be.cm, prev_metric, [&] {
            return lbw::still_moving(st, ct, cat_offset, moved,
                                     accel ? lbw::kSRAAm : double(kErrCheckInterval) / K, L_cell, U_cell); });
        const bool flat = fit_flat(be);
        const bool proof = !met && !last_steps && (accel || flat) &&
                           lbw::proven_out_of_reach(st, ct, cat_offset, lam, L_cell, U_cell);
        if (!met && !last_steps && !proof) continue;
        if (met || be.best.best_metric < tol)
            lbw::mark_converged(res, st.convergence_cfg, steps, st.tol_abs);
        if (!accel || be.best.best_metric < tol) break;
        // The accelerated run ends without a fit: the first plain steps from the start weights are
        // candidates too, so it does not end at a worse fit than they do.
        accel = false;
        last_steps = proof;  // without the proof the plain steps go on until the rule stops them
        prev_metric = std::numeric_limits<double>::infinity();
        fit_flat = {};
        std::fill(lam_check.begin(), lam_check.end(), 0.0);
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
