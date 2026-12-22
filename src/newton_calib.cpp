#include "newton_calib.hpp"
#include "leafblower.h"
#include "calib_dispatch.hpp"
#include "calib_linalg.hpp"
#include "cell_table.hpp"
#include "lbw_math.hpp"
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>
#include <vector>

namespace lbw {

/// min KL(x || d) subject to S(x) = n T, sum x = n, lo <= x <= hi, by Newton steps on its dual in
/// lambda (one coordinate per category): x(lambda) = the KL projection of d exp(A' lambda) onto the
/// box at total n. A missing row has no coordinate; the total n fixes the missing mass.
/// When no x meets the targets, the dual has no maximum. The damping has the weights of the
/// first-order conditions of the margin KL, so the steps then lower the margin KL inside the box
/// (measured, not proved); the tangent bound below proves how much room is left.
NewtonCalibResult newton_calibrate(CalibState& st) {
    constexpr double kDamp0 = 1e-2;     // damping at the start
    constexpr double kMove  = 10.0;     // largest change of the range of A' lambda in one step
    constexpr double kGap   = 1e-2;     // stop: no fit in the box has a margin KL more than 1% lower
    constexpr int    kIdle  = 10;       // with missing rows: see the stop
    constexpr double kTiny  = std::numeric_limits<double>::denorm_min();
    NewtonCalibResult res;
    res.base.status = RK_ERR_NOCONV;
    CellTable ct;
    std::vector<double> D, L, U;
    std::vector<int> off;
    double hi_eff = 0.0;
    int nc = 0;
    if (solver_setup_ct(st, ct, D, hi_eff, L, U, off, nc, res) != RK_OK) return res;
    off.push_back(nc);
    const int M = ct.M_cell, K = st.K;
    const double n_d = st.n;
    const size_t nn = nc;
    std::vector<double> T;
    const std::vector<char>& has_na = ct.has_na;
    for (int k = 0; k < K; k++) {
        T.insert(T.end(), st.targets[k], st.targets[k] + st.cat_counts[k]);
    }

    // Units of the box: the cells, or the rows when a row bound acts inside a cell (unit mode, and
    // the rows of some cell differ in design weight; equal rows of a cell always get equal weights).
    std::vector<double> top_d(M, 0.0);
    bool unit = false;
    if (st.bounds_mode == RK_BOUNDS_UNIT) {
        for (int i = 0; i < st.n; i++) top_d[ct.cell_of[i]] = std::max(top_d[ct.cell_of[i]], st.weights[i]);
        for (int i = 0; i < st.n && !unit; i++) unit = st.weights[i] != top_d[ct.cell_of[i]];
    }
    const int m = unit ? st.n : M;
    if (!unit) top_d = D;
    std::vector<double> d(m), lo(L), hi(U);
    if (unit) {
        lo.assign(m, st.min_weight);
        hi.assign(m, hi_eff);
        for (int i = 0; i < m; i++) if (!row_has_support(st.weights[i])) hi[i] = st.min_weight;
    }
    // d_i = share_i exp(base_c): the exponential covers the whole range of a start weight. A
    // supported unit keeps a positive share, because the projection gives 0 no capacity.
    std::vector<double> base(M);
    for (int i = 0; i < m; i++) {
        const double w = unit ? st.weights[i] : D[i];
        d[i] = row_has_support(w) ? std::max(w / top_d[unit ? ct.cell_of[i] : i], kTiny) : 0.0;
    }
    for (int c = 0; c < M; c++) base[c] = top_d[c] > 0.0 ? std::log(top_d[c]) : 0.0;

    auto to_cells = [&](const std::vector<double>& a, std::vector<double>& out) {
        std::fill(out.begin(), out.end(), 0.0);
        for (int k = 0; k < K; k++) {
            const int* g = ct.g_per_cell[k].data();
            const double* ak = a.data() + off[k];
            double* p = out.data();
            for (int c = 0; c < M; c++) p[c] += g[c] >= 0 ? ak[g[c]] : 0.0;
        }
    };
    auto sum_cells = [&](const std::vector<double>& y, std::vector<double>& Y) {
        if (!unit) { Y = y; return; }
        std::fill(Y.begin(), Y.end(), 0.0);
        for (int i = 0; i < m; i++) Y[ct.cell_of[i]] += y[i];
    };

    // rest_a = the sum of the other entries of the margin of a, missing part (v[nc + k]) included.
    auto outside = [&](const std::vector<double>& v, std::vector<double>& rest) {
        for (int k = 0; k < K; k++) {
            double r = v[nc + k];
            for (int a = off[k]; a < off[k + 1]; a++) { rest[a] = r; r += v[a]; }
            r = 0.0;
            for (int a = off[k + 1]; a-- > off[k];) { rest[a] += r; r += v[a]; }
        }
    };

    struct Point { std::vector<double> x, X; double nu = 0.0; };  // units, cells, log multiplier
    std::vector<double> lam(nc, 0.0), trial(nc), dl(nc), G(nc), f(nc + K), P(nc), f_rest(nc), sc(nc), H(nn * nn), mult(nc), var(nc);
    std::vector<double> u(M), e(M), s(M), F(M), v(m), y(m);
    std::vector<int> idx(m);
    double g = 1.0;  // multiplier of the last projection: x = clamp(g v, lo, hi)
    // nu0 = the expected log multiplier.
    auto project = [&](const std::vector<double>& l, double nu0, Point& p) {
        mult = l;
        row_multipliers(st, ct, off.data(), mult.data());
        to_cells(mult, u);
        for (int c = 0; c < M; c++) u[c] += nu0 + base[c];
        bulk_exp_clipped(u.data(), e.data(), M, 700.0);
        for (int i = 0; i < m; i++) v[i] = d[i] > 0.0 ? std::max(d[i] * e[unit ? ct.cell_of[i] : i], kTiny) : 0.0;
        double g0 = 1.0;
        kl_box_project_all(v.data(), 1.0, p.x.data(), idx.data(), m, n_d, lo.data(), hi.data(), g0, nullptr, &g);
        g = std::clamp(g, DBL_MIN, DBL_MAX);
        p.nu = nu0 + std::log(g);
        sum_cells(p.x, p.X);
    };
    Point p, q;
    p.x.resize(m); p.X.resize(M); q = p;
    project(lam, 0.0, p);
    BestExit be(st, ct, D, &p.X);
    be.X_prev = p.X;
    // The step reads the shares of the last score, the ones that the exit reports.
    const double* S = be.bucket.data();
    const double tol = convergence_abs_tol(st.convergence_cfg, st.tol_abs);
    const double level = kl_rounding_level(CalibMetric::MARGINAL_KL, st.n, K);
    const double step_level = kl_rounding_level(CalibMetric::KL, st.n, K);
    const bool any_na = std::count(has_na.begin(), has_na.end(), 1) > 0;
    double kl_ref = std::numeric_limits<double>::infinity();
    // With missing rows the KL can stay flat while a category that is too heavy falls to the level of a
    // light one. A Newton step lowers its log mass by about 1, so the run gets one more step for each
    // unit of the log range of the design masses.
    double b_min = DBL_MAX, b_max = -DBL_MAX;
    for (int c = 0; c < M; c++) if (D[c] > 0.0) { b_min = std::min(b_min, base[c]); b_max = std::max(b_max, base[c]); }
    const int patience = 5 * kIdle + static_cast<int>(b_max - b_min);
    int idle = 0;
    double mu = kDamp0;
    int step = 0;
    bool failed = false;
    while (!(be.best.best_metric < tol && be.cm.errRp < st.tol_abs) && step < st.inner_max_iter) {
        for (int k = 0; k < K; k++) {
            const double tot = margin_total(ct, k, S + off[k], st.cat_counts[k], n_d);
            for (int a = off[k]; a < off[k + 1]; a++) {
                G[a] = std::fma(-T[a], tot, S[a]) / n_d;
                P[a] = std::max(mu * (S[a] / n_d + kMetricEps * (tot / n_d)), kTiny);  // the damping
            }
        }
        for (int i = 0; i < m; i++) y[i] = p.x[i] > lo[i] && p.x[i] < hi[i] ? p.x[i] / n_d : 0.0;
        sum_cells(y, F);  // the free mass
        double W = 0.0;
        for (int c = 0; c < M; c++) W += F[c];

        // The tangent of the convex margin KL: no weights in the box at total n have a margin KL below
        // KL - gap. Any multiplier gives a valid bound; the lower of two is used. In a margin with
        // missing rows it bounds D(y) / D KL_k(y), D = the present one: convex in y, and 0 only at the
        // targets. With s_j the slope of kl_bin in the share j, the slope of that term is
        // s_j - sum p_i s_i + KL_k = s_j + KL_k + kMetricEps sum_{t_i > 0} s_i.
        margin_kl_slope(st, ct, off.data(), S, n_d, true, dl.data(), s.data());
        const double gap = tangent_gap(M, s.data(), p.X.data(), F.data(), L.data(), U.data(), n_d);
        // l1_weight measures steps, not fit: it needs a first step, and an exact fit does not end it.
        // With missing rows the bound is not one of the KL, so it cannot end the loop alone; gap < KL
        // still proves that no weights meet the targets. The loop then stops when the KL stays within
        // 1% of its best for kIdle steps, without that proof for `patience` steps.
        if (be.cm.marginal_kl < (1.0 - kGap) * kl_ref) { kl_ref = be.cm.marginal_kl; idle = 0; } else idle++;
        const bool stop = any_na ? idle >= (gap < be.cm.marginal_kl ? kIdle : patience)
                                 : gap <= kGap * be.cm.marginal_kl;
        if ((be.cm.marginal_kl < level ? !be.l1 : stop) &&
            std::isfinite(be.best.best_metric)) break;

        // Hessian: covariance of the categories over the free mass, damped, with a unit diagonal. The
        // damping P of a category is mu times its smoothed mass, the weight that margin_kl_slope gives
        // it: relative to the total of its margin, so a light margin has light damping. Its row in a
        // margin with missing rows is S_j - t_j D, and normal_rows gives the covariance of these rows.
        // It stays positive, so that a category whose mass is all at a bound still gets a step.
        // f (1 - f / W) = f f_rest / W, with f_rest = the free mass outside the category.
        if (const int rc = compute_normal_equations(ct, F.data(), H.data(), off.data(), K, nn); rc != RK_OK) {
            res.base.status = rc;
            return res;
        }
        aggregate_all_margins(st, ct, F.data(), f.data(), f.data() + nc);
        outside(f, f_rest);
        normal_rows(st, ct, off.data(), H.data(), nn, f.data(), var.data(), W);
        for (int k = 0; k < K; k++) for (int a = off[k]; a < off[k + 1]; a++)
            sc[a] = 1.0 / std::sqrt((has_na[k] ? var[a] : W > 0.0 ? f[a] * (f_rest[a] / W) : 0.0) + st.ridge_lambda + P[a]);
        for (int k = 0; k < K; k++) for (int a = off[k]; a < off[k + 1]; a++) {
            double* Ha = H.data() + a * nn;
            const double fa = W > 0.0 ? f[a] / W : 0.0;
            Ha[a] = 1.0;
            for (int b = a + 1; b < off[k + 1]; b++) Ha[b] = (has_na[k] ? Ha[b] - fa * f[b] : -(fa * f[b])) * sc[a] * sc[b];
            for (int b = off[k + 1]; b < nc; b++) Ha[b] = (Ha[b] - fa * f[b]) * sc[a] * sc[b];
            dl[a] = G[a] * sc[a];
        }
        step++;
        if (cholesky_factor_shifted(H.data(), nn) != RK_OK) { failed = true; break; }
        cholesky_solve(H.data(), nn, dl.data());
        double gd = 0.0, s_min = DBL_MAX, s_max = -DBL_MAX;
        for (int a = 0; a < nc; a++) { dl[a] *= sc[a]; gd += G[a] * dl[a]; }
        to_cells(dl, s);
        for (int c = 0; c < M; c++) if (D[c] > 0.0) { s_min = std::min(s_min, s[c]); s_max = std::max(s_max, s[c]); }
        if (!std::isfinite(gd) || !std::isfinite(s_max - s_min)) { failed = true; break; }

        double al = std::min(1.0, kMove / (s_max - s_min)), B = 0.0;
        bool accepted = false;
        for (int ls = 0; ls < 40 && !accepted; ls++) {
            if (ls > 0) al *= 0.5;
            for (int a = 0; a < nc; a++) trial[a] = lam[a] - al * dl[a];
            project(trial, p.nu, q);
            // Bregman distance of the dual: its decrease is al gd - B, and every term of B is >= 0.
            B = 0.0;
            for (int i = 0; i < m; i++) {
                const double x0 = p.x[i], x1 = q.x[i], dx = x1 - x0;
                if (dx == 0.0) continue;
                const double r = dx / x0;
                if (r > -0.29 && r < 0.41) B += x0 * x_minus_log1p(r);
                else B += dx - (x0 > 0.0 ? x0 * (std::log(std::max(x1, kTiny)) - std::log(x0)) : 0.0);
                if ((x1 >= hi[i] || x1 <= lo[i]) && x1 > 0.0 && v[i] > 0.0) {
                    const double z = g * v[i] / x1;  // the mass before the box over the bound
                    B += dx * (std::isnormal(z) ? std::log(z) : std::log(g) + std::log(v[i]) - std::log(x1));
                }
            }
            // With missing rows a step can fit a light margin while the rounding of the heavy rows alone
            // gives B / n up to about the KL rounding level: a B below it cannot refuse the step.
            accepted = B / n_d <= (1.0 - 1e-4) * al * gd || (any_na && B / n_d <= step_level);
        }
        if (!accepted) { failed = !std::isfinite(B); break; }
        lam = trial;
        std::swap(p, q);
        be.offer(p.X, step);
        mu *= al == 1.0 ? 1.0 / 3.0 : std::min(1.0 / al, 10.0);
    }
    res.lm_mu_final = mu;
    res.base.iterations = step;
    if (be.best.best_metric < tol) mark_converged(res, st.convergence_cfg, step, st.tol_abs);
    else if (!failed) res.base.status = unmet_status(step, st);
    regate_on_selected_metric(res.base, st, return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped), step);
    return res;
}

} // namespace lbw
