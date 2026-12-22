#include "chebyshev.hpp"
#include "calib_linalg.hpp"
#include "calib_dispatch.hpp"
#include "leafblower.h"
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <limits>

namespace lbw {

// min delta  s.t.  |A x - t| <= delta,  l <= x <= u,  sum x = 1,  in shares of n.
// Mehrotra's predictor-corrector (SIAM J. Optim. 2, 1992). Pairs (slack, multiplier):
//   (x - l, zl), (u - x, zh), (delta - r, p), (delta + r, q) with r = A x - t; nu belongs to sum x = 1.
// Newton for the margins, with D = 1 / (zl/sl + zh/sh) and Pi = 1 / (p/su + q/sd), both diagonal:
//   K dl = rhs,  K = A D A' - e e' / d0 + [Pi],  e = A D 1,  d0 = 1' D 1.
// The rows of dr sum to 1 - W in a margin without NA rows, for any targets. So such a margin has a
// reference category (a unit row of K), and [Pi] = diag(Pi) - Pi Pi' / sum Pi. A margin with NA rows
// has no reference, and [Pi] = diag(Pi).
ChebyshevResult chebyshev_ipm(CalibState& st, const std::vector<double>& w_warm_obs, int warm_sweeps,
                              int warm_best_iter)
{
    static constexpr double kStep     = 0.995;  // fraction to the boundary
    static constexpr double kGap      = 1e-6;   // relative gap at which the steps stop
    static constexpr double kEps      = DBL_EPSILON;
    static constexpr double kBump     = 1e-14;  // diagonal shift of the unit-diagonal K
    static constexpr int    kPatience = 8;      // steps without progress; 2 once the gap is below 1e-4
    ChebyshevResult res;
    res.base.status = RK_ERR_STALL;
    res.base.convergence_rule = 0;
    res.base.convergence_tol = 0.0;
    CellTable ct;
    std::vector<double> X_init, L, U;
    double hi_eff;
    std::vector<int> off;
    int nct;
    if (solver_setup_ct(st, ct, X_init, hi_eff, L, U, off, nct, res) != RK_OK) return res;
    const int M = ct.M_cell, K = st.K;
    const size_t nn = nct;
    const double n_d = st.n;
    res.M_cell = M;
    off.push_back(nct);

    std::vector<double> t(nct), na(K);
    for (int k = 0; k < K; k++) std::copy(st.targets[k], st.targets[k] + st.cat_counts[k], t.begin() + off[k]);
    auto to_margins = [&](const std::vector<double>& v, std::vector<double>& a) {  // a = A v
        aggregate_all_margins(st, ct, v.data(), a.data(), na.data());
        for (int k = 0; k < K; k++) {  // row j of a margin with missing rows: S_j - t_j D
            if (!ct.has_na[k]) continue;
            const double tot = std::accumulate(a.begin() + off[k], a.begin() + off[k + 1], 0.0);
            for (int i = off[k]; i < off[k + 1]; i++) a[i] -= t[i] * tot;
        }
    };
    std::vector<double> rhs(t), mult(nct);  // right side of the rows
    for (int k = 0; k < K; k++) if (ct.has_na[k]) std::fill(rhs.begin() + off[k], rhs.begin() + off[k + 1], 0.0);
    auto to_cells = [&](const std::vector<double>& a_in, std::vector<double>& v) {    // v = A' a
        mult = a_in;
        row_multipliers(st, ct, off.data(), mult.data());
        const std::vector<double>& a = mult;
        std::fill(v.begin(), v.end(), 0.0);
        for (int k = 0; k < K; k++) {
            const int* g = ct.g_per_cell[k].data();
            const double* ak = a.data() + off[k];
            double* o = v.data();
            for (int c = 0; c < M; c++) o[c] += g[c] >= 0 ? ak[g[c]] : 0.0;
        }
    };

    // Start: the point of the segment from l to u with sum 1, as far inside the box as the total
    // allows. No share is above 1. Without such a point the box holds one solution.
    double sum_l = 0.0, width = 0.0;
    for (int c = 0; c < M; c++) {
        L[c] /= n_d; U[c] = std::min(U[c] / n_d, 1.0);
        sum_l += L[c]; width += U[c] - L[c];
    }
    const double tau = width > 0.0 ? std::clamp((1.0 - sum_l) / width, 0.0, 1.0) : 0.0;
    const bool interior = tau > 0.0 && tau < 1.0;
    std::vector<double> x(M), sl(M, 1.0), sh(M, 1.0), zl(M), zh(M), D(M), h(M), dx(M), dzl(M), dzh(M),
                        cl(M), ch(M), atl(M), Rx(M), X(M);
    std::vector<double> r(nct), su(nct), sd(nct), p(nct, 0.5 / nct), q(p), Pi(nct), w(nct), wu(nct), wd(nct),
                        a(nct), e(nct + K), dl(nct), Vw(nct), J(nct), dr(nct), dp(nct), dq(nct), cu(nct), cd(nct),
                        N(nn * nn), sPi(K), sw(K);
    std::vector<int> ref(K);
    const std::vector<char>& has_na = ct.has_na;
    std::vector<double> var(nct);
    for (int c = 0; c < M; c++) {
        const double wc = U[c] - L[c];
        x[c] = L[c] + tau * wc;
        if (wc > 0.0 && interior) { sl[c] = tau * wc; sh[c] = (1.0 - tau) * wc; }
        else L[c] = U[c] = x[c];  // a fixed cell: D = 0, and its pairs stay (1, mu)
    }
    to_margins(x, r);
    double d_max = 0.0, nu = 0.0, mu = 0.0;
    for (int m = 0; m < nct; m++) { r[m] -= rhs[m]; d_max = std::max(d_max, std::fabs(r[m])); }
    d_max = 2.0 * d_max + 1.0 / nct;
    for (int m = 0; m < nct; m++) { su[m] = d_max - r[m]; sd[m] = d_max + r[m]; mu += p[m] * su[m] + q[m] * sd[m]; }
    mu /= 2.0 * nct;
    for (int c = 0; c < M; c++) { zl[c] = mu / sl[c]; zh[c] = mu / sh[c]; }

    const double tol = convergence_abs_tol(st.convergence_cfg, st.tol_abs);
    const double inf = std::numeric_limits<double>::infinity();
    // Candidates: the design weights (step 0), the winner of the warm run, each iterate. [lb, best]
    // holds the minimax error: best is the smallest max error of the weights the exit returns for a
    // candidate, lb is rounded down.
    BestExit be(st, ct, X_init);
    double best = be.W > 0.0 ? be.cm.errRp : inf, lb = 0.0, gap = inf, mu_min = inf;
    // The largest row error of the last score, the quantity of the bracket.
    auto row_error = [&] {
        double err = 0.0;
        for (int k = 0; k < K; k++) {
            const double* S = be.bucket.data() + off[k];
            const double tot = margin_total(ct, k, S, st.cat_counts[k], be.W);
            for (int j = 0; j < st.cat_counts[k]; j++) err = std::max(err, std::fabs(S[j] - st.targets[k][j] * tot) / be.W);
        }
        return err;
    };
    const bool any_na = std::count(has_na.begin(), has_na.end(), 1) > 0;
    if (any_na && be.W > 0.0) best = row_error();
    auto offer = [&](int step) {
        be.offer(X, step);
        const double err = any_na ? row_error() : be.cm.errRp;
        if (be.W > 0.0 && err < best) best = err;  // false for NaN
    };
    if (static_cast<int>(w_warm_obs.size()) == st.n) {
        std::fill(X.begin(), X.end(), 0.0);
        for (int i = 0; i < st.n; i++) X[ct.cell_of[i]] += w_warm_obs[i];
        offer(warm_best_iter);
    }
    // Every feasible vector has max error 0, and the ORIS vector is the one near the design. The
    // interior-point steps run only when it misses the tolerance, and they never start from it.
    bool failed = false;
    int step = warm_sweeps;
    double W = 0.0;
    for (int c = 0; c < M; c++) W += x[c];
    for (int idle = 0; interior && !(be.best.best_metric < tol);) {
        // Any (a, nu) with |a|_1 <= 1 bounds the minimax error from below: minimize over the box.
        // x >= 0, so a smaller cost cc gives a smaller minimum. e_cc bounds the rounding of cc, and
        // the last factor bounds the rounding of the sum and of the box in shares.
        double l1 = 0.0, tl = 0.0;
        for (int m = 0; m < nct; m++) { a[m] = p[m] - q[m]; l1 += std::fabs(a[m]); tl += rhs[m] * std::fabs(a[m]); }
        to_cells(a, atl);
        const double e_cc = (K + 2.0) * kEps * (l1 + std::fabs(nu));
        double low = nu, size = std::fabs(nu) + tl;
        for (int m = 0; m < nct; m++) low -= rhs[m] * a[m];
        for (int c = 0; c < M; c++) {
            const double cc = atl[c] - nu, cl_ = cc - e_cc, v = cl_ * (cl_ >= 0.0 ? L[c] : U[c]);
            low += v; size += std::fabs(v);
            Rx[c] = cc - zl[c] + zh[c];
        }
        low -= (M + nct + 8.0) * kEps * size;
        lb = std::max(lb, low / (std::max(1.0, l1) * (1.0 + (nct + 4.0) * kEps)));

        // Progress is a smaller bracket or a smaller mu; without either, rounding rules the direction.
        // Below the rounding of best, 2 (M + nct) mu is no part of the gap, so a smaller mu is no progress.
        const double gap0 = gap;
        gap = best - lb;
        idle = (gap < 0.99 * gap0 || (mu < 0.9 * mu_min && 2.0 * (M + nct) * mu_min > kEps * best)) ? 0 : idle + 1;
        mu_min = std::min(mu_min, mu);
        if (gap <= kGap * best || idle >= (gap <= 1e-4 * best ? 2 : kPatience)) break;
        if (step >= st.inner_max_iter) break;
        step++;

        double d0 = 0.0, wVw = 0.0;
        for (int c = 0; c < M; c++) { D[c] = U[c] > L[c] ? 1.0 / (zl[c] / sl[c] + zh[c] / sh[c]) : 0.0; d0 += D[c]; }
        if (compute_normal_equations(ct, D.data(), N.data(), off.data(), K, nn) != RK_OK) { failed = true; break; }
        for (int m = 0; m < nct; m++) {
            const double tu = p[m] / su[m], td = q[m] / sd[m], F = tu + td;
            e[m] = N[m * nn + m];
            Pi[m] = 1.0 / F; wu[m] = 2.0 * td / F; wd[m] = 2.0 * tu / F; w[m] = (tu - td) / F;
            wVw += tu * wu[m] * 2.0;
        }
        for (int k = 0; k < K; k++) {
            if (!has_na[k]) continue;
            const int* g = ct.g_per_cell[k].data();
            double miss = 0.0;
#pragma omp simd reduction(+:miss)
            for (int c = 0; c < M; c++) miss += g[c] < 0 ? D[c] : 0.0;
            e[nct + k] = miss;
        }
        normal_rows(st, ct, off.data(), N.data(), nn, e.data(), var.data(), d0);
        for (int k = 0; k < K; k++) {
            const int a0 = off[k], a1 = off[k + 1];
            const std::vector<double>& size = has_na[k] ? var : e;
            ref[k] = static_cast<int>(std::max_element(size.begin() + a0, size.begin() + a1) - size.begin());
            sPi[k] = sw[k] = 0.0;
            for (int i = a0; i < a1; i++) { sPi[k] += Pi[i]; sw[k] += w[i]; }
            wVw += sw[k] * sw[k] / sPi[k];
            for (int i = a0; i < a1; i++) {
                double rest = sPi[k] - Pi[i];
                if (Pi[i] > rest) { rest = 0.0; for (int j = a0; j < a1; j++) if (j != i) rest += Pi[j]; }
                // The covariances of a margin with missing rows are differences: their rounding is eps N_ii.
                const double floor = has_na[k] ? std::max(kEps * N[i * nn + i], DBL_MIN) : DBL_MIN;
                J[i] = i == ref[k] ? 0.0 : 1.0 / std::sqrt(std::max((has_na[k] ? var[i] : e[i] * (1.0 - e[i] / d0)) + Pi[i] * (rest / sPi[k]), floor));
                w[i] -= Pi[i] * (sw[k] / sPi[k]);
            }
        }
        for (int k = 0; k < K; k++) for (int i = off[k]; i < off[k + 1]; i++) {
            double* Ni = N.data() + i * nn;
            const double ei = e[i] / d0, Ji = J[i], pi = Pi[i] / sPi[k];
            for (int j = i + 1; j < off[k + 1]; j++) {
                const double m = ei * e[j] + pi * Pi[j];
                Ni[j] = (has_na[k] ? Ni[j] - m : -m) * Ji * J[j];
            }
            for (int j = off[k + 1]; j < nct; j++) Ni[j] = (Ni[j] - ei * e[j]) * Ji * J[j];
            Ni[i] = 1.0 + kBump;
        }
        if (cholesky_factor_shifted(N.data(), nn) != RK_OK) { failed = true; break; }  // K is singular at this precision
        res.n_factorizations++;
        auto solve = [&](std::vector<double>& b) {
            for (int m = 0; m < nct; m++) b[m] *= J[m];
            cholesky_solve(N.data(), nn, b.data());
            for (int m = 0; m < nct; m++) b[m] *= J[m];
        };
        Vw = w;
        solve(Vw);
        double r1 = 1.0;
        for (int m = 0; m < nct; m++) { wVw += w[m] * Vw[m]; r1 -= p[m] + q[m]; }

        // One Newton solve for the complementarity targets s y = smu - c.
        double dd = 0.0, dnu = 0.0;
        auto newton = [&](double smu) {
            double dh = 0.0, b1 = r1;
            for (int c = 0; c < M; c++) {
                h[c] = ((smu - cl[c]) / sl[c] - zl[c]) - ((smu - ch[c]) / sh[c] - zh[c]) - Rx[c];
                dx[c] = D[c] * h[c];
                dh += dx[c];
            }
            to_margins(dx, dl);
            const double nh = (1.0 - W - dh) / d0;
            for (int k = 0; k < K; k++) {
                double sa = has_na[k] ? 0.0 : 1.0 - W;  // the sum that dr must have
                for (int i = off[k]; i < off[k + 1]; i++) {
                    const double pu = (smu - cu[i]) / su[i] - p[i], pd = (smu - cd[i]) / sd[i] - q[i];
                    a[i] = Pi[i] * (pu - pd);
                    b1 -= pu * wu[i] + pd * wd[i];
                    sa += a[i];
                }
                b1 -= sw[k] * (sa / sPi[k]);
                for (int i = off[k]; i < off[k + 1]; i++) dl[i] += nh * e[i] + a[i] - Pi[i] * (sa / sPi[k]);
            }
            solve(dl);
            dd = -b1;
            for (int m = 0; m < nct; m++) dd += w[m] * dl[m];
            dd /= wVw;
            dnu = 0.0;
            for (int m = 0; m < nct; m++) { dl[m] -= dd * Vw[m]; dnu += e[m] * dl[m]; }
            dnu = nh + dnu / d0;
            to_cells(dl, dx);
            for (int c = 0; c < M; c++) {
                dx[c] = D[c] * (h[c] + dnu - dx[c]);
                dzl[c] = (smu - cl[c] - zl[c] * dx[c]) / sl[c] - zl[c];
                dzh[c] = (smu - ch[c] + zh[c] * dx[c]) / sh[c] - zh[c];
            }
            to_margins(dx, dr);
            for (int m = 0; m < nct; m++) {
                dp[m] = (smu - cu[m] - p[m] * (dd - dr[m])) / su[m] - p[m];
                dq[m] = (smu - cd[m] - q[m] * (dd + dr[m])) / sd[m] - q[m];
            }
            for (int k = 0; k < K; k++) if (!has_na[k]) dnu += dp[ref[k]] - dq[ref[k]];
        };
        // Largest steps that keep every pair non-negative (inverse form: no division by 0).
        double ap, ad;
        auto lengths = [&](double f) {
            double ip = 0.0, id = 0.0;
            for (int c = 0; c < M; c++) {
                ip = std::max(ip, std::max(-dx[c] / sl[c], dx[c] / sh[c]));
                id = std::max(id, std::max(-dzl[c] / zl[c], -dzh[c] / zh[c]));
            }
            for (int m = 0; m < nct; m++) {
                ip = std::max(ip, std::max((dr[m] - dd) / su[m], -(dr[m] + dd) / sd[m]));
                id = std::max(id, std::max(-dp[m] / p[m], -dq[m] / q[m]));
            }
            ap = std::min(1.0, f / ip); ad = std::min(1.0, f / id);
        };
        auto comp = [&](double sp, double sy) {
            double s = 0.0;
            for (int c = 0; c < M; c++)
                s += (sl[c] + sp * dx[c]) * (zl[c] + sy * dzl[c]) + (sh[c] - sp * dx[c]) * (zh[c] + sy * dzh[c]);
            for (int m = 0; m < nct; m++)
                s += (su[m] + sp * (dd - dr[m])) * (p[m] + sy * dp[m]) + (sd[m] + sp * (dd + dr[m])) * (q[m] + sy * dq[m]);
            return s / (2.0 * M + 2.0 * nct);
        };

        std::fill(cl.begin(), cl.end(), 0.0); std::fill(ch.begin(), ch.end(), 0.0);
        std::fill(cu.begin(), cu.end(), 0.0); std::fill(cd.begin(), cd.end(), 0.0);
        newton(0.0);
        lengths(1.0);
        const double ratio = comp(ap, ad) / mu;
        // Mehrotra's second-order term: the target of each pair is smu - ds_aff dy_aff.
        for (int c = 0; c < M; c++) { cl[c] = dx[c] * dzl[c]; ch[c] = -dx[c] * dzh[c]; }
        for (int m = 0; m < nct; m++) { cu[m] = (dd - dr[m]) * dp[m]; cd[m] = (dd + dr[m]) * dq[m]; }
        newton(std::min(1.0, ratio * ratio * ratio) * mu);
        lengths(kStep);
        mu = comp(ap, ad);
        for (int c = 0; c < M; c++) { sl[c] += ap * dx[c]; sh[c] -= ap * dx[c]; zl[c] += ad * dzl[c]; zh[c] += ad * dzh[c]; }
        for (int m = 0; m < nct; m++) {
            su[m] += ap * (dd - dr[m]); sd[m] += ap * (dd + dr[m]); p[m] += ad * dp[m]; q[m] += ad * dq[m];
        }
        nu += ad * dnu;
        W = 0.0;
        for (int c = 0; c < M; c++) {
            if (U[c] > L[c]) x[c] = sl[c] <= sh[c] ? L[c] + sl[c] : U[c] - sh[c];
            W += x[c];
            X[c] = x[c] * n_d;
        }
        // mu sums every pair, so one non-finite slack or multiplier shows here.
        if (!(std::isfinite(W) && std::isfinite(nu) && std::isfinite(mu) && mu > 0.0)) { failed = true; break; }
        offer(step);
    }

    res.base.iterations = step;
    if (be.best.best_metric < tol) mark_converged(res, st.convergence_cfg, step, st.tol_abs);
    else if (failed) {
        res.base.status = RK_ERR_NOCONV;
        std::snprintf(res.message, sizeof(res.message), "%s at step %d", kIpmFailTag, step);
    } else res.base.status = unmet_status(step, st);
    const double sel = return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped);
    regate_on_selected_metric(res.base, st, sel, step);
    res.base.convergence_solver_objective = res.base.max_error;  // the minimax error of the returned weights
    res.base.convergence_metric = static_cast<int>(st.convergence_cfg.metric);
    return res;
}

} // namespace lbw
