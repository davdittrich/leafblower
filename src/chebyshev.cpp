#include "chebyshev.hpp"
#include "calib_linalg.hpp"
#include "calib_dispatch.hpp"
#include "leafblower.h"
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <limits>
#include <optional>

namespace lbw {

// min delta  s.t.  |A x - t| <= delta,  l <= x <= u,  sum x = 1,  in shares of n.
// In a margin with missing rows, (A x)_j is the share s_j = S_j / T of the non-missing weight T, a ratio
// of two sums over x. Each step uses its derivative at the last x: the row (dS_j - s_j dT) / T of A.
// The largest error is quasi-convex in x, so a point that no step can improve is the minimum (GH1-F100).
// Mehrotra's predictor-corrector (SIAM J. Optim. 2, 1992). Pairs (slack, multiplier):
//   (x - l, zl), (u - x, zh), (delta - r, p), (delta + r, q) with r = A x - t; nu belongs to sum x = 1.
// Newton for the margins, with D = 1 / (zl/sl + zh/sh) and Pi = 1 / (p/su + q/sd), both diagonal:
//   K dl = rhs,  K = A D A' - e e' / d0 + [Pi],  e = A D 1,  d0 = 1' D 1.
// The rows of dr sum to 1 - W in a margin without NA rows, for any targets. So such a margin has a
// reference category (a unit row of K), and [Pi] = diag(Pi) - Pi Pi' / sum Pi. A margin with NA rows
// has no reference, and [Pi] = diag(Pi).
// With metric max_err a second part takes the lowest margin KL among the weights with this max error e. At the
// end of the first part the multipliers show which cells sit at a bound and which shares sit at t - e or t + e
// in every solution. These stay. The other cells and shares are well inside their limits, so the steps go on
// from there with the cells that can move, and with delta = e. The new objective, the sum of kl_bin, adds its
// slope -(t + eps) / (s + eps) to a and its curvature (t + eps) / (s + eps)^2 to 1 / Pi. (The slope has a further
// 1 for every share of a margin; it moves no share and is left out.) A share that stays has Pi = 0 and a free
// multiplier lam. The sign of lam or of the multiplier of a cell that stays is no reason to release it: any
// multiple of the multipliers of the first part can be added.
ChebyshevResult chebyshev_ipm(CalibState& st, const std::vector<double>& w_warm_obs, int warm_sweeps,
                              int warm_best_iter)
{
    static constexpr double kStep     = 0.995;  // fraction to the boundary
    static constexpr double kGap      = 1e-6;   // relative gap at which the steps stop
    static constexpr double kGapNa    = 1e-5;   // the same with missing rows: one step less, 4e-7 of the error on average
    static constexpr double kEps      = DBL_EPSILON;
    static constexpr double kBump     = 1e-14;  // diagonal shift of the unit-diagonal K
    static constexpr double kKlGap    = 0.03;   // bound on the KL left to gain, relative, at which the KL part stops
    static constexpr double kKlBand   = 1e-9;   // the KL part may miss e by this much, relative: rounding of its solves
    static constexpr int    kKlIdle   = 3;      // its steps in a row that lower the KL by less than 0.1%
    static constexpr int    kPatience = 8;      // steps without progress; 2 once the gap is below 1e-4
    ChebyshevResult res;
    res.base.status = RK_ERR_STALL;
    CellTable ct;
    std::vector<double> X_init, L, U;
    double hi_eff;
    std::vector<int> off;
    int nct;
    if (solver_setup_ct(st, ct, X_init, hi_eff, L, U, off, nct, res) != RK_OK) return res;
    const int K = st.K;
    int M = ct.M_cell;            // number of cells of the steps
    const CellTable* tab = &ct;   // and their table. The KL part has only the cells that can move:
    CellTable part;
    std::vector<int> cell;        // the index in ct of each cell of part
    const size_t nn = nct;
    const double n_d = st.n;
    off.push_back(nct);

    std::vector<double> t(nct), na(K);
    for (int k = 0; k < K; k++) std::copy(st.targets[k], st.targets[k] + st.cat_counts[k], t.begin() + off[k]);
    std::vector<double> s(nct), tot(K, 1.0), dtot(K), mult(nct);  // s_j, T and dT
    CalibState model = st;  // s in place of the targets: the rows dS_j - s_j dT
    std::vector<const double*> shares(K);
    for (int k = 0; k < K; k++) shares[k] = s.data() + off[k];
    model.targets = shares.data();
    MarginGroups all_A(ct, K, st.cat_counts);
    std::optional<MarginGroups> part_A;
    MarginGroups* sum_A = &all_A;  // products with A over the cells of tab
    std::vector<double> fixed(nct, 0.0);  // the margins of the cells that stay
    auto set_shares = [&](const std::vector<double>& v) {
        sum_A->sums(v.data(), s.data(), na.data());
        for (int m = 0; m < nct; m++) s[m] += fixed[m];
        for (int k = 0; k < K; k++) {
            if (!ct.has_na[k]) continue;
            tot[k] = margin_total(ct, k, s.data() + off[k], st.cat_counts[k], 1.0);  // 1 when no row has weight
            for (int i = off[k]; i < off[k + 1]; i++) s[i] /= tot[k];
        }
    };
    auto to_margins = [&](const std::vector<double>& v, std::vector<double>& a) {  // a = A v
        sum_A->sums(v.data(), a.data(), na.data());
        for (int k = 0; k < K; k++) {
            if (!ct.has_na[k]) continue;
            dtot[k] = std::accumulate(a.begin() + off[k], a.begin() + off[k + 1], 0.0);
            for (int i = off[k]; i < off[k + 1]; i++) a[i] = (a[i] - s[i] * dtot[k]) / tot[k];
        }
    };
    auto to_cells = [&](const CalibState& rows, const std::vector<double>& a_in, std::vector<double>& v) {  // v = A' a
        for (int k = 0; k < K; k++) for (int i = off[k]; i < off[k + 1]; i++) mult[i] = a_in[i] / tot[k];
        row_multipliers(rows, *tab, off.data(), mult.data());
        sum_A->spread(0.0, mult.data(), v.data());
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
                        cl(M), ch(M), atl(M), yT(M), Rx(M), X(M);
    std::vector<double> r(nct), su(nct), sd(nct), p(nct, 0.5 / nct), q(p), Pi(nct), w(nct), wu(nct), wd(nct),
                        a(nct), e(nct + K), dl(nct), Vw(nct), J(nct), dr(nct), dp(nct), dq(nct), cu(nct), cd(nct),
                        N(nn * nn), sPi(K), sw(K);
    std::vector<int> ref(K);
    std::vector<char> keep(nct, 0);                                   // KL part: the shares that stay,
    std::vector<double> held, lam(nct, 0.0), curv(nct, 0.0), shift(K);  // their values, and the KL terms
    const std::vector<char>& has_na = ct.has_na;
    std::vector<double> var(nct);
    for (int c = 0; c < M; c++) {
        const double wc = U[c] - L[c];
        x[c] = L[c] + tau * wc;
        if (wc > 0.0 && interior) { sl[c] = tau * wc; sh[c] = (1.0 - tau) * wc; }
        else L[c] = U[c] = x[c];  // a fixed cell: D = 0, and its pairs stay (1, mu)
    }
    set_shares(x);
    double d_max = 0.0, nu = 0.0, mu = 0.0;
    for (int m = 0; m < nct; m++) { r[m] = s[m] - t[m]; d_max = std::max(d_max, std::fabs(r[m])); }
    d_max = 2.0 * d_max + 1.0 / nct;
    for (int m = 0; m < nct; m++) { su[m] = d_max - r[m]; sd[m] = d_max + r[m]; mu += p[m] * su[m] + q[m] * sd[m]; }
    mu /= 2.0 * nct;
    for (int c = 0; c < M; c++) { zl[c] = mu / sl[c]; zh[c] = mu / sh[c]; }

    const double tol = convergence_abs_tol(st.convergence_cfg, st.tol_abs);
    const double inf = std::numeric_limits<double>::infinity();
    // Candidates: the design weights (step 0), the winner of the warm run, each iterate. [lb, best]
    // holds the minimax error: best is the smallest max error of the weights the exit returns for a
    // candidate, lb is rounded down.
    BestExit be(st, ct, X_init, nullptr, &all_A);
    double best = be.W > 0.0 ? be.cm.errRp : inf, lb = 0.0, gap = inf, mu_min = inf;
    const bool any_na = std::count(has_na.begin(), has_na.end(), 1) > 0;
    auto offer = [&](int step) {
        be.offer(X, step);
        if (be.W > 0.0 && be.cm.errRp < best) best = be.cm.errRp;  // false for NaN
    };
    if (static_cast<int>(w_warm_obs.size()) == st.n) {
        std::fill(X.begin(), X.end(), 0.0);
        for (int i = 0; i < st.n; i++) X[ct.cell_of[i]] += w_warm_obs[i];
        offer(warm_best_iter);
    }
    // Every feasible vector has max error 0, and the ORIS vector is the one near the design. The
    // interior-point steps run only when it misses the tolerance, and they never start from it.
    bool failed = false, by_kl = false;
    double pairs = 2.0 * M + 2.0 * nct;  // number of pairs in mu
    double cap = 0.0, kl_min = inf, kl_kept = inf, W_fixed = 0.0;
    int step_kept = 0;
    std::vector<double> x_kept;          // KL part: its step with the lowest KL and no max error above cap
    int step = warm_sweeps;
    double W = 0.0;
    for (int c = 0; c < M; c++) W += x[c];
    for (int idle = 0; interior && !(be.best.best_metric < tol);) {
        if (by_kl) {
            double kl = 0.0, err = 0.0;
            for (int m = 0; m < nct; m++) {
                kl += kl_bin(s[m], 1.0, t[m]);
                err = std::max(err, std::fabs(s[m] - t[m]));
                if (!keep[m] && t[m] > 0.0) {
                    const double v = s[m] + kMetricEps;
                    lam[m] = -(t[m] + kMetricEps) / v; curv[m] = -lam[m] / v;
                }
                a[m] = p[m] - q[m] + lam[m];
            }
            if (err <= cap && kl < kl_kept) { kl_kept = kl; step_kept = step; x_kept = x; }
            to_cells(model, a, atl);
            for (int c = 0; c < M; c++) Rx[c] = atl[c] - nu - zl[c] + zh[c];
            idle = kl < 0.999 * kl_min ? 0 : idle + 1;
            kl_min = std::min(kl_min, kl);
            if (pairs * mu <= kKlGap * kl || idle >= kKlIdle) break;
        } else {
            // No x of the box has all errors < z when f(z) > 0: the smallest value over the box of
            // sum_j y_j (S_j - t_j T) - z |y_j| T, y = a / T of the last x, plus nu (1 - sum x) (T = 1 in a
            // margin without missing rows). f is concave, so the chord between two z crosses 0 below its root.
            // x >= 0, so a smaller cost cc gives a smaller minimum. e_cc bounds the rounding of cc, and
            // the last factor bounds the rounding of the sum and of the box in shares.
            double l1 = 0.0, tl = 0.0, low = nu;  // the margins without missing rows
            double l1_na = 0.0, y_na = 0.0;       // the sums of |a_j| and |y_j| over the others
            for (int k = 0; k < K; k++) for (int m = off[k]; m < off[k + 1]; m++) {
                a[m] = p[m] - q[m];
                if (has_na[k]) { l1_na += std::fabs(a[m]); y_na += std::fabs(a[m]) / tot[k]; }
                else { l1 += std::fabs(a[m]); tl += t[m] * std::fabs(a[m]); low -= t[m] * a[m]; }
            }
            to_cells(st, a, atl);
            for (int c = 0; c < M; c++) Rx[c] = atl[c] - nu - zl[c] + zh[c];
            const double e_cc = (K + 2.0) * kEps * (l1 + l1_na + std::fabs(nu)) + (K + nct + 4.0) * kEps * y_na;
            if (!any_na) {  // f is linear in z
                double size = std::fabs(nu) + tl;
#pragma omp simd reduction(+:low, size)
                for (int c = 0; c < M; c++) {
                    const double cc = atl[c] - nu - e_cc, v = cc * (cc >= 0.0 ? L[c] : U[c]);
                    low += v; size += std::fabs(v);
                }
                low -= (M + nct + 8.0) * kEps * size;
                lb = std::max(lb, low / (std::max(1.0, l1) * (1.0 + (nct + 4.0) * kEps)));
            } else {
                std::fill(yT.begin(), yT.end(), 0.0);
                for (int k = 0; k < K; k++) {
                    if (!has_na[k]) continue;
                    double as = 0.0, aa = 0.0;  // the steps use the rows with s_j, not t_j
                    for (int m = off[k]; m < off[k + 1]; m++) { as += a[m] * (s[m] - t[m]); aa += std::fabs(a[m]); }
                    as /= tot[k]; aa /= tot[k];
                    const int* g = tab->g_per_cell[k].data();
                    for (int c = 0; c < M; c++) { Rx[c] -= g[c] >= 0 ? as : 0.0; yT[c] += g[c] >= 0 ? aa : 0.0; }
                }
                // nu rises by l1_na (best - z), so that the cost of an average cell does not depend on z.
                auto f = [&](double z, double& drop) {  // drop: -f'(z)
                    const double up = l1_na * (best - z);
                    double v = low + up - z * l1, size = std::fabs(nu) + up + tl + z * l1, d = l1 + l1_na;
#pragma omp simd reduction(+:v, size, d)
                    for (int c = 0; c < M; c++) {
                        const double cc = atl[c] - z * yT[c] - (nu + up) - e_cc, xc = cc >= 0.0 ? L[c] : U[c], u = cc * xc;
                        v += u; size += std::fabs(u); d += (yT[c] - l1_na) * xc;
                    }
                    drop = d;
                    return v - (M + nct + 8.0) * kEps * size;
                };
                double drop;
                const double f0 = f(best, drop);
                if (f0 > 0.0) lb = best;
                else if (drop > 0.0) {
                    const double z1 = std::max(best + 2.0 * f0 / drop, 0.0), f1 = f(z1, drop);
                    if (f1 > 0.0) lb = std::max(lb, (z1 + (best - z1) * (f1 / (f1 - f0))) * (1.0 - 4.0 * kEps));  // rounded down
                }
            }

            // Progress is a smaller bracket or a smaller mu; without either, rounding rules the direction.
            // Below the rounding of best, 2 (M + nct) mu is no part of the gap, so a smaller mu is no progress.
            const double gap0 = gap;
            gap = best - lb;
            idle = (gap < 0.99 * gap0 || (mu < 0.9 * mu_min && 2.0 * (M + nct) * mu_min > kEps * best)) ? 0 : idle + 1;
            mu_min = std::min(mu_min, mu);
            if (gap <= (any_na ? kGapNa : kGap) * best || idle >= (gap <= 1e-4 * best ? 2 : kPatience)) {
                if (be.metric != CalibMetric::MAX_ERR) break;
                be.score(be.best.best_weights);  // start from the weights that the exit returns for the winner
                X = be.exit_cells();
                for (int c = 0; c < M; c++) if (U[c] > L[c]) x[c] = std::clamp(X[c] / n_d, L[c], U[c]);
                set_shares(x);
                double err = 0.0;
                for (int m = 0; m < nct; m++) err = std::max(err, std::fabs(s[m] - t[m]));
                // Of each pair (slack, multiplier) one goes to 0. Relative to a typical slack and to err they are far
                // apart: a factor of 1e4 either way in this comparison changed the sum of 202 KLs by less than 0.2%.
                std::vector<double> stay = x;
                int free = 0;
                for (int c = 0; c < M; c++) {
                    const double size = std::min(tau * (U[c] - L[c]), 1.0 / M), z1 = size / err * size;
                    if (!(U[c] > L[c]) || zl[c] * z1 >= x[c] - L[c] || zh[c] * z1 >= U[c] - x[c]) { W_fixed += x[c]; continue; }
                    cell.push_back(c); stay[c] = 0.0;
                    x[free] = x[c]; L[free] = L[c]; U[free] = U[c]; sl[free] = x[c] - L[c]; sh[free] = U[c] - x[c];
                    free++;
                }
                if (free == 0) break;
                all_A.sums(stay.data(), fixed.data(), na.data());
                part.has_na = has_na; part.g_per_cell.resize(K);
                for (int k = 0; k < K; k++) {
                    part.g_per_cell[k].resize(free);
                    for (int c = 0; c < free; c++) part.g_per_cell[k][c] = ct.g_per_cell[k][cell[c]];
                }
                part.M_cell = M = free; tab = &part;
                sum_A = &part_A.emplace(part, K, st.cat_counts);
                pairs = 2.0 * M;
                for (int m = 0; m < nct; m++) {
                    su[m] = err - (s[m] - t[m]); sd[m] = err + (s[m] - t[m]);
                    keep[m] = p[m] * err >= su[m] || q[m] * err >= sd[m];
                    if (keep[m]) su[m] = sd[m] = 1.0; else pairs += 2.0;
                }
                mu = be.kl_win / pairs;
                W = W_fixed;
                for (int c = 0; c < M; c++) { zl[c] = mu / sl[c]; zh[c] = mu / sh[c]; W += x[c]; }
                for (int m = 0; m < nct; m++) { p[m] = keep[m] ? 0.0 : mu / su[m]; q[m] = keep[m] ? 0.0 : mu / sd[m]; }
                nu = 0.0; idle = 0;
                held = s; x_kept = x; cap = err * (1.0 + kKlBand); by_kl = true;
                continue;
            }
        }
        if (step >= st.inner_max_iter) break;
        step++;

        double d0 = 0.0, wVw = 0.0;
#pragma omp simd reduction(+:d0)
        for (int c = 0; c < M; c++) { D[c] = U[c] > L[c] ? 1.0 / (zl[c] / sl[c] + zh[c] / sh[c]) : 0.0; d0 += D[c]; }
        if (sum_A->normal_equations(D.data(), N.data(), nn, e.data()) != RK_OK) { failed = true; break; }
        for (int m = 0; m < nct; m++) {
            const double tu = p[m] / su[m], td = q[m] / sd[m], F = tu + td + curv[m];
            if (keep[m]) { Pi[m] = wu[m] = wd[m] = w[m] = 0.0; continue; }
            Pi[m] = 1.0 / F; wu[m] = 2.0 * td / F; wd[m] = 2.0 * tu / F; w[m] = (tu - td) / F;
            wVw += tu * wu[m] * 2.0;
        }
        normal_rows(model, *tab, off.data(), N.data(), nn, e.data(), var.data(), d0);
        for (int k = 0; any_na && k < K; k++) for (int i = off[k]; i < off[k + 1]; i++) {  // the division by T
            double* Ni = N.data() + i * nn;
            e[i] /= tot[k]; var[i] = var[i] / tot[k] / tot[k];
            for (int k2 = k; k2 < K; k2++)  // only the upper triangle is read below
                for (int j = std::max(i, off[k2]); j < off[k2 + 1]; j++) Ni[j] = Ni[j] / tot[k] / tot[k2];
        }
        auto rest_of = [](const std::vector<double>& v, int i, int a0, int a1) {  // the sum of the others
            double o = 0.0;
            for (int j = a0; j < a1; j++) if (j != i) o += v[j];
            return o;
        };
        for (int k = 0; k < K; k++) {
            const int a0 = off[k], a1 = off[k + 1];
            const std::vector<double>& size = has_na[k] ? var : e;
            ref[k] = static_cast<int>(std::max_element(size.begin() + a0, size.begin() + a1) - size.begin());
            sPi[k] = sw[k] = 0.0;
            for (int i = a0; i < a1; i++) { sPi[k] += Pi[i]; sw[k] += w[i]; }
            if (!(sPi[k] > 0.0)) sPi[k] = 1.0;  // every share of the margin stays
            wVw += sw[k] * sw[k] / sPi[k];
            for (int i = a0; i < a1; i++) {
                double rest = sPi[k] - Pi[i];
                if (Pi[i] > rest) rest = rest_of(Pi, i, a0, a1);
                // The covariances of a margin with missing rows are differences: their rounding is eps N_ii.
                const double floor = has_na[k] ? std::max(kEps * N[i * nn + i], DBL_MIN) : DBL_MIN;
                const double e1 = e[i] > 0.5 * d0 ? rest_of(e, i, a0, a1) / d0 : 1.0 - e[i] / d0;  // no missing rows
                const double v = (has_na[k] ? var[i] : e[i] * e1) + Pi[i] * (rest / sPi[k]);
                // No free cell moves a share that stays with v = 0: no row for it.
                J[i] = i == ref[k] || (keep[i] && !(v > 0.0)) ? 0.0 : 1.0 / std::sqrt(std::max(v, floor));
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
        if (!by_kl) solve(Vw);
        double r1 = 1.0;
        for (int m = 0; m < nct; m++) { wVw += w[m] * Vw[m]; r1 -= p[m] + q[m]; }

        // One Newton solve for the complementarity targets s y = smu - c.
        double dd = 0.0, dnu = 0.0;
        auto newton = [&](double smu) {
            double dh = 0.0, b1 = r1;
            // Plain pointers: the compiler vectorizes this loop only when it need not read them from the vectors.
            const double *s0 = sl.data(), *s1 = sh.data(), *z0 = zl.data(), *z1 = zh.data(), *c0 = cl.data(), *c1 = ch.data(),
                         *R = Rx.data(), *d = D.data();
            double *hc = h.data(), *dxc = dx.data();
#pragma omp simd reduction(+:dh)
            for (int c = 0; c < M; c++) {
                hc[c] = ((smu - c0[c]) / s0[c] - z0[c]) - ((smu - c1[c]) / s1[c] - z1[c]) - R[c];
                dxc[c] = d[c] * hc[c];
                dh += dxc[c];
            }
            to_margins(dx, dl);
            const double nh = (1.0 - W - dh) / d0;
            for (int k = 0; k < K; k++) {
                double sa = has_na[k] ? 0.0 : 1.0 - W;  // the sum that dr must have
                for (int i = off[k]; i < off[k + 1]; i++) {
                    const double pu = (smu - cu[i]) / su[i] - p[i], pd = (smu - cd[i]) / sd[i] - q[i];
                    a[i] = keep[i] ? s[i] - held[i] : Pi[i] * (pu - pd);
                    b1 -= pu * wu[i] + pd * wd[i];
                    sa += a[i];
                }
                b1 -= sw[k] * (sa / sPi[k]);
                for (int i = off[k]; i < off[k + 1]; i++) dl[i] += nh * e[i] + a[i] - Pi[i] * (sa / sPi[k]);
            }
            solve(dl);
            dd = -b1;
            for (int m = 0; m < nct; m++) dd += w[m] * dl[m];
            dd = by_kl ? 0.0 : dd / wVw;
            dnu = 0.0;
            for (int m = 0; m < nct; m++) { dl[m] -= dd * Vw[m]; dnu += e[m] * dl[m]; }
            const double nu1 = dnu = nh + dnu / d0;  // a local copy: no store in the loop can change it
            to_cells(model, dl, dx);
#pragma omp simd
            for (int c = 0; c < M; c++) {
                dx[c] = D[c] * (h[c] + nu1 - dx[c]);
                dzl[c] = (smu - cl[c] - zl[c] * dx[c]) / sl[c] - zl[c];
                dzh[c] = (smu - ch[c] + zh[c] * dx[c]) / sh[c] - zh[c];
            }
            to_margins(dx, dr);
            for (int m = 0; m < nct; m++) {
                dp[m] = (smu - cu[m] - p[m] * (dd - dr[m])) / su[m] - p[m];
                dq[m] = (smu - cd[m] - q[m] * (dd + dr[m])) / sd[m] - q[m];
                if (keep[m]) dp[m] = dq[m] = 0.0;
            }
            for (int k = 0; k < K; k++) {
                if (has_na[k]) continue;
                int i = ref[k];  // dl of this margin is relative to ref; a share that can move gives the shift
                if (keep[i]) i = static_cast<int>(std::max_element(Pi.begin() + off[k], Pi.begin() + off[k + 1]) - Pi.begin());
                shift[k] = keep[i] ? 0.0 : dp[i] - dq[i] + curv[i] * dr[i] - dl[i];
                dnu += shift[k];
            }
        };
        // Largest steps that keep every pair non-negative (inverse form: no division by 0).
        double ap, ad;
        auto lengths = [&](double f) {
            double ip = 0.0, id = 0.0;
#pragma omp simd reduction(max:ip, id)
            for (int c = 0; c < M; c++) {
                ip = std::max(ip, std::max(-dx[c] / sl[c], dx[c] / sh[c]));
                id = std::max(id, std::max(-dzl[c] / zl[c], -dzh[c] / zh[c]));
            }
            for (int k = 0; k < K; k++) for (int m = off[k]; m < off[k + 1]; m++) {
                if (keep[m]) continue;
                // With missing rows a share moves by al dr / (1 + al dT / T). A fixed delta needs this exact limit.
                const double turn = by_kl && has_na[k] ? dtot[k] / tot[k] : 0.0;
                ip = std::max(ip, std::max((dr[m] - dd) / su[m], -(dr[m] + dd) / sd[m]) - turn);
                id = std::max(id, std::max(-dp[m] / p[m], -dq[m] / q[m]));
            }
            // The shares of a margin are near linear only while its weight T stays between half and twice its value.
            for (int k = 0; k < K; k++) if (has_na[k]) ip = std::max(ip, std::max(-2.0 * dtot[k], dtot[k]) / tot[k]);
            ap = ip > f ? f / ip : 1.0; ad = id > f ? f / id : 1.0;
        };
        auto comp = [&](double sp, double sy) {
            double s = 0.0;
#pragma omp simd reduction(+:s)
            for (int c = 0; c < M; c++)
                s += (sl[c] + sp * dx[c]) * (zl[c] + sy * dzl[c]) + (sh[c] - sp * dx[c]) * (zh[c] + sy * dzh[c]);
            for (int m = 0; m < nct; m++) if (!keep[m])
                s += (su[m] + sp * (dd - dr[m])) * (p[m] + sy * dp[m]) + (sd[m] + sp * (dd + dr[m])) * (q[m] + sy * dq[m]);
            return s / pairs;
        };

        std::fill(cl.begin(), cl.end(), 0.0); std::fill(ch.begin(), ch.end(), 0.0);
        std::fill(cu.begin(), cu.end(), 0.0); std::fill(cd.begin(), cd.end(), 0.0);
        newton(0.0);
        lengths(1.0);
        const double ratio = comp(ap, ad) / mu;
        // Mehrotra's second-order term, damped by the part of the first step that fits: the target of each pair is
        // smu - fit ds_aff dy_aff. A full-size term can be far larger than the products, and then the second step
        // has almost no length. The idea of a damped corrector is from Colombo and Gondzio (Comput. Optim. Appl.
        // 41, 2008), who search for the weight.
        const double fit = std::min(ap, ad);
        for (int c = 0; c < M; c++) { cl[c] = fit * dx[c] * dzl[c]; ch[c] = -fit * dx[c] * dzh[c]; }
        for (int m = 0; m < nct; m++) { cu[m] = fit * (dd - dr[m]) * dp[m]; cd[m] = fit * (dd + dr[m]) * dq[m]; }
        // The rows of A move with x. Without the first-order change of A' a along the first step, ap (dx, dr),
        // each step leaves a new residual in Rx, and the run needs more steps. While lb = 0 the targets may be
        // reachable; then the multipliers fall to 0, and their change is noise.
        if (any_na && lb > 0.0) {
            std::fill(mult.begin(), mult.end(), 0.0);
            for (int k = 0; k < K; k++) {
                if (!has_na[k]) continue;
                const double turn = dtot[k] / tot[k];
                double sa = 0.0, ar = 0.0;
                for (int m = off[k]; m < off[k + 1]; m++) { a[m] = p[m] - q[m] + lam[m]; sa += s[m] * a[m]; ar += a[m] * dr[m]; }
                for (int m = off[k]; m < off[k + 1]; m++) mult[m] = -ap * (turn * (a[m] - sa) + ar) / tot[k];
            }
            sum_A->spread(0.0, mult.data(), atl.data());
            for (int c = 0; c < M; c++) Rx[c] += atl[c];
        }
        newton(std::min(1.0, ratio * ratio * ratio) * mu);
        lengths(kStep);
        // A share changes by dr T / (T + dT), not by dr. A larger delta covers the difference, so every
        // slack stays positive. The KL part keeps delta: its step length already covers this.
        double lift = 0.0;
        for (int k = 0; k < K; k++) {
            if (!has_na[k]) continue;
            const double tot1 = tot[k] + ap * dtot[k], rest = ap * dtot[k] / tot1, scale = tot[k] / tot1;
            for (int m = off[k]; m < off[k + 1]; m++) { if (!by_kl) lift = std::max(lift, std::fabs(ap * dr[m] * rest)); dr[m] *= scale; }
        }
        mu = 0.0;
#pragma omp simd reduction(+:mu)
        for (int c = 0; c < M; c++) {
            sl[c] += ap * dx[c]; sh[c] -= ap * dx[c]; zl[c] += ad * dzl[c]; zh[c] += ad * dzh[c];
            mu += sl[c] * zl[c] + sh[c] * zh[c];
        }
        for (int m = 0; m < nct; m++) {
            su[m] += ap * (dd - dr[m]); sd[m] += ap * (dd + dr[m]); su[m] += lift; sd[m] += lift; p[m] += ad * dp[m]; q[m] += ad * dq[m];
            if (!keep[m]) mu += su[m] * p[m] + sd[m] * q[m];
        }
        for (int k = 0; by_kl && k < K; k++) for (int m = off[k]; m < off[k + 1]; m++) if (keep[m]) lam[m] += ad * (dl[m] + shift[k]);
        mu /= pairs;
        nu += ad * dnu;
        W = W_fixed;
#pragma omp simd reduction(+:W)
        for (int c = 0; c < M; c++) {
            const double near = sl[c] <= sh[c] ? L[c] + sl[c] : U[c] - sh[c];  // a fixed cell (L = U = x) has slacks 1
            x[c] = U[c] > L[c] ? near : x[c];
            W += x[c];
        }
        if (!by_kl) for (int c = 0; c < M; c++) X[c] = x[c] * n_d;
        if (any_na) set_shares(x);
        else if (by_kl) for (int m = 0; m < nct; m++) s[m] += ap * dr[m];
        // mu sums every pair, so one non-finite slack or multiplier shows here.
        if (!(std::isfinite(W) && std::isfinite(nu) && std::isfinite(mu) && mu > 0.0)) { failed = true; break; }
        if (!by_kl) offer(step);
    }
    if (by_kl) {  // the result of the first part stands when this one is no better
        failed = false;
        const double kl = be.kl_win;
        for (int c = 0; c < M; c++) X[cell[c]] = x_kept[c] * n_d;
        if (be.score(X) && be.cm.errRp <= cap && be.cm.marginal_kl < kl) {
            be.best.best_metric = be.best.best_objective = be.cm.errRp;
            be.best.best_iter = step_kept; be.best.best_weights = X;
        }
    }

    res.base.iterations = step;
    if (be.best.best_metric < tol) mark_converged(res, step);
    else if (failed) {
        res.base.status = RK_ERR_NOCONV;
        std::snprintf(res.message, sizeof(res.message), "%s at step %d", kIpmFailTag, step);
    } else res.base.status = unmet_status(step, st);
    const double sel = return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped, false);
    regate_on_selected_metric(res.base, st, sel, step);
    res.base.convergence_solver_objective = res.base.max_error;  // the minimax error of the returned weights
    res.base.convergence_metric = static_cast<int>(st.convergence_cfg.metric);
    return res;
}

} // namespace lbw
