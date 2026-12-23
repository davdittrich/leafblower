#include "greg.hpp"
#include "calib_linalg.hpp"
#include "calib_dispatch.hpp"
#include "leafblower.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>

namespace lbw {

/// The progress rule of a Newton search on a piecewise linear function f in a bracket. While the slope h stays, one step
/// solves f = 0. A step that leaves more than half of f was lost in the rounding of f, whose terms can be 1e16 times its
/// value: the search then halves the bracket, or doubles the step while one side is open. Only this is sure to end it.
struct LostStep {
    double f = 0.0, h = -1.0;
    bool operator()(double f1, double h1) noexcept {
        const bool lost = h1 == h && std::fabs(f1) > 0.5 * std::fabs(f);
        f = f1;
        h = h1;
        return lost;
    }
};

// min 1/2 sum (x - d)^2 / d  s.t.  A x = t,  1'x = n,  L <= x <= U   (Deville and Sarndal 1992, linear case).
// When no x in the box meets t: the x with the smallest Pearson chi2 sum (A x - t)^2 / t, and among
// those the one nearest to d. The augmented Lagrangian method gives both without a switch (Chiche
// and Gilbert, J. Convex Anal. 23, 2016). A round solves for the change a of the multipliers with
// the penalty eps/2 sum t a^2, by Newton steps with an exact line search (Li and Swetits, SIAM J.
// Optim. 7, 1997).
//   x = clamp(v, L, U),  v = d (1 + A'a_total + nu),  nu: the one multiplier with 1'x = n.
// nu is solved inside every evaluation, so every x has the total n. Each x is the point nearest to d
// for its own margins, so only the margins must converge.
GregResult greg_solve(CalibState& st) {
    static constexpr double kRound   = 1e-13;  // rounding level of a margin sum, relative to n (about 1000 ulp)
    static constexpr double kTry     = 1e-6;   // eps of the first step: one step solves a problem without active bounds
    static constexpr double kPenalty = 1e-1;   // first eps when bounds are active
    static constexpr double kShrink  = 1e-2;   // eps of the next round, while a round gains less than a factor of 10
    static constexpr double kNear    = 0.15;   // the same once curved: that quadratic holds only near its point
    static constexpr double kSolved  = 1e-16;  // a round is solved: squared residual relative to the squared shift
    static constexpr double kSearch  = 1e-6;   // line search: part of the first slope that may be left
    static constexpr double kKeep    = 0.1;    // a shorter step hit a bound at once: the matrix keeps the old free cells
    static constexpr double kCert    = 1e-9;   // proved relative distance to the smallest chi2 at the exit
    static constexpr double kProof   = 1e-3;   // the same when the fit stops: any value below 1 proves that no x meets t
    static constexpr double kInf     = std::numeric_limits<double>::infinity();
    GregResult res;
    res.base.status = RK_ERR_NOCONV;
    const double tol = convergence_abs_tol(st.convergence_cfg, st.tol_abs);
    const CellTable& ct = *st.cells;
    std::vector<double> d, L, U;
    double hi_eff;
    std::vector<int> off;
    int nct;
    if (solver_setup_ct(st, d, hi_eff, L, U, off, nct, res) != RK_OK) return res;
    const int M = ct.M_cell, K = st.K;
    const size_t nn = static_cast<size_t>(nct);
    const double n = st.n;

    // t: target masses; p: their Pearson weights; w: design masses; r: change of 1 + A'a per unit of nu.
    std::vector<double> t(nn), p(nn), na(K), S(nn), a(nn, 0.0), g(nn), y(nn), z(nn), da(nn), J(nn), N(nn * nn),
                        w(M), D(M), v(M), du(M, 0.0), r(M), X(M), X1(M);
    std::vector<signed char> side(M, 0), side1(M);  // -1 at L, 1 at U, 0 inside
    for (int k = 0; k < K; k++)
        for (int j = 0; j < st.cat_counts[k]; j++) t[off[k] + j] = st.targets[k][j] * n;
    for (size_t i = 0; i < nn; i++) p[i] = t[i] > 0.0 ? std::max(t[i], kMetricEps) : 0.0;
    // Target 0 (the rule of sinkhorn): its cells stay at L; they hold more only when the others are full.
    std::vector<char> zero(M, 0);
    double room = 0.0;
    bool design_fits = true;  // the design keeps the rule of target 0
    for (int k = 0; k < K; k++)
        for (int c = 0; c < M; c++) zero[c] |= ct.g_per_cell[k][c] >= 0 && t[off[k] + ct.g_per_cell[k][c]] == 0.0;
    for (int c = 0; c < M; c++) room += zero[c] ? L[c] : std::min(U[c], n);
    for (int c = 0; c < M; c++) {
        U[c] = std::max(L[c], std::min(U[c], n));
        if (zero[c] && room >= n) { design_fits &= d[c] <= L[c]; U[c] = L[c]; }
        if (!zero[c] && room < n) { design_fits &= d[c] >= U[c]; L[c] = U[c]; }
        // A lighter cell is lost in the rounding of its margins; its multiplier would not be resolved.
        // shortcut: such cells share a target equally, use extended-range multipliers if that matters.
        w[c] = d[c] > 0.0 ? std::max(d[c], kRound * n) : 0.0;
    }

    // A margin with missing rows: t follows the weight D of its categories (row S_j - t_j D). Its chi2
    // n sum (S_j / D - t_j)^2 / t_j is not convex: D also stands below. The first rounds take D = n below;
    // that is enough when a solution exists. Once the targets are proved out of reach (curved), each round
    // minimizes the quadratic that has the value and the slope of the chi2 at the last point (S0, D0):
    // rows f (S_j - t_j D0 - m_j (D - D0)), m_j = S0_j / D0, f = n / D0, divided by t_j n.
    const bool any_na = std::count(ct.has_na.begin(), ct.has_na.end(), 1) > 0;
    bool curved = false;
    std::vector<double> m(nn), f(nn, 1.0), D0(K, 0.0);
    std::vector<const double*> rows(K);
    for (int k = 0; k < K; k++) {
        rows[k] = m.data() + off[k];
        std::copy(st.targets[k], st.targets[k] + st.cat_counts[k], m.begin() + off[k]);
    }
    CalibState model = st;
    model.targets = rows.data();
    auto set_targets = [&] {
        for (int k = 0; k < K; k++) {
            if (!ct.has_na[k]) continue;
            const double tot = margin_total(ct, k, S.data() + off[k], st.cat_counts[k], 0.0);
            for (int j = 0; j < st.cat_counts[k]; j++) {
                t[off[k] + j] = m[off[k] + j] * (tot - D0[k]) + st.targets[k][j] * D0[k];
            }
        }
    };
    auto set_model = [&] {  // at the margins S; the chi2 leaves out the same categories (compute_cell_metrics)
        for (int k = 0; k < K; k++) {
            const double tot = margin_total(ct, k, S.data() + off[k], st.cat_counts[k], n);
            D0[k] = std::max(tot, kRound * n);  // keeps f finite; the rows below still have the shares of S
            for (int j = 0; j < st.cat_counts[k]; j++) {
                const size_t i = off[k] + j;
                t[i] = st.targets[k][j] * D0[k];
                p[i] = st.targets[k][j] * n > kMetricEps ? st.targets[k][j] * n : 0.0;
                if (ct.has_na[k]) { m[i] = S[i] / tot; f[i] = n / D0[k]; }
            }
        }
    };
    auto miss = [&](size_t i) { return p[i] > 0.0 ? f[i] * (t[i] - S[i]) : 0.0; };  // the residual of row i
    auto all_weighted = [&] {  // no margin is empty at the rounding level
        for (int k = 0; k < K; k++)
            if (ct.has_na[k] && !(margin_total(ct, k, S.data() + off[k], st.cat_counts[k], 0.0) > kRound * n)) return false;
        return true;
    };
    // With row bounds a cell has the pieces of its rows: X = R(v), and only the part free1 of w moves.
    // shortcut: a row lighter than kRound of its cell counts as that heavy, as a light cell does (w above).
    RowBounds rb;
    rb.build(ct, st.n, st.weights, st.min_weight, hi_eff, st.bounds_mode, L, U, kRound);
    std::vector<double> free_w(M), free1(M);
    std::vector<int> at0(rb.at);  // the pieces of v
    double nu = 0.0;
    // X1 = clamp(v + w (s du + nu), L, U) with total n: Newton on a piecewise linear function, in a bracket.
    auto evaluate = [&](double s) {
        double lo = -kInf, hi = kInf, move = 0.0;
        LostStep lost;
        for (;;) {
            double f = n, h = 0.0;
            for (int c = 0; c < M; c++) {
                const double x = v[c] + w[c] * (s * du[c] + nu);
                side1[c] = !(x > L[c]) ? -1 : !(x < U[c]) ? 1 : 0;
                X1[c] = side1[c] < 0 ? L[c] : side1[c] > 0 ? U[c] : x;
                free1[c] = side1[c] == 0 ? w[c] : 0.0;
                if (rb.on) {
                    const int p = rb.piece(c, x);
                    X1[c] = rb.fixed[p] + rb.slope[p] * x;
                    free1[c] = w[c] * rb.slope[p];
                    side1[c] = rb.slope[p] > 0.0 ? 0 : p == rb.start[c] ? -1 : 1;
                }
                f -= X1[c];
                h += free1[c];
            }
            if (std::fabs(f) <= 0x1p-52 * M * n) return;
            (f > 0.0 ? lo : hi) = nu;
            move = !lost(f, h) ? f / h : std::isfinite(hi - lo) ? kInf : std::copysign(2.0 * move, f);
            double next = nu + move;
            if (!(h > 0.0)) {  // every cell is on a bound: go to the first cell that leaves it
                next = f > 0.0 ? kInf : -kInf;
                double wc = kInf;
                for (int c = 0; c < M; c++) {
                    double edge = f > 0.0 ? L[c] : U[c];
                    if (rb.on) {  // the first row that leaves its bound
                        const int p = rb.at[c] + (f > 0.0);
                        if (p == rb.start[c] || p == rb.start[c + 1]) continue;
                        edge = rb.from[p];
                    } else if (!(w[c] > 0.0 && L[c] < U[c]) || side1[c] != (f > 0.0 ? -1 : 1)) continue;
                    const double at = (edge - v[c]) / w[c] - s * du[c];
                    if (f > 0.0 ? at < next : at > next) { next = at; wc = w[c]; }
                }
                next += f / wc;
            }
            if (!(next > lo && next < hi)) next = lo + 0.5 * (hi - lo);
            if (!(next > lo && next < hi)) {  // no double lies between: the free cells take the rest
                for (int c = 0; c < M; c++) {
                    if (side1[c] != 0) continue;
                    const double x0 = X1[c];
                    X1[c] = std::clamp(x0 + f, L[c], U[c]);
                    f -= X1[c] - x0;
                }
                return;
            }
            nu = next;
        }
    };
    auto accept = [&](double s) {  // true when a cell changed its piece
        bool changed = false;
        for (int c = 0; c < M; c++) {
            v[c] += w[c] * (s * du[c] + nu);
            changed |= side[c] != side1[c];
        }
        changed |= at0 != rb.at;
        at0 = rb.at;
        X.swap(X1);
        free_w.swap(free1);
        side.swap(side1);
        return changed;
    };
    MarginGroups sum_A(ct, K, st.cat_counts);
    std::vector<double> mult(nn), e(nn + K);
    auto spread = [&](double c0, const std::vector<double>& m_in, std::vector<double>& out) {  // c0 + A'm
        mult = m_in;
        if (curved) for (size_t i = 0; i < nn; i++) mult[i] *= f[i];
        row_multipliers(model, ct, off.data(), mult.data());
        sum_A.spread(c0, mult.data(), out.data());
    };
    double nu_round = 0.0;
    bool keep = false;
    auto start = [&] {  // at the design masses, without multipliers
        nu = 0.0;
        nu_round = 0.0;
        keep = false;
        std::fill(a.begin(), a.end(), 0.0);
        v = w;
        evaluate(0.0);
        accept(0.0);
    };
    start();
    BestExit be(st, ct, d, &X, &sum_A);  // every Newton iterate is a candidate
    be.design_left &= design_fits;

    double eps = kTry, eps_min = 0.1 * kRound;  // a smaller eps is lost in the rounding of N
    // N loses the light cells in the rounding of the heavy ones, so its solve is only a preconditioner.
    // The margins S see every cell: while the cells keep their pieces the steps are conjugate gradient
    // steps, with the factor of Polak and Ribiere.
    std::vector<double> prev(nn, 0.0), g_prev(nn, 0.0);  // the last direction and its residual
    double dn_prev = 0.0, plain = 0.0;  // its nu, and its slope before the conjugate part; 0: start again
    double dn = 0.0, schur = 0.0, last_gap = kInf, last_bound = kInf;
    bool factor = true;
    int step = 0;
    while (step < st.inner_max_iter) {
        bool ray = false;  // this step follows the multiplier change of the last round
        sum_A.sums(X.data(), S.data(), na.data());
        double gap = 0.0, rest = 0.0;  // Pearson chi2; squared residual of the round
        set_targets();
        for (size_t i = 0; i < nn; i++) {
            g[i] = miss(i);
            if (!(p[i] > 0.0)) continue;
            gap += g[i] * g[i] / p[i];
            g[i] -= eps * p[i] * a[i];
            rest += g[i] * g[i] / p[i];
        }
        if (step > 0 && rest <= std::max(kSolved * gap, kRound * kRound * n)) {  // the round is solved
            if (curved) {
                set_model();
                factor = true;
                gap = 0.0;
                for (size_t i = 0; i < nn; i++) if (p[i] > 0.0) gap += miss(i) * miss(i) / p[i];
            }
            // Upper bound of chi2/2 - min chi2/2: the linear program max e'(z - X), L <= z <= U, 1'z = n,
            // with e = A'(t - S)/p + eps nu (Frank-Wolfe gap). It is 0 at the closest fit.
            for (size_t i = 0; i < nn; i++) y[i] = p[i] > 0.0 ? miss(i) / p[i] : 0.0;
            spread(eps * nu_round, y, r);
            double down = 0.0, up = 0.0, ex = 0.0, top = 0.0, at = -kInf;  // at: the largest r of a free cell
            for (int c = 0; c < M; c++) {
                if (!(w[c] > 0.0)) continue;
                if (side[c] == 0) at = std::max(at, r[c]);
                if (r[c] < 0.0) { down += r[c] * (L[c] - X[c]); continue; }
                up += r[c] * (U[c] - X[c]);
                ex += r[c] * X[c];
                top = std::max(top, r[c]);
            }
            double bound = down + std::min(up, n * top - ex);
            const bool flat  = gap >= (1.0 - kCert) * last_gap && eps <= eps_min;  // no better fit, last eps
            if (bound > (flat ? kProof : kCert) * gap && std::isfinite(at)) {
                // sum (z - X) = 0, so r - at in place of r gives a bound too. The free cells then have no
                // term with U, so rounding of their r does not grow with the cap.
                double tight = 0.0, sum = 0.0;
                for (int c = 0; c < M; c++) {
                    sum += X[c];
                    if (w[c] > 0.0) tight += (r[c] - at) * (r[c] > at ? U[c] - X[c] : L[c] - X[c]);
                }
                bound = std::min(bound, tight + std::fabs(at * (n - sum)));
            }
            const bool exact = bound <= kRound * n;                   // no more digits in the margins
            const bool met   = be.best.best_metric < tol;
            // bound is the most that e'(z - X) reaches, and a z that meets t needs e'(z - X) = gap: bound < gap
            // proves that none exists (.7: room for rounding; .9 was no faster). A late switch costs
            // time: the rounds before it aim at another point, and a small eps makes them slow.
            // D = 0 solves the rows S_j = t_j D as well, so the closest x can leave a margin empty. The chi2 does not
            // depend on D: the curved rounds start again at the design masses, and the margin keeps its weight.
            const bool done = (exact && (met || flat)) || (curved ? flat || 2.0 * bound <= kProof * (gap - 2.0 * bound)
                                                                  : bound <= (flat ? kProof : kCert) * gap);
            const bool emptied = any_na && !curved && !all_weighted();
            if (any_na && !curved && !met && (emptied ? exact || done : gap > kRound * n && bound < 0.7 * gap)) {
                curved = true;
                last_gap = last_bound = kInf;
                if (emptied) {
                    eps = kPenalty;
                    start();
                    sum_A.sums(X.data(), S.data(), na.data());
                    set_model();
                    factor = true;
                }
                continue;
            }
            // Curved: to first order no weights lower the chi2 by more than kProof of it, or a round at the last eps
            // gained nothing (flat), a stall that rounding causes. Neither proves the smallest chi2.
            if (done) break;
            if ((eps > kTry && !curved) || bound > 0.1 * last_bound) {
                // At the last eps a round moves the multiplier of a light cell by too little, always in the
                // same direction: go on in that direction without a penalty.
                ray = flat;
                if (ray) { da = a; dn = nu_round; }
                factor |= eps > eps_min;
                eps = std::max((curved ? kNear : kShrink) * eps, eps_min);
            }
            last_gap = gap;
            last_bound = bound;
            for (size_t i = 0; i < nn; i++) g[i] = miss(i);
            std::fill(a.begin(), a.end(), 0.0);
            nu_round = 0.0;
            plain = 0.0;
        }
        step++;
        if (factor || ray) plain = 0.0;
        if (factor && !ray) {  // N = A D A' + eps P, scaled to a unit diagonal
            for (int c = 0; c < M; c++) D[c] = std::max(free_w[c], keep ? D[c] : 0.0);
            sum_A.normal_equations(D.data(), N.data(), nn, e.data());
            normal_rows(model, ct, off.data(), N.data(), nn, e.data(), nullptr, 0.0);
            if (curved) for (size_t i = 0; i < nn; i++) {
                e[i] *= f[i];
                for (size_t j = i; j < nn; j++) N[i * nn + j] *= f[i] * f[j];
            }
            for (size_t i = 0; i < nn; i++) {
                z[i] = e[i];
                J[i] = p[i] > 0.0 ? 1.0 / std::sqrt(N[i * nn + i] + eps * p[i]) : 0.0;
            }
            for (size_t i = 0; i < nn; i++) {
                for (size_t j = i + 1; j < nn; j++) N[i * nn + j] *= J[i] * J[j];
                N[i * nn + i] = 1.0;
            }
            if (cholesky_factor_shifted(N.data(), nn) != RK_OK) { res.base.failed = "Cholesky factorization"; break; }
            // nu moves with a so that the total stays: z = -N^-1 A D 1, r = 1 + A'z, and the Schur
            // complement as a sum of squares.
            for (size_t i = 0; i < nn; i++) z[i] *= -J[i];
            cholesky_solve(N.data(), nn, z.data());
            schur = 0.0;
            for (size_t i = 0; i < nn; i++) { z[i] *= J[i]; schur += eps * p[i] * z[i] * z[i]; }
            spread(1.0, z, r);
            for (int c = 0; c < M; c++) schur += r[c] * D[c] * r[c];
        }
        if (!ray) {
            dn = 0.0;
            for (size_t i = 0; i < nn; i++) { y[i] = g[i] * J[i]; dn += z[i] * g[i]; }
            dn = schur > 0.0 ? dn / schur : 0.0;
            cholesky_solve(N.data(), nn, y.data());
            double change = 0.0, now = 0.0, ahead = 0.0;
            for (size_t i = 0; i < nn; i++) {
                da[i] = y[i] * J[i] + dn * z[i];
                change += da[i] * (g[i] - g_prev[i]);
                now += da[i] * g[i];
            }
            const double b = change > 0.0 && plain > 0.0 ? change / plain : 0.0;
            for (size_t i = 0; i < nn; i++) ahead += (da[i] + b * prev[i]) * g[i];
            if (b > 0.0 && ahead > 0.0 && std::isfinite(ahead)) {  // else the plain direction
                for (size_t i = 0; i < nn; i++) da[i] += b * prev[i];
                dn += b * dn_prev;
            }
            prev = da; dn_prev = dn; g_prev = g; plain = now;
        }
        double slope = 0.0, q = 0.0, most = kInf;
        for (size_t i = 0; i < nn; i++) {
            slope += da[i] * g[i];
            if (!ray) q += eps * p[i] * da[i] * da[i];
        }
        spread(dn, da, du);
        if (ray)  // a change of 1 / kRound moves the lightest cell by n
            for (int c = 0; c < M; c++) most = std::min(most, 1.0 / (kRound * std::fabs(du[c])));

        // Root of f(s) = slope - s q - sum du (x(s) - x(0)), decreasing and piecewise linear: Newton in a bracket.
        double s = 1.0, lo = 0.0, hi = kInf;
        nu = 0.0;
        LostStep lost;
        for (;;) {
            evaluate(s);
            double f = slope - s * q, m0 = 0.0, m1 = 0.0, h = q;
            for (int c = 0; c < M; c++) {
                double moved = X1[c] - X[c];
                m0 += free1[c];
                m1 += free1[c] * du[c];
                if (rb.on) {
                    const double dv = w[c] * (s * du[c] + nu);
                    moved = 0.0;
                    rb.walk(at0[c], rb.at[c], v[c], v[c] + dv, dv,
                            [&](int p, double, double, double len) { moved += rb.slope[p] * len; });
                } else if (side1[c] == 0) {  // from the distance to the bound, not from two rounded masses
                    moved = w[c] * (s * du[c] + nu) + (side[c] == 0 ? 0.0 : v[c] - X[c]);
                }
                f -= du[c] * moved;
            }
            if (std::fabs(f) <= kSearch * std::fabs(slope) || (f > 0.0 && s >= most)) break;
            (f > 0.0 ? lo : hi) = s;
            const double mean = m0 > 0.0 ? m1 / m0 : 0.0;
            for (int c = 0; c < M; c++) h += free1[c] * (du[c] - mean) * (du[c] - mean);
            double next = s + f / h;
            if (lost(f, h) || !(next > lo && next < hi)) next = std::isfinite(hi) ? lo + 0.5 * (hi - lo) : 2.0 * s;
            if (!(next > lo && next < hi)) break;  // the bracket is one rounding step wide
            next = std::min(next, std::max(most, s));
            nu -= mean * (next - s);
            s = next;
        }
        if (!ray) {
            for (size_t i = 0; i < nn; i++) a[i] += s * da[i];
            nu_round += s * dn + nu;
        }
        const bool kept = keep;
        keep = s < kKeep;
        factor = accept(s) || (kept && !keep) || (ray && factor);
        be.offer(X, step);
        if (step == 1 && factor) {  // bounds are active: start again with a large penalty, which finds them in few steps
            eps = kPenalty;
            start();
        }
    }

    const bool unit = st.bounds_mode == RK_BOUNDS_UNIT;
    std::vector<double> design;
    newton_exit(st, be, res, step, &design);
    // The run goes on after a fit, to the point nearest to the design: the winner says when the fit was reached.
    if (res.base.status == RK_OK) res.base.convergence_iter = res.base.best_iter;
    double dist = 0.0;  // greg's own objective: the design distance of the returned weights
    if (!unit) be.score(be.best.best_weights);  // cell mode: the cell masses of the exit
    const double* wt = unit ? st.weights : be.exit_cells().data();
    const double* w0 = unit ? design.data() : d.data();
    for (int i = 0; i < (unit ? st.n : M); i++)
        if (w0[i] > 0.0) dist += (wt[i] - w0[i]) / w0[i] * (wt[i] - w0[i]);
    res.base.convergence_solver_objective = dist;
    return res;
}

} // namespace lbw
