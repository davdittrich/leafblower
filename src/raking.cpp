// raking.cpp - classical raking (iterative proportional fitting) with the caps inside each step.
//
// A margin step scales the current weights of every category to its target and trims them at the
// bounds (kl_box_project, the scheme of autumn and anesrake). The state is the trimmed weights: a
// weight that was trimmed forgets the factor that took it past its cap. So a run that meets the
// targets stays within the caps, but it is not the point closest to the design weights when a cap
// binds (oris gives that point).
// Unit mode with design weights that differ inside a cell: a step acts on cells, so the rows of a cell share
// one factor Z / D and are trimmed at their own caps (RowBounds). A cell forgets its factor only when all its
// rows are trimmed. A state per row would forget more: its weights were farther from the design weights.
//
// accelerate: between two sweeps SQUAREM (scheme SqS3) extrapolates the log factors of the
// categories. A jump that could move farther from a solution (Raker::jump) is halved up to three times,
// then dropped.
// The sweep after it is an ordinary one, and it counts only when it does not raise the margin KL.
//
// References:
//   Deming W. E. & Stephan F. F. (1940), Ann. Math. Stat. 11, 427-444.
//   Bregman L. M. (1967), USSR Comput. Math. Math. Phys. 7, 200-217: cyclic projections on convex
//     sets reach a common point of the sets.
//   Varadhan R. & Roland C. (2008), Scand. J. Stat. 35, 335-353.

#include "lbw_config.h"
#include "lbw_math.hpp"
#include "raking.hpp"
#include "cell_table.hpp"
#include "calib_dispatch.hpp"
#include "leafblower.h"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numeric>
#include <vector>

namespace lbw {
namespace {

struct Raker {
    const CalibState& st;
    const CellTable& ct;
    const double n;
    const std::vector<double>&L, &U;
    std::vector<double> X;             // the current weights (cell masses), inside the bounds
    RowBounds rows;
    std::vector<double> Z;             // with row bounds: X = R(Z), Z trimmed where all rows of the cell are on a bound
    std::vector<double> z, y;          // scratch
    std::vector<int> off;              // slot of category j of margin k: off[k] + j; the last one is "missing"
    std::vector<std::vector<std::vector<int>>> cells;  // per margin and category; the last list is "missing"
    std::vector<double> lo, hi, lf;    // per slot: the least and largest mass, the log factor of the last sweep
    std::vector<NamedRange> range;     // margins with missing rows only
    std::vector<double> S, T, trial;
    std::vector<int> idx;
    bool out_of_box = false;           // a category cannot reach its target within the bounds
    bool exact_lf = true;              // the last sweep has a finite log factor for every category with a target

    Raker(const CalibState& s, const CellTable& c, const std::vector<double>& D,
          const std::vector<double>& L_, const std::vector<double>& U_)
        : st(s), ct(c), n(s.n), L(L_), U(U_), X(D), off(s.K + 1, 0),
          cells(build_cells_per_cat(c, s.K, s.cat_counts)), range(s.K) {
        std::size_t big = 0;
        for (int k = 0; k < st.K; k++) {
            const int nj = st.cat_counts[k];
            off[k + 1] = off[k] + nj + 1;
            cells[k].emplace_back();
            if (ct.has_na[k]) {
                for (int c = 0; c < ct.M_cell; c++) if (ct.g_per_cell[k][c] < 0) cells[k].back().push_back(c);
                range[k] = named_range(st, ct, k, L.data(), U.data(), n);
                out_of_box |= range[k].empty();
            }
            for (int j = 0; j <= nj; j++) {
                double l = 0.0, h = 0.0;
                for (int c : cells[k][j]) { l += L[c]; h += U[c]; }
                lo.push_back(l);
                hi.push_back(h);
                big = std::max({big, cells[k][j].size(), static_cast<std::size_t>(nj + 1)});
                if (ct.has_na[k] || j == nj) continue;
                const double t = st.targets[k][j] * n;
                out_of_box |= t < l * (1.0 - 1e-9) || t > h * (1.0 + 1e-9);
            }
        }
        lf.assign(off[st.K], 0.0);
        rows.build(ct, st.n, st.weights, st.min_weight, resolve_hi(st), st.bounds_mode, L, U);
        if (rows.on) { Z = D; z.resize(ct.M_cell); y = z; }
        idx.resize(big);
        S.assign(big, 0.0);
        T = S;
    }

    /// Scales and trims the cells of one category to the total t. Returns the factor.
    double fill(int k, int j, double t, std::vector<double>& x) {
        const std::vector<int>& v = cells[k][j];
        double g = 1.0;
        if (rows.on) {
            const int m = static_cast<int>(v.size());
            for (int i = 0; i < m; i++) z[i] = Z[v[i]];
            rows.project(z.data(), v.data(), m, t, y.data(), g);
            for (int i = 0; i < m; i++) x[v[i]] = y[i];
            if (&x == &X) for (int i = 0; i < m; i++)
                if (z[i] > 0.0) Z[v[i]] = std::min(std::max(g * z[i], rows.low(v[i])), rows.high(v[i]));
            return g;
        }
        std::copy(v.begin(), v.end(), idx.begin());
        kl_box_project(x.data(), idx.data(), static_cast<int>(v.size()), t,
                       [&](int c) { return L[c]; }, [&](int c) { return U[c]; }, nullptr, &g);
        return g;
    }

    /// T = the totals of a margin with missing rows. The missing cells are one more group: c and n - c are the
    /// masses of the KL projection, held inside the box. False: a category with a target has no mass.
    bool totals_with_missing(int k) {
        const int nj = st.cat_counts[k];
        const double* t = st.targets[k];
        NamedMass m{};
        if (!named_mass(t, S.data(), nj, S[nj], n, m)) return false;
        const auto at = [&](double u) {
            for (int j = 0; j < nj; j++) T[j] = t[j] * (n * odds_share(u));
            T[nj] = n * odds_share(-u);
        };
        if (!range[k].empty()) {
            const auto odds = [&](double c) { return std::log(c) - std::log(n - c); };
            double d = 0.0;
            m.odds = named_root(odds(range[k].lo), odds(range[k].hi), m.odds, [&](double u, double& size) {
                at(u);
                trial = X;
                double s = 0.0;
                for (int j = 0; j <= nj; j++) {
                    const double tj = j < nj ? t[j] : -1.0, g = fill(k, j, T[j], trial);
                    if (tj == 0.0) continue;
                    s += tj * std::log(g);
                    size += std::fabs(tj * std::log(g));
                }
                return s; }, d);
        }
        at(m.odds);
        // The minimum weights of a category with target 0 are part of n: the other groups share the rest.
        // What they cannot hold (an empty range) goes to the categories with target 0, in the shape of their masses.
        bool share = false;
        for (int j = 0; j < nj; j++) share |= t[j] == 0.0 && (range[k].empty() || lo[off[k] + j] > 0.0);
        if (share) {
            std::iota(idx.begin(), idx.begin() + nj + 1, 0);
            kl_box_project(T.data(), idx.data(), nj + 1, n, [&](int j) { return lo[off[k] + j]; },
                           [&](int j) { return hi[off[k] + j]; }, S.data());
        }
        return true;
    }

    /// One sweep. err (greedy only) receives the largest share error that a margin had before its step.
    void sweep(const std::vector<int>& order, std::vector<double>* err) {
        std::fill(lf.begin(), lf.end(), 0.0);  // a skipped margin adds no factor
        exact_lf = true;
        for (int k : order) {
            const int nj = st.cat_counts[k];
            const double* t = st.targets[k];
            if (err || ct.has_na[k])
                for (int j = 0; j <= nj; j++) {
                    S[j] = 0.0;
                    for (int c : cells[k][j]) S[j] += X[c];
                }
            if (err) {
                const double D = margin_total(ct, k, S.data(), nj, n);
                double& e = (*err)[k] = 0.0;
                for (int j = 0; j < nj; j++) e = std::max(e, std::fabs(S[j] / D - t[j]));
            }
            if (!ct.has_na[k]) for (int j = 0; j < nj; j++) T[j] = t[j] * n;
            else if (!totals_with_missing(k)) continue;
            for (int j = 0; j <= nj; j++) {
                if (cells[k][j].empty()) continue;
                const double g = fill(k, j, T[j], X);
                if (g > 0.0 && g <= DBL_MAX) lf[off[k] + j] = std::log(g);
                else if (j == nj || t[j] > 0.0) exact_lf = false;  // a target of 0 empties its cells for good
            }
        }
    }

    /// X <- clamp(X exp(sum of the d of its categories), L, U). A cell with mass keeps some: an empty one
    /// could never grow again.
    /// Returns a lower bound of the fall of sum(Y log(Y / X) - Y + X), the KL distance to X, for every
    /// solution Y: sum(Y log(X' / X)) - sum(X' - X). The first sum is that of d over the targets, because
    /// Y meets them, less the part that the clamp takes, where Y is at most U or at least L.
    double jump(const std::vector<double>& d) {
        constexpr int kBlock = 256;
        double gain = 0.0;
        for (int k = 0; k < st.K; k++) {
            const double* v = d.data() + off[k];
            const int nj = st.cat_counts[k];
            double m = 0.0;
            for (int j = 0; j < nj; j++) m += st.targets[k][j] * v[j];
            const auto at = [&](double named) { return named * m + (n - named) * v[nj]; };
            gain += ct.has_na[k] ? std::min(at(range[k].lo), at(range[k].hi)) : n * m;
        }
        double e[kBlock], z[kBlock];
        for (int b = 0; b < ct.M_cell; b += kBlock) {
            const int m = std::min(kBlock, ct.M_cell - b);
            std::fill(e, e + m, 0.0);
            for (int k = 0; k < st.K; k++) {
                const int* q = ct.g_per_cell[k].data() + b;
                const double* v = d.data() + off[k];
                const unsigned na = static_cast<unsigned>(st.cat_counts[k]);
#pragma omp simd
                for (int c = 0; c < m; c++) e[c] += v[std::min(static_cast<unsigned>(q[c]), na)];
            }
            bulk_exp_clipped(e, z, m, 700.0);
            if (rows.on) {
                for (int c = 0; c < m; c++) {
                    double& x = Z[b + c];
                    if (!(x > 0.0)) continue;
                    const double y = x * z[c], w = std::min(std::max({y, rows.low(b + c), DBL_MIN}), rows.high(b + c));
                    const int p = rows.piece(b + c, x);  // the integral of R over log Z, from x to w
                    rows.walk(p, rows.piece(b + c, w), x, w - x, [&](int i, double u, double v, double len) {
                        if (rows.fixed[i] > 0.0) gain -= rows.fixed[i] * log_ratio(v, u);
                        gain -= rows.slope[i] * len;
                    });
                    if (w != y || e[c] > 700.0) {
                        const double cut = e[c] + std::log(x) - std::log(w);
                        gain -= cut * (cut > 0.0 ? std::min(U[b + c], n) : L[b + c]);
                    }
                    x = w;
                }
                rows.masses(Z.data() + b, X.data() + b, b, m);
                continue;
            }
            double* x = X.data() + b;
            const double *l = L.data() + b, *h = U.data() + b;
            for (int c = 0; c < m; c++) {
                if (!(x[c] > 0.0)) { x[c] = l[c]; continue; }
                const double y = x[c] * z[c], w = std::min(std::max({y, l[c], DBL_MIN}), h[c]);
                gain -= w - x[c];
                if (w != y || e[c] > 700.0) {
                    const double cut = e[c] + std::log(x[c]) - std::log(w);
                    gain -= cut * (cut > 0.0 ? std::min(h[c], n) : l[c]);
                }
                x[c] = w;
            }
        }
        return gain;
    }
};

}  // namespace

RakingResult raking_solve(CalibState& st) {
    constexpr int kCheck = 10;
    constexpr double kMaxStep = 1000.0;
    RakingResult res;
    res.base.status    = RK_ERR_NOCONV;
    res.base.max_error = 1.0;
    CellTable ct;
    std::vector<double> D, L, U;
    double cap;
    if (solver_setup_ct_base(st, ct, D, cap, L, U, res) != RK_OK) return res;

    Raker s(st, ct, D, L, U);
    BestExit be(st, ct, D);
    const bool greedy = st.scheduler == SchedulerMode::GREEDY, accel = st.accelerate != 0;
    std::vector<double> err(st.K, 0.0);
    std::vector<int> order(st.K);
    std::iota(order.begin(), order.end(), 0);
    double prev = std::numeric_limits<double>::infinity();
    FlatFit fit_flat;
    const auto moving = [&] { return !s.out_of_box && still_moving(st, ct, s.off, s.lf, 1.0, L, U); };

    // SQUAREM: two sweeps from one state give the log factors r and r + v, and
    // the next state is the present one times exp(2 (a - 1) r + (a^2 - 1) v), a = |r| / |v|.
    int in_cycle = 0;                     // sweeps of the present cycle
    std::vector<double> r, r2, d, X_kept, Z_kept, err_kept;  // r2, X_kept, err_kept: the state before the extrapolation
    CellMetrics kept;                     // the metrics of the last sweep that counted
    const auto extrapolate = [&] {
        double rr = 0.0, vv = 0.0;
        for (int k = 0; k < st.K; k++)
            for (int j = 0; j < st.cat_counts[k]; j++) {
                const int i = s.off[k] + j;
                const double v = s.lf[i] - r[i];
                rr += st.targets[k][j] * r[i] * r[i];
                vv += st.targets[k][j] * v * v;
            }
        if (!(rr > vv && vv > 0.0)) return false;
        double a = std::min(std::sqrt(rr / vv), kMaxStep);
        d.resize(r.size());
        X_kept   = s.X;
        Z_kept   = s.Z;
        r2       = s.lf;
        err_kept = err;
        // The margin KL is blind to a cell with a tiny mass: it can fall while such a cell loses what many
        // sweeps gave it. So a jump must also not move away from the solutions, as no sweep does. A shorter
        // jump often passes where the full one fails.
        for (int tries = 0; tries < 4; tries++, a = 0.5 * (a + 1.0)) {
            for (std::size_t i = 0; i < r.size(); i++)
                d[i] = (a - 1.0) * (2.0 * r[i] + (a + 1.0) * (s.lf[i] - r[i]));
            if (s.jump(d) >= 0.0) return true;
            s.X = X_kept;
            s.Z = Z_kept;
        }
        return false;
    };

    for (int iter = 1; iter <= st.inner_max_iter; iter++) {
        res.base.iterations = iter;
        bool jumped = false;
        if (accel && in_cycle == 2) { in_cycle = 0; jumped = extrapolate(); }
        // The margin with the largest error before its last step goes first. A cycle keeps its order.
        if (greedy && in_cycle == 0)
            std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return err[a] > err[b]; });
        be.X_prev = s.X;
        s.sweep(order, greedy ? &err : nullptr);
        be.score(s.X);
        double l1 = 0.0;
        for (int c = 0; c < ct.M_cell; c++) l1 += std::fabs(s.X[c] - be.X_prev[c]);
        be.cm.l1 = l1 / s.n;
        be.keep(s.X, iter);

        const bool rejected = jumped && !(be.cm.marginal_kl <= kept.marginal_kl);
        if (rejected) {
            s.X.swap(X_kept);
            s.Z.swap(Z_kept);
            s.lf.swap(r2);
            err.swap(err_kept);
            be.cm = kept;
        } else {
            kept = be.cm;
            if (!s.exact_lf) in_cycle = 0;  // no jump from a factor without a finite log
            else if (accel && in_cycle++ == 0) r = s.lf;
        }

        res.base.l1_weight_change = be.cm.l1;
        const bool check = iter == 1 || iter % kCheck == 0 || iter == st.inner_max_iter;
        if (check) {
            res.base.max_error = be.cm.errRp;
            if (st.verbose >= 1) {
                char msg[256];
                std::snprintf(msg, sizeof(msg), "raking iter %d: errRp=%.2e", iter, be.cm.errRp);
                st.log(msg);
            }
        }
        // Between the checks an accelerated run stops on success only: without a baseline no history rule fires.
        double none = std::numeric_limits<double>::infinity();
        if (check ? check_convergence(st, be.cm, prev, moving) : accel && check_convergence(st, be.cm, none)) {
            if (!s.out_of_box) mark_converged(res, st.convergence_cfg, iter, st.tol_abs);
            break;
        }
        // A tolerance alone ends no run without a solution: stop when the fit is flat since the last
        // check and the factors prove that the targets are out of reach, as greenkhorn does. The weight
        // change of a sweep can still meet its tolerance then. Sweep 1 is too early to be a base.
        if (!check || be.l1 || iter == 1) continue;
        if (fit_flat(be) && (s.out_of_box || proven_out_of_reach(st, ct, s.off, s.lf, L, U))) break;
    }
    if (res.base.status != RK_OK) res.base.status = unmet_status(res.base.iterations, st);
    regate_on_selected_metric(res.base, st,
        return_best(st, be, res.base, res.n_bounds_violated, res.n_bounds_clamped), res.base.iterations);
    return res;
}

}  // namespace lbw
