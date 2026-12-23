#pragma once
// Cyclic margin steps on the dual of the capped calibration problem, and the guarded over-relaxed
// step between two sweeps. The solution has the form X_c = clamp(D_c exp(sum_k lf[k, g_kc]), L_c, U_c); in
// unit mode RowBounds takes the place of the clamp where row bounds act inside a cell.
// The dual h(lf) = B sum_kj t_kj lf_kj - sum_c phi_c(lf) is concave, with slope
//   h'(lf; d) = B sum_kj t_kj d_kj - sum_c X_c e_c,   e_c = the sum of d over the slots of cell c.
// A margin with missing rows has one more slot, for the cells without a category. Its log factor is
// kept at sum_j t_kj lf_kj (named_mass), so h covers S_j = t_j D together with the fixed total B.

#include "lbw_math.hpp"
#include "calib_dispatch.hpp"
#include "calib_linalg.hpp"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <utility>
#include <vector>

namespace lbw {

struct DualSweep {
    static constexpr int    kHist = 5;         // differences of the over-relaxed step
    static constexpr int    kBlock = 256;      // cells per block of the passes
    static constexpr int    kLanes = 4;        // partial sums per category
    static constexpr double kMinLive = 1e-250, kMaxLive = 1e250;

    const CalibState& st;
    const CellTable& ct;
    const std::vector<double>& D;              // design cell masses
    const int M;
    const double B;                            // total mass
    std::vector<int> off;                      // slot of category j of margin k: off[k] + j; the last one is "missing"
    int C = 0;                                 // number of slots
    std::vector<double> t, T;                  // target shares and masses per slot; 0 for "missing" and zero targets
    std::vector<char> hold;                    // cells of a zero-target category: they stay at L
    int n_live = 0;                            // cells with design mass that can move
    std::vector<double> L, U;                  // the box; U = L for a held cell
    RowBounds rows;                            // unit mode: the row bounds inside a cell, on top of the box
    std::vector<double> lf, lf_in;             // log factors now and at the start of the sweep
    std::vector<double> X;                     // D exp(sum lf) before the bounds; 0 for a held cell
    bool in_range = true;                      // every live X of the last sweep lies in [kMinLive, kMaxLive]
    bool unreachable = false;                  // proven: no masses within the box meet the targets
    int kp = -1;                               // margin whose factors f still wait for X
    std::vector<double> f, sums, log_D, y, d;  // scratch
    std::vector<double> ends, steps;           // rings of the last kHist + 1 sweep ends and sweep steps
    int n_hist = 0;

    DualSweep(const CalibState& st_, const CellTable& ct_, const std::vector<double>& D_)
        : st(st_), ct(ct_), D(D_), M(ct_.M_cell), B(ct_.W_input), off(st_.K + 1, 0), hold(M, 0), X(D_), y(M) {
        int nj_max = 0;
        for (int k = 0; k < st.K; k++) {
            off[k + 1] = off[k] + st.cat_counts[k] + 1;
            nj_max = std::max(nj_max, st.cat_counts[k]);
        }
        C = off[st.K];
        for (auto* v : {&t, &T, &lf, &lf_in, &d}) v->assign(C, 0.0);
        f.assign(nj_max + 1, 1.0);
        sums.assign(static_cast<std::size_t>(kLanes) * (nj_max + 1), 0.0);
        ends.assign(static_cast<std::size_t>(kHist + 1) * C, 0.0);
        steps = ends;
        // The scaled target decides what a zero target is: a positive share can round to 0 here.
        for (int k = 0; k < st.K; k++) {
            bool any = false;
            for (int j = 0; j < st.cat_counts[k]; j++) {
                T[off[k] + j] = st.targets[k][j] * B;
                if (T[off[k] + j] > 0.0) t[off[k] + j] = st.targets[k][j];
                else any = true;
            }
            if (!any) continue;
            for (int c = 0; c < M; c++) {
                const int j = ct.g_per_cell[k][c];
                if (j >= 0 && !(T[off[k] + j] > 0.0)) hold[c] = 1;
            }
        }
        for (int c = 0; c < M; c++) {
            if (hold[c]) X[c] = 0.0;
            n_live += X[c] > 0.0;
        }
        compute_cell_bounds(ct, st.min_weight, resolve_hi(st), st.bounds_mode, L, U);
        for (int c = 0; c < M; c++) if (hold[c]) U[c] = L[c];
        // shortcut: a sweep raises a factor by at most the ratio target / mass, so a row that must grow by more than
        // 1e20 against its cell would need the whole budget. With a cell of such rows the weights meet the targets
        // and the caps, but are not always the closest ones; newton_kl has no such limit.
        rows.build(ct, st.n, st.weights, st.min_weight, resolve_hi(st), st.bounds_mode, L, U, 1e-20);
    }
    /// y = the bounded masses of the cells b .. b + m with the masses x before the bounds.
    inline void bound(const double* x, double* y, int b, int m) noexcept {
        if (rows.on) { rows.masses(x, y, b, m); return; }
        const double *l = L.data() + b, *h = U.data() + b;
#pragma omp simd
        for (int c = 0; c < m; c++) y[c] = std::min(std::max(x[c], l[c]), h[c]);
    }
};

/// out[c] = the sum of v over the slots of cell b0 + c, c < m.
inline void slot_sums(const DualSweep& s, const double* v, int b0, int m, double* out) noexcept {
    std::fill(out, out + m, 0.0);
    for (int k = 0; k < s.st.K; k++) {
        const int* g = s.ct.g_per_cell[k].data() + b0;
        const double* vk = v + s.off[k];
        const unsigned na = static_cast<unsigned>(s.st.cat_counts[k]);
#pragma omp simd
        for (int c = 0; c < m; c++) out[c] += vk[std::min(static_cast<unsigned>(g[c]), na)];  // missing is -1
    }
}

/// Applies the waiting factors to the block of cells at b0.
inline void apply_factors(DualSweep& s, int b0, int m) noexcept {
    if (s.kp < 0) return;
    double* x = s.X.data() + b0;
    const double* f = s.f.data();
    const int* g = s.ct.g_per_cell[s.kp].data() + b0;
    const unsigned na = static_cast<unsigned>(s.st.cat_counts[s.kp]);
#pragma omp simd
    for (int c = 0; c < m; c++) {
        const double v = x[c] * f[std::min(static_cast<unsigned>(g[c]), na)];
        x[c] = v > 0.0 ? v : 0.0;  // 0 * Inf counts as 0
    }
}

/// The bounded masses per category of margin k, with "missing" last, in s.sums[0..nj]. One pass, which
/// also applies the waiting factors.
inline void margin_sums(DualSweep& s, int k) noexcept {
    constexpr int kLanes = DualSweep::kLanes;
    const int nj = s.st.cat_counts[k];
    const unsigned na = static_cast<unsigned>(nj);
    std::fill(s.sums.begin(), s.sums.end(), 0.0);
    double* lane[kLanes];  // neighbours of one category would otherwise wait for each other's addition
    for (int i = 0; i < kLanes; i++) lane[i] = s.sums.data() + i * (nj + 1);
    double yb[DualSweep::kBlock];
    for (int b = 0; b < s.M; b += DualSweep::kBlock) {
        const int m = std::min(DualSweep::kBlock, s.M - b);
        apply_factors(s, b, m);
        const int* g = s.ct.g_per_cell[k].data() + b;
        s.bound(s.X.data() + b, yb, b, m);
        int c = 0;
        for (; c + kLanes <= m; c += kLanes)
            for (int i = 0; i < kLanes; i++) lane[i][std::min(static_cast<unsigned>(g[c + i]), na)] += yb[c + i];
        for (; c < m; c++) lane[0][std::min(static_cast<unsigned>(g[c]), na)] += yb[c];
    }
    s.kp = -1;
    for (int j = 0; j <= nj; j++) lane[0][j] = (lane[0][j] + lane[1][j]) + (lane[2][j] + lane[3][j]);
}

/// One margin step, lf_j += log(T_j / S_j), S = the bounded masses. A bounded cell moves at most
/// as much as its factor, so S_j ends between its old value and T_j, and h does not fall. The factors
/// reach X with the next pass. A category is empty only at mass 0. When a factor would overflow, the whole
/// step is shortened: h is concave, so a part of a step that does not lower h does not lower it either.
inline void margin_step(DualSweep& s, int k) {
    margin_sums(s, k);
    const int nj = s.st.cat_counts[k], a0 = s.off[k];
    const double *S = s.sums.data(), *t = s.t.data() + a0, *T = s.T.data() + a0;
    NamedMass nm{};
    if (s.ct.has_na[k] && !named_mass(t, S, nj, S[nj], s.B, nm)) return;  // such a margin steps as a whole or not at all
    double d_na = 0.0, up = 0.0;
    for (int j = 0; j < nj; j++) {
        s.f[j] = 0.0;
        if (!(T[j] > 0.0 && S[j] > 0.0 && S[j] <= DBL_MAX)) continue;
        const double Tj = s.ct.has_na[k] ? t[j] * nm.c : T[j];
        s.f[j] = Tj >= DBL_MIN || !s.ct.has_na[k] ? log_ratio(Tj, S[j])
               : std::log(nm.na_factor) + (nm.log_c0 + std::log(t[j]) - std::log(S[j]));  // t_j c has lost digits
        up = std::max(up, s.f[j]);
        d_na += t[j] * s.f[j];
    }
    s.f[nj] = s.ct.has_na[k] ? d_na : 0.0;
    const double part = up > 709.0 ? 709.0 / up : 1.0;  // exp(709) < DBL_MAX
    for (int j = 0; j <= nj; j++) {
        const double dj = part * s.f[j];
        s.lf[a0 + j] += dj;
        s.f[j] = std::exp(dj);
    }
    s.kp = k;
}

/// X from lf. A mass without a cap cannot overflow: a margin step leaves it at or below the
/// target of its category. A capped one stops at exp(700), far above its cap.
inline void rebuild(DualSweep& s) {
    if (s.log_D.empty()) {
        s.log_D.resize(s.M);
        for (int c = 0; c < s.M; c++) s.log_D[c] = s.hold[c] ? -HUGE_VAL : std::log(s.D[c]);
    }
    double e[DualSweep::kBlock];
    for (int b = 0; b < s.M; b += DualSweep::kBlock) {
        const int m = std::min(DualSweep::kBlock, s.M - b);
        slot_sums(s, s.lf.data(), b, m, e);
        for (int c = 0; c < m; c++) e[c] += s.log_D[b + c];
        bulk_exp_clipped(e, s.X.data() + b, m, 700.0);
    }
}

/// Ends a sweep: applies the waiting factors and writes the bounded masses to Y. When a live mass left
/// the safe range, X comes from lf again, so a cell that lost digits or fell to 0 returns
/// with its exact mass before the score.
inline void end_sweep(DualSweep& s, std::vector<double>& Y) {
    for (bool rebuilt = false;; rebuilt = true) {
        int pos = 0;
        double lo = DBL_MAX, hi = 0.0;
        for (int b = 0; b < s.M; b += DualSweep::kBlock) {
            const int m = std::min(DualSweep::kBlock, s.M - b);
            apply_factors(s, b, m);
            const double* x = s.X.data() + b;
            s.bound(x, Y.data() + b, b, m);
#pragma omp simd reduction(+:pos) reduction(min:lo) reduction(max:hi)
            for (int c = 0; c < m; c++) {
                const double v = x[c];
                pos += v > 0.0;
                lo = std::min(lo, v > 0.0 ? v : DBL_MAX);
                hi = std::max(hi, v);
            }
        }
        s.kp = -1;
        s.in_range = pos == s.n_live && lo >= DualSweep::kMinLive && hi <= DualSweep::kMaxLive;
        if (s.in_range || rebuilt) return;
        rebuild(s);
    }
}

/// The direction s.d. Stop proof: masses X within the box that meet the targets have total B and
/// B sum t_kj d_kj = sum X_c e_c. That holds in a margin with missing rows too: S_j = t_j D gives
/// sum_j S_j d_j + (B - D) sum_j t_j d_j = B sum_j t_j d_j. So when the left side is larger than the largest
/// sum X_c e_c over the box, no such X exists. Two upper bounds: every cell at its better bound, and
/// all the mass above L in the cell with the largest e.
/// Guard (take): lf moves to lf + d when the slope of h there still points up. h is concave, so h does
/// not fall. No difference of two values of h is formed. Returns true when lf moved.
inline bool dual_move(DualSweep& s, bool take) {
    const int K = s.st.K, M = s.M;
    double gain = 0.0, size = s.B * DBL_MIN;  // as in proven_out_of_reach: a subnormal value errs by up to 2^-1075
    for (int k = 0; k < K; k++) {
        double d_na = 0.0;
        for (int i = s.off[k]; i < s.off[k + 1] - 1; i++) {
            gain += s.d[i] * s.T[i];
            size += std::fabs(s.d[i]) * std::max(s.T[i], DBL_MIN);
            d_na += s.t[i] * s.d[i];
        }
        s.d[s.off[k + 1] - 1] = s.ct.has_na[k] ? d_na : 0.0;
    }
    if (!std::isfinite(size)) return false;
    double drop = 0.0, dsize = 0.0, r1 = 0.0, r1size = 0.0, Lsum = 0.0, Le = 0.0, Lesize = 0.0, emax = -DBL_MAX;
    double e[DualSweep::kBlock], z[DualSweep::kBlock];
    for (int b = 0; b < M; b += DualSweep::kBlock) {
        const int m = std::min(DualSweep::kBlock, M - b);
        const double *x = s.X.data() + b, *l = s.L.data() + b, *h = s.U.data() + b;
        slot_sums(s, s.d.data(), b, m, e);
#pragma omp simd reduction(+:r1, r1size, Lsum, Le, Lesize) reduction(max:emax)
        for (int c = 0; c < m; c++) {
            const double v = e[c] * (e[c] > 0.0 ? h[c] : l[c]);
            r1 += v;
            r1size += std::fabs(v);
            Lsum += l[c];
            Le += l[c] * e[c];
            Lesize += l[c] * std::fabs(e[c]);
            emax = std::max(emax, h[c] > l[c] ? e[c] : -DBL_MAX);
        }
        if (!take) continue;
        bulk_exp_clipped(e, z, m, 700.0);
        double* yb = s.y.data() + b;
#pragma omp simd
        for (int c = 0; c < m; c++) yb[c] = z[c] * x[c];  // the point that is stored
        s.bound(yb, z, b, m);
#pragma omp simd reduction(+:drop, dsize)
        for (int c = 0; c < m; c++) {
            const double w = e[c] * z[c];
            drop += w;
            dsize += std::fabs(w);
        }
    }
    const double eps = (static_cast<double>(M) + s.C + 8.0) * DBL_EPSILON;  // bounds the rounding of every sum here
    const double tol = std::max(1e-10, eps), r2 = emax * (s.B - Lsum) + Le;
    if (gain - r1 > tol * (size + r1size) || gain - r2 > tol * (size + std::fabs(emax) * s.B + Lesize)) {
        s.unreachable = true;
        return false;
    }
    if (!take || !(gain - drop >= eps * (size + dsize))) return false;
    s.X.swap(s.y);
    for (int i = 0; i < s.C; i++) s.lf[i] += s.d[i];
    return true;
}

/// Between two sweeps: stores the last sweep, tests the stop proof on its step when a log factor moved by
/// more than 1 (only a run without a solution keeps doing that), and from the third sweep on tries one
/// longer step d that recombines the last kHist + 1 sweeps (Anderson extrapolation: least squares over
/// the differences of the sweep steps, weighted by the target shares). dual_move accepts or rejects d;
/// the history stays in both cases. Returns true when lf moved.
inline bool over_relax(DualSweep& s) {
    constexpr int kH = DualSweep::kHist, kRing = kH + 1;
    if (s.unreachable) return false;
    const int C = s.C, p = s.n_hist % kRing;
    double *G = &s.ends[static_cast<std::size_t>(p) * C], *F = &s.steps[static_cast<std::size_t>(p) * C];
    double big = 0.0;
    for (int i = 0; i < C; i++) {
        G[i] = s.lf[i];
        F[i] = s.lf[i] - s.lf_in[i];
        big = std::max(big, std::fabs(F[i]));
    }
    s.n_hist++;
    if (big > 1.0) {
        std::copy(F, F + C, s.d.begin());
        dual_move(s, false);
        if (s.unreachable) return false;
    }
    const int q = std::min(s.n_hist - 1, kH);
    if (q < 1 || !s.in_range) return false;
    const double *fp[kRing], *gp[kRing];  // 0 = the newest
    for (int a = 0; a <= q; a++) {
        const std::size_t r = static_cast<std::size_t>((p + kRing - a) % kRing) * C;
        fp[a] = &s.steps[r];
        gp[a] = &s.ends[r];
    }
    double A[kH * kH], b[kH];
    for (int a = 0; a < q; a++) {
        for (int e = 0; e <= a; e++) {
            double v = 0.0;
            for (int i = 0; i < C; i++) v += s.t[i] * (fp[a][i] - fp[a + 1][i]) * (fp[e][i] - fp[e + 1][i]);
            A[a * q + e] = A[e * q + a] = v;
        }
        b[a] = 0.0;
        for (int i = 0; i < C; i++) b[a] += s.t[i] * (fp[a][i] - fp[a + 1][i]) * fp[0][i];
    }
    // The factorization adds 2 sqrt(eps) = 3e-8 times the largest diagonal entry: the ridge of this problem.
    if (cholesky_factor_inplace(A, q) != RK_OK) return false;
    cholesky_solve(A, q, b);
    std::fill(s.d.begin(), s.d.end(), 0.0);
    for (int a = 0; a < q; a++)
        for (int i = 0; i < C; i++) s.d[i] -= b[a] * (gp[a][i] - gp[a + 1][i]);
    return dual_move(s, true);
}

}  // namespace lbw
