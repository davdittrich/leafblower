#pragma once
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <cstdint>
#include <functional>
#include <type_traits>
#include <vector>
#include "leafblower.h"  // rk_bounds_mode_t

namespace lbw {

struct CellTable {
    int M_cell;                                  // number of unique cells
    std::vector<int> cell_of;                    // size n: obs i -> cell index
    std::vector<int> n_per_cell;                 // size M_cell: count per cell
    std::vector<int> n_supported_per_cell;       // size M_cell: rows with design weight > 0 (row_has_support)
    std::vector<char> has_na;                    // [K]: margin k has rows without a category
    std::vector<std::vector<int>> g_per_cell;    // [K][M_cell]: margin-k category per cell; -1 = NA, never a category index
    std::vector<double> mass;                    // size M_cell: sum of the input weights per cell
    double W_input;                              // sum of input weights
};

/// The per-row rule of the unit-mode exit (kl_box_project): a row with design weight
/// above 0 can reach the cap; any other row stays at min_weight.
inline bool row_has_support(double v) noexcept { return v > 0.0; }

/// The ONE owner of the per-cell box [L, U] of a cell of ct (L = lo * n_c).
/// Cell mode: U = hi * n_c when the cell has a row with design weight above 0 (the cell
/// mean ranges over all n_c rows), else lo * n_c (nothing can lift an unsupported cell;
/// with lo > 0, preentry check 3b stops first).
/// Unit mode: U counts only supported rows at hi (rows with design weight 0 sit at lo,
/// where the exit puts them): U = hi * n_s + lo * (n_c - n_s). A cell of zero rows is a
/// point box. With n_s = n_c the second term is exactly zero, so all-positive input gives
/// the plain hi * n_c bit for bit. hi may be +Inf (calib_validate_preentry passes the raw
/// max_weight); the n_s > 0 guard avoids 0 * Inf. In cell mode hi = +Inf with n_c = 0 gives
/// NaN, so a caller that may pass +Inf guarantees n_c > 0 (preentry checks empty cells first).
inline void cell_box(const CellTable& ct, int c, double lo, double hi,
                     rk_bounds_mode_t mode, double& L, double& U) noexcept {
    const int n_c = ct.n_per_cell[c];
    const int n_s = ct.n_supported_per_cell[c];
    L = lo * static_cast<double>(n_c);
    if (mode != RK_BOUNDS_UNIT) { U = (n_s > 0 ? hi : lo) * static_cast<double>(n_c); return; }
    U = (n_s > 0 ? hi * static_cast<double>(n_s) : 0.0)
        + lo * static_cast<double>(n_c - n_s);
}

/// Bulk fill of cell_box over all cells: resizes L and U to M_cell.
inline void compute_cell_bounds(const CellTable& ct, double lo, double hi,
                                rk_bounds_mode_t mode,
                                std::vector<double>& L, std::vector<double>& U) {
    L.resize(ct.M_cell); U.resize(ct.M_cell);
    for (int c = 0; c < ct.M_cell; c++) cell_box(ct, c, lo, hi, mode, L[c], U[c]);
}

/// True in unit mode when some cell has rows with different design weights: the row bounds then act
/// inside the cell. Rows of a cell with equal design weights always get equal weights.
inline bool rows_differ(const CellTable& ct, int n, const double* d, rk_bounds_mode_t mode) {
    if (mode != RK_BOUNDS_UNIT) return false;
    std::vector<double> first(ct.M_cell, -1.0);
    for (int i = 0; i < n; i++) {
        double& x = first[ct.cell_of[i]];
        if (x < 0.0) x = d[i];
        else if (d[i] != x) return true;
    }
    return false;
}

/// Unit mode with design weights that differ inside a cell: the mass of a cell under its ROW bounds,
///   R(Z) = min(sum_i clamp(s_i Z, lo, hi), U_c),
/// s_i the share of row i in the design mass of the cell, Z the mass without bounds. The exit gives the rows of
/// a cell the same clamp (kl_box_project), so a solver that uses R in place of clamp(Z, L_c, U_c) works on the
/// rows it returns. R is increasing and moves at most in proportion to Z. It is linear between two events (a row
/// leaves lo or reaches hi), so each cell has one table of pieces; rows of equal weight share their events.
/// The caller can tighten L_c and U_c (no mass above n, a cell of a target 0): L_c = U_c gives a constant.
/// off (on = false) when the row bounds never act inside a cell: R is then the clamp of the cell box.
struct RowBounds {
    bool on = false;
    std::vector<int> start, at;              // the pieces [start[c], start[c + 1]) of cell c, and the piece of its last Z
    std::vector<double> from, fixed, slope;  // R(Z) = fixed[p] + slope[p] Z for from[p] <= Z < from[p + 1]
    std::vector<double> in0, in1;            // R(Z) = Z on [in0, in1]

    /// light: a row with a smaller share of its cell counts as this heavy. The default keeps the mass that brings
    /// such a row to its bound inside the range of a double. The rounding of the shares can make R fall by about
    /// 2e-14 of its value at an event, which is of the size of the other rounding errors.
    void build(const CellTable& ct, int n, const double* d, double lo, double hi, rk_bounds_mode_t mode,
               const std::vector<double>& L, const std::vector<double>& U, double light = 1e-290) {
        on = (lo > 0.0 || hi < n) && rows_differ(ct, n, d, mode);
        if (!on) return;
        const int M = ct.M_cell;
        std::vector<int> end(M, 0);  // of the rows of a cell in w, once it is full
        for (int c = 1; c < M; c++) end[c] = end[c - 1] + ct.n_per_cell[c - 1];
        std::vector<double> w(n), sum(n);
        for (int i = 0; i < n; i++) w[end[ct.cell_of[i]]++] = d[i];
        start.assign(1, 0);
        for (auto* v : {&from, &fixed, &slope}) v->reserve(n + 2 * static_cast<std::size_t>(M));
        in0.assign(M, HUGE_VAL);
        in1.assign(M, -HUGE_VAL);
        const auto piece_at = [&](double z, double f, double k) { from.push_back(z); fixed.push_back(f); slope.push_back(k); };
        for (int c = 0; c < M; c++) {
            const int nc = ct.n_per_cell[c], m = ct.n_supported_per_cell[c];
            double *s = w.data() + end[c] - nc, *tail = sum.data() + end[c] - nc, D = 0.0;
            if (!std::is_sorted(s, s + nc, std::greater<double>())) std::sort(s, s + nc, std::greater<double>());
            for (int i = m; i-- > 0;) D += s[i];
            for (int i = 0; i < m; i++) s[i] = std::max(s[i] / D, light);
            piece_at(-HUGE_VAL, L[c], 0.0);
            // The rows [i, j) are free: the heavy ones reach hi first, and they also leave lo first. The sum of their
            // shares is tail[i], over [i, mid), plus back, over [mid, j): it only adds.
            int mid = 0;
            double back = 0.0;
            for (int i = 0, j = 0; i < m && U[c] > L[c];) {
                const double z = std::min(j < m ? lo / s[j] : HUGE_VAL, hi / s[i]), f0 = fixed.back(), k0 = slope.back();
                if (!(z <= DBL_MAX)) break;
                if (k0 > 0.0 && f0 + k0 * z > U[c]) { piece_at((U[c] - f0) / k0, U[c], 0.0); break; }
                while (j < m && lo / s[j] <= z) back += s[j++];
                while (i < j && hi / s[i] <= z) i++;
                if (i > mid) {
                    double t = 0.0;
                    for (int a = j; a-- > i;) tail[a] = t += s[a];
                    mid = j;
                    back = 0.0;
                }
                const double f = hi * i + lo * (nc - j);
                const bool all = i == 0 && f == 0.0;
                piece_at(z, f, all ? 1.0 : (i < mid ? tail[i] : 0.0) + back);
                if (all) { in0[c] = z; in1[c] = std::min(hi / s[0], U[c]); }
            }
            start.push_back(static_cast<int>(from.size()));
        }
        at.assign(start.begin(), start.end() - 1);
    }
    /// The piece of Z. The search starts at the piece of the last Z of the cell.
    inline int piece(int c, double Z) noexcept {
        int p = at[c];
        const int last = start[c + 1] - 1;
        while (p < last && Z >= from[p + 1]) p++;
        while (Z < from[p]) p--;
        return at[c] = p;
    }
    inline double mass(int c, double Z) noexcept {
        if (Z >= in0[c] && Z <= in1[c]) return Z;
        const int p = piece(c, Z = std::min(Z, DBL_MAX));
        return fixed[p] + slope[p] * Z;
    }
    /// R is constant below low(c) and above high(c).
    inline double low(int c) const noexcept { return start[c] + 1 < start[c + 1] ? from[start[c] + 1] : 0.0; }
    inline double high(int c) const noexcept {
        const int p = start[c + 1] - 1;
        return p > start[c] && slope[p] == 0.0 ? from[p] : DBL_MAX;
    }
    /// Calls f(p, a, b, len) for each piece p on the way from z (in piece p) to z1 = z + dz (in piece q): from a to
    /// b, len = b - a. The last len comes from the smaller of dz and z1, so its rounding error is that of the smaller.
    template <class F>
    inline void walk(int p, int q, double z, double z1, double dz, F&& f) const {
        double a = z;
        for (; p != q; p += q > p ? 1 : -1) {
            const double b = from[p + (q > p)];
            f(p, a, b, b - a);
            a = b;
        }
        f(p, a, z1, std::fabs(dz) < std::fabs(z1) ? dz + (z - a) : z1 - a);
    }
    /// X[c] = R(Z[c]) for the cells c0 .. c0 + m.
    inline void masses(const double* Z, double* X, int c0, int m) noexcept {
        const double *l = in0.data() + c0, *h = in1.data() + c0;
        double out = 0.0;
#pragma omp simd reduction(+:out)
        for (int c = 0; c < m; c++) { X[c] = Z[c]; out += (Z[c] >= l[c] && Z[c] <= h[c]) ? 0.0 : 1.0; }
        if (out > 0.0) for (int c = 0; c < m; c++) X[c] = mass(c0 + c, Z[c]);
    }
    /// x_t = R(g z_t) of the cells (nullptr: all) with sum S: Newton on a piecewise linear function, in a bracket.
    /// g: the start and the result. When S is out of reach, every row is on its bound on that side. On a range of
    /// g with the same x, g is the one nearest to 1, as in kl_box_project. A non-finite z ends the search at once.
    void project(const double* z, const int* cells, int m, double S, double* x, double& g) noexcept {
        double gl = 0.0, gh = HUGE_VAL;
        if (!(g > 0.0 && g <= DBL_MAX)) g = 1.0;
        // True when a cell moves with g next to its present value, on the side of 1.
        const auto moves = [&] {
            const double h = g * (g > 1.0 ? 1.0 - 8.0 * DBL_EPSILON : 1.0 + 8.0 * DBL_EPSILON);
            for (int t = 0; t < m; t++)
                if (z[t] > 0.0 && slope[piece(cells ? cells[t] : t, std::min(h * z[t], DBL_MAX))] > 0.0) return true;
            return false;
        };
        for (;;) {
            double C = 0.0, sv = 0.0, tot = 0.0;
            for (int t = 0; t < m; t++) {
                const int c = cells ? cells[t] : t;
                const double Z = std::min(g * z[t], DBL_MAX);
                double f = 0.0, k = 1.0;
                if (!(Z >= in0[c] && Z <= in1[c])) { const int p = piece(c, Z); f = fixed[p]; k = slope[p]; }
                x[t] = f + k * Z;
                C += f;
                sv += k * z[t];
                tot += x[t];
            }
            const double f = S - tot;
            double next = (S - C) / sv;
            // Also met when g is the root of the pieces of this pass, up to the rounding of the sums.
            const bool met = std::fabs(f) <= 4.0 * DBL_EPSILON * S || (sv > 0.0 && std::fabs(next - g) <= DBL_EPSILON * g);
            if (!(std::fabs(f) <= DBL_MAX) || (met && sv > 0.0 && (g == 1.0 || moves()))) return;
            (f > 0.0 ? gl : gh) = g;
            if (met || !(sv > 0.0)) {  // every cell is on a flat piece, which holds from g0 to g1
                double g0 = 0.0, g1 = HUGE_VAL;
                for (int t = 0; t < m; t++) {
                    const int c = cells ? cells[t] : t, p = at[c];
                    if (!(z[t] > 0.0)) continue;
                    if (p > start[c]) g0 = std::max(g0, from[p] / z[t]);
                    if (p + 1 < start[c + 1]) g1 = std::min(g1, from[p + 1] / z[t]);
                }
                if (met || !(f > 0.0 ? g1 <= DBL_MAX : g0 > 0.0)) { g = std::clamp(1.0, std::min(g0, g1), g1); return; }
                next = f > 0.0 ? g1 * (1.0 + 4.0 * DBL_EPSILON) : g0 * (1.0 - 4.0 * DBL_EPSILON);
            } else if (!(S > 0.0) && C == 0.0) {  // no floor: only g = 0 gives S = 0
                std::fill(x, x + m, 0.0);
                g = 0.0;
                return;
            }
            if (!(next > gl && next < gh))
                next = gh > DBL_MAX ? 8.0 * gl : gl > 0.0 ? std::sqrt(gl) * std::sqrt(gh) : 0.125 * gh;
            if (!(next > gl && next < gh && next >= DBL_MIN && next <= DBL_MAX)) return;
            g = next;
        }
    }
};

/// The ONE grouping rule: rows with equal category tuples form a cell, and a missing category
/// (-1) sorts after the last one. Fills cell_of and returns the number of cells.
int group_rows(int n, int K, const int32_t* const* group_ids, const int* cat_counts,
               std::vector<int>& cell_of);

// Build cell table from group_ids. Returns 0 on success, -1 on invalid dims (K > 64, or K <= 0 / n <= 0).
// Caller owns all input memory; function allocates output vectors.
// NA (group_ids[k][i] = -1) forms its own cells and stays -1 in g_per_cell. Readers skip g < 0.
int build_cell_table(int n, int K,
                     const int32_t* const* group_ids,
                     const int* cat_counts,
                     const double* weights,
                     CellTable& out);

// Maximum K supported (prevents unbounded key allocation).
inline constexpr int K_MAX = 64;

/// f(m) for 1 <= m <= kPass with m as a constant, so that the compiler unrolls the loops over the m margins of a pass.
inline constexpr int kPass = 8;
template <class F>
inline void with_width(int m, F&& f) {
    switch (m) {
        case 1: f(std::integral_constant<int, 1>{}); break;
        case 2: f(std::integral_constant<int, 2>{}); break;
        case 3: f(std::integral_constant<int, 3>{}); break;
        case 4: f(std::integral_constant<int, 4>{}); break;
        case 5: f(std::integral_constant<int, 5>{}); break;
        case 6: f(std::integral_constant<int, 6>{}); break;
        case 7: f(std::integral_constant<int, 7>{}); break;
        default: f(std::integral_constant<int, kPass>{});
    }
}

/// Build cells_per_cat[k][j] = sorted list of cell indices c where g_per_cell[k][c] == j.
/// K and cat_counts must match the CellTable that was built from the same inputs.
std::vector<std::vector<std::vector<int>>>
build_cells_per_cat(const CellTable& ct, int K, const int* cat_counts);

} // namespace lbw
