#pragma once
#include <cstdint>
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
                                std::vector<double>& L, std::vector<double>& U) noexcept {
    L.resize(ct.M_cell); U.resize(ct.M_cell);
    for (int c = 0; c < ct.M_cell; c++) cell_box(ct, c, lo, hi, mode, L[c], U[c]);
}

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
