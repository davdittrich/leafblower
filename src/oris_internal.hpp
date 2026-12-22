#ifndef LBW_ORIS_INTERNAL_HPP
#define LBW_ORIS_INTERNAL_HPP

// Internal (non-public) declarations shared between oris.cpp and the cold
// translation units split out of it. NOT part of the public oris.hpp API.
// Created in leafblower-uu8r (cold-only monolith split): the hot oris_solve
// stays in oris.cpp; only cold, once-per-solve helpers move out.

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>
#include <vector>

#include "oris.hpp"            // ORISResult
#include "calib_dispatch.hpp"  // CalibState, BestIterTracker, kl_box_project
#include "cell_table.hpp"      // CellTable

namespace lbw {

// oris_soft (ALM) exit projection: exact KL box projection of the cell masses X
// onto sum X = n within [L_cell, U_cell] (kl_box_project_all, g its start). idx: M_cell scratch.
inline void oris_alm_project(std::vector<double>& X, std::vector<int>& idx,
                             const std::vector<double>& L_cell,
                             const std::vector<double>& U_cell, int n, double& g) {
    kl_box_project_all</*keep_zero=*/false>(X.data(), idx.data(), static_cast<int>(X.size()),
                                            static_cast<double>(n), L_cell.data(), U_cell.data(), g);
}

// GH #1 S2b: cell sums of the weights oris_exit (oris_finalize.cpp) returns for
// cell masses X, computed at cell level for a check score in O(M_cell): the ALM
// projection, the exit scale to n (scale_cell_masses, cells with X_init = 0 at 0),
// then the bounds step of finalize_weights_buf over the per-cell
// ranges exit_lo/exit_hi (fixed per solve): in unit mode the post-fill cell total
// kl_box_total (exit_lo/exit_hi: kl_box_range_add over the design weights), in
// cell mode bound_cell_mass (exit_lo/exit_hi: the cell bounds). Equal to the
// returned cell sums up to the rounding of the expansion: per cell at most n_c / 2 units of
// 2^-1074 for subnormal rows and about n_c / 2 ulps of the largest row otherwise. Writes Y (M_cell), returns sum Y.
// idx: M_cell scratch. g_alm, g_box: multipliers of the two projections, kept from one sweep
// to the next as their start (kl_box_project_all).
inline double oris_exit_cells(const CalibState& st, const CellTable& ct,
                              const std::vector<double>& X,
                              const std::vector<double>& X_init,
                              const std::vector<double>& L_cell,
                              const std::vector<double>& U_cell, bool alm_active,
                              const std::vector<double>& exit_lo,
                              const std::vector<double>& exit_hi,
                              std::vector<double>& Y, std::vector<int>& idx,
                              double& g_alm, double& g_box) {
    const int M = ct.M_cell;
    if (alm_active) {
        std::copy(X.begin(), X.end(), Y.begin());
        oris_alm_project(Y, idx, L_cell, U_cell, st.n, g_alm);
    }
    const std::vector<double>& src = alm_active ? Y : X;
    const bool scaled = scale_cell_masses(src.data(), X_init.data(), M, st.n, Y.data());
    const bool unit = (st.bounds_mode == RK_BOUNDS_UNIT);
    double* y = Y.data();
    const double *lo = exit_lo.data(), *hi = exit_hi.data();
    if (unit) for (int c = 0; c < M; c++) y[c] = kl_box_total(y[c], lo[c], hi[c]);
    auto total = [y, M] {
        double s = 0.0;
#pragma omp simd reduction(+:s)
        for (int c = 0; c < M; c++) s += y[c];
        return s;
    };
    if (!unit && scaled) bound_cell_mass(Y, idx, exit_lo, exit_hi, static_cast<double>(st.n), g_box);
    return total();
}

// Trajectory diagnostics (driven by LBW_TRAJECTORY_AT / LBW_TRAJECTORY_OUT env
// vars). Definitions live in oris_trajectory.cpp (uu8r.1).
std::vector<int> parse_trajectory_iters();
void write_trajectory_csv(const std::vector<std::pair<int, double>>& samples);

// Post-loop finalization — returns the best candidate (moved out of `best`): obs expansion,
// bounds enforcement, status classification. Called once per oris_solve() after the homotopy loop exits.
// Definition in oris_finalize.cpp (uu8r.2).
void oris_finalize(
    CalibState&                               st,
    ORISResult&                               res,
    const CellTable&                          ct,
    const std::vector<double>&                X_init,
    const std::vector<double>&                L_exit,
    const std::vector<double>&                U_exit,
    bool                                      alm_active,
    double                                    capacity_mu_adaptive,
    const std::vector<double>&                lambda_cell,
    BestIterTracker&                          best,
    bool                                      absolute_tol_fired,
    bool                                      log_overflow,
    double                                    sor_min_omega,
    int                                       sor_n_damped,
    double                                    sor_omega_mean,
    int                                       sor_any_latched,
    int                                       sor_n_pinned_fb,
    int                                       sor_n_warmup_fb,
    int                                       sor_n_conv_fb,
    int                                       sor_n_resid_grew,
    int                                       sor_n_monotone_cd,
    const std::vector<std::pair<int,double>>& probe_samples);

}  // namespace lbw

#endif  // LBW_ORIS_INTERNAL_HPP
