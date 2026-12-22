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

// oris_soft (ALM) exit projection: X becomes the exact KL box projection of the cell masses X
// onto sum X = n within [L_cell, U_cell] (kl_box_project_all).
inline void oris_alm_project(std::vector<double>& X, std::vector<int>& idx,
                             const std::vector<double>& L_cell,
                             const std::vector<double>& U_cell, int n) {
    const std::vector<double> V = X;
    double g = 1.0;
    kl_box_project_all(V.data(), 1.0, X.data(), idx.data(), static_cast<int>(X.size()),
                       static_cast<double>(n), L_cell.data(), U_cell.data(), g);
}

// GH #1 S2b: cell sums of the weights oris_exit (oris_finalize.cpp) returns for
// cell masses X, computed at cell level for a check score in O(M_cell): bound_cell_mass
// on the exit box L_exit/U_exit (fixed per solve), as in finalize_weights_buf in either
// bounds mode. The ALM projection of oris_exit is the same projection, so one is enough here;
// only a degenerate total, which bound_cell_mass leaves unscaled, needs it first. Equal to the
// returned cell sums up to the rounding of the projection and of the expansion: per cell at
// most n_c / 2 units of 2^-1074 for subnormal rows and about n_c / 2 ulps of the largest row
// otherwise. Writes Y (M_cell), returns sum Y.
// idx: M_cell scratch. g: multiplier of the projection, kept from one sweep to the next as
// its start (kl_box_project_all).
inline double oris_exit_cells(const CalibState& st, const CellTable& ct,
                              const std::vector<double>& X,
                              const std::vector<double>& X_init,
                              const std::vector<double>& L_exit,
                              const std::vector<double>& U_exit, bool alm_active,
                              std::vector<double>& Y, std::vector<int>& idx,
                              double& g) {
    const int M = ct.M_cell;
    auto bound = [&](const std::vector<double>& Z) {
        return bound_cell_mass(Z.data(), X_init.data(), M, st.n, L_exit.data(), U_exit.data(),
                               idx, g, Y.data());
    };
    if (!bound(X) && alm_active) {
        std::vector<double> P = X;
        oris_alm_project(P, idx, L_exit, U_exit, st.n);
        bound(P);
    }
    const double* y = Y.data();
    double s = 0.0;
#pragma omp simd reduction(+:s)
    for (int c = 0; c < M; c++) s += y[c];
    return s;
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
