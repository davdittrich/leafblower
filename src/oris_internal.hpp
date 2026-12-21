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
// onto sum X = n within [L_cell, U_cell] (kl_box_project). idx: M_cell scratch.
inline void oris_alm_project(std::vector<double>& X, std::vector<int>& idx,
                             const std::vector<double>& L_cell,
                             const std::vector<double>& U_cell, int n) {
    std::iota(idx.begin(), idx.end(), 0);
    kl_box_project(X.data(), idx.data(), static_cast<int>(X.size()), static_cast<double>(n),
                   [&](int c) { return L_cell[c]; },
                   [&](int c) { return U_cell[c]; });
}

// GH #1 S2b: cell sums of the weights oris_exit (oris_finalize.cpp) returns for
// cell masses X, computed at cell level for a check score in O(M_cell): the ALM
// projection, cells with X_init = 0 at 0 (the expansion multiplier), the
// finalize_weights_buf pre-scale to n, then its bounds step over the per-cell
// ranges exit_lo/exit_hi (fixed per solve): in unit mode the post-fill cell total
// kl_box_total (exit_lo/exit_hi: kl_box_range_add over the design weights), in
// cell mode bound_cell_mass (exit_lo/exit_hi: the cell bounds). Equal to the
// returned cell sums up to rounding. Writes Y (M_cell), returns sum Y.
// idx: M_cell scratch.
inline double oris_exit_cells(const CalibState& st, const CellTable& ct,
                              const std::vector<double>& X,
                              const std::vector<double>& X_init,
                              const std::vector<double>& L_cell,
                              const std::vector<double>& U_cell, bool alm_active,
                              const std::vector<double>& exit_lo,
                              const std::vector<double>& exit_hi,
                              std::vector<double>& Y, std::vector<int>& idx) {
    const int M = ct.M_cell;
    if (alm_active) {
        std::copy(X.begin(), X.end(), Y.begin());
        oris_alm_project(Y, idx, L_cell, U_cell, st.n);
    }
    const std::vector<double>& src = alm_active ? Y : X;
    double W = 0.0;
    for (int c = 0; c < M; c++) {
        const double y = (X_init[c] > 0.0) ? src[c] : 0.0;
        Y[c] = y;
        W += y;
    }
    const bool scaled = std::isfinite(W) && W > kMinSafeTotalWeight;
    const double s = scaled ? static_cast<double>(st.n) / W : 1.0;
    const bool unit = (st.bounds_mode == RK_BOUNDS_UNIT);
    W = 0.0;
    for (int c = 0; c < M; c++) {
        double y = Y[c] * s;
        if (unit) y = kl_box_total(y, exit_lo[c], exit_hi[c]);
        Y[c] = y;
        W += y;
    }
    if (!unit && scaled && bound_cell_mass(Y, idx, exit_lo, exit_hi, static_cast<double>(st.n))) {
        W = 0.0;
        for (int c = 0; c < M; c++) W += Y[c];
    }
    return W;
}

// Trajectory diagnostics (driven by LBW_TRAJECTORY_AT / LBW_TRAJECTORY_OUT env
// vars). Definitions live in oris_trajectory.cpp (uu8r.1).
std::vector<int> parse_trajectory_iters();
void write_trajectory_csv(const std::vector<std::pair<int, double>>& samples);

// Post-loop finalization — obs expansion, bounds enforcement, best-iterate
// fallback. Called once per oris_solve() after the homotopy loop exits.
// Definition in oris_finalize.cpp (uu8r.2).
void oris_finalize(
    CalibState&                               st,
    ORISResult&                               res,
    const CellTable&                          ct,
    std::vector<double>&                      X,
    const std::vector<double>&                X_init,
    const std::vector<double>&                L_cell,
    const std::vector<double>&                U_cell,
    bool                                      alm_active,
    double                                    capacity_mu_adaptive,
    const std::vector<double>&                lambda_cell,
    const BestIterTracker&                    best,
    bool                                      absolute_tol_fired,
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
