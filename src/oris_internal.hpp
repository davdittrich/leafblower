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
#include "calib_dispatch.hpp"  // CalibState, BestExit, kl_box_project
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

// The best cell masses of kl_refine (total n, inside the exit box), their margin KL, its tangent
// bound, and the trials taken. out_of_reach: proven that no weights within the caps meet the targets.
struct KlRefined { std::vector<double> X; double kl = 0.0, gap = 0.0; int steps = 0; bool out_of_reach = false; };
KlRefined kl_refine(const CalibState& st, BestExit be, const std::vector<double>& X0, int max_steps);

// Trajectory diagnostics (driven by LBW_TRAJECTORY_AT / LBW_TRAJECTORY_OUT env
// vars). Definitions live in oris_trajectory.cpp (uu8r.1).
std::vector<int> parse_trajectory_iters();
void write_trajectory_csv(const std::vector<std::pair<int, double>>& samples);

// Post-loop finalization — returns the best candidate of `be` (return_best) and classifies the
// status. Called once per oris_solve() after the homotopy loop exits.
// Definition in oris_finalize.cpp (uu8r.2).
void oris_finalize(
    CalibState&                               st,
    ORISResult&                               res,
    const CellTable&                          ct,
    bool                                      alm_active,
    double                                    capacity_mu_adaptive,
    const std::vector<double>&                lambda_cell,
    BestExit&                                 be,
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
