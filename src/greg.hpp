#pragma once
#include "types.hpp"
#include "cell_table.hpp"

namespace lbw {

struct GregResult {
    CalibResult base;
    // ── GREG-specific extras ──
    // Set in greg.cpp: convergence_rule=0, convergence_minimized_metric=CHI2, and
    // convergence_solver_objective = the design distance sum (x - d)^2 / d of the returned weights.
    int    M_cell                       = 0;
    char   message[256]                 = {};
    // CR-D11 (j7x8.11): cell-mode per-obs bound-violation diagnostic (count-only)
    // / unit-mode water-fill clamp count. Surfaced via has_n_bounds in r_bridge.
    int    n_bounds_violated            = 0;
    int    n_bounds_clamped             = 0;
    // ── End extras ──
};

// Linear calibration (GREG, Deville and Sarndal 1992): the cell masses nearest to the design in
// sum (x - d)^2 / d that meet the targets within the bounds, by Newton steps on an augmented Lagrangian.
// When no masses in the bounds meet the targets: the smallest Pearson chi2 of the margins (status 5).
GregResult greg_solve(CalibState& st);

} // namespace lbw
