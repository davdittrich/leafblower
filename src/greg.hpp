#pragma once
#include "types.hpp"
#include "cell_table.hpp"

namespace lbw {

struct GregResult {
    CalibResult base;
    // ── GREG-specific extras ──
    // Set in greg.cpp:
    // convergence_solver_objective = the design distance sum (x - d)^2 / d of the returned weights.
    char   message[256]                 = {};
    // CR-D11 (j7x8.11): cell-mode per-obs bound-violation diagnostic (count-only)
    // / unit-mode count of rows moved to a bound.
    int    n_bounds_violated            = 0;
    int    n_bounds_clamped             = 0;
    // ── End extras ──
};

// Linear calibration (GREG, Deville and Sarndal 1992): the cell masses nearest to the design in
// sum (x - d)^2 / d that meet the targets within the bounds, by Newton steps on an augmented Lagrangian.
// When no masses in the bounds meet the targets: the smallest metric chi2 (status 5), while the cells of a zero-target
// category stay at their minimum. With missing rows that chi2 is not convex, and the result is a point where no
// direction lowers it.
GregResult greg_solve(CalibState& st);

} // namespace lbw
