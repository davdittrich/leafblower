#pragma once
#include <cfloat>
#include <cmath>
#include "leafblower.h"
#include "cell_table.hpp"
#include "types.hpp"

namespace lbw {

// kNCatsTotalMax is defined HERE (single definition).
// calib_linalg.hpp includes this header to share the constant.
constexpr int kNCatsTotalMax = 2048;

/// GH1-F20: the ONE tolerance of "a total is n" (capacity at entry, returned weights at exit):
/// n * gamma_{4n+17}, gamma_k = k u / (1 - k u), u = 2^-53 (Higham 2002, Lemmas 3.1 and 3.3).
/// Every summed term is >= 0. Relative errors of a returned total, M cells, at most n_c rows in
/// a cell: bound_cell_mass, scale to n gamma_{M+1} and box gamma_{2M+11} (kl_box_project
/// gamma_{2M+5}, kl_box_project_all gamma_{M+11}); expand_obs gamma_{n_c+1}; unit fill
/// gamma_{2 n_c+2}; the check's own sum gamma_{n-1}. n_c <= n - M + 1 gives 4n + 17.
inline double sum_n_slack(int n) noexcept {
    const double u = 0.5 * DBL_EPSILON, k = 4.0 * n + 17.0;
    return n * (k * u / (1.0 - k * u));
}

/// True when the total W is not n within sum_n_slack (NaN and Inf included). W - n is exact
/// for W in [n/2, 2n] (Sterbenz).
inline bool total_off_n(double W, int n) noexcept {
    return !(std::fabs(W - n) <= sum_n_slack(n));
}

/**
 * Pre-entry validation for new cell-table solvers (sinkhorn, chebyshev, greg, greenkhorn).
 * Returns RK_OK, RK_ERR_BADARG, or RK_ERR_INFEAS.
 * On error, writes a human-readable message to result->message.
 *
 * Checks (in order):
 * 1. n_cats_total <= kNCatsTotalMax        → RK_ERR_BADARG  ("too many categories")
 * 2. L_c <= U_c for all cells              → RK_ERR_BADARG  with cell index
 * 3. X_init[c]==0 && L_c>0 for any cell   → RK_ERR_INFEAS  ("structural zero")
 * 3c. a category with a target above 0 whose cells all have start mass 0
 *                                          → RK_ERR_INFEAS
 * 4. sum(L_c) - n <= sum_n_slack(n) and
 *    n - sum(U_c) <= sum_n_slack(n)         → RK_ERR_INFEAS  ("total capacity"; unit mode counts only design-weight>0 rows at max_weight, see cell_box)
 * 5. |sum(T_kj) - 1| <= 1e-6 for all k   → RK_ERR_BADARG  (normalize before calling)
 *    (check 5 is enforced upstream in validate_calibrate_inputs, NOT in preentry)
 */
int calib_validate_preentry(const CellTable& ct,
                             const CalibState& st,
                             rk_result_t* result,
                             const double* X_init,
                             int n_cats_total);

} // namespace lbw
