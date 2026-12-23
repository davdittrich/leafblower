#include "calib_validate.hpp"
#include <cmath>
#include <vector>
#include <cstring>
#include <cstdio>

namespace lbw {

int calib_validate_preentry(const CellTable& ct,
                             const CalibState& st,
                             rk_result_t* result,
                             const double* X_init,
                             int n_cats_total)
{
    auto fail = [&](int code, const char* msg) -> int {
        if (result) {
            result->status = code;
            std::strncpy(result->message, msg, 255);
            result->message[255] = '\0';
        }
        return code;
    };

    // 1. n_cats_total capacity check (before any allocation)
    if (n_cats_total > kNCatsTotalMax) {
        char msg[256];
        std::snprintf(msg, sizeof(msg),
            "n_cats_total=%d exceeds limit %d; use method='oris' or 'raking'",
            n_cats_total, kNCatsTotalMax);
        return fail(RK_ERR_BADARG, msg);
    }

    // CR-D2 (j7x8.2): reject non-finite bounds before they propagate to NaN
    // per-cell bounds (lo*n_per_cell) and garbage weights returned as RK_OK. The R
    // bridge reaches only this pre-entry path (not validation.cpp). min_weight must
    // be finite; max_weight may be +Inf (legal unbounded) but not NaN.
    if (!std::isfinite(st.min_weight))
        return fail(RK_ERR_BADARG, "min_weight must be finite");
    if (std::isnan(st.max_weight))
        return fail(RK_ERR_BADARG, "max_weight must not be NaN");

    // Compute per-cell bounds
    double sum_L = 0.0, sum_U = 0.0;

    for (int c = 0; c < ct.M_cell; c++) {
        // 2a. Empty cell guard (before cell_box: cell mode with hi = +Inf gives NaN for n_c = 0)
        if (ct.n_per_cell[c] == 0) {
            char msg[256];
            std::snprintf(msg, sizeof(msg),
                "cell %d has n_per_cell=0 — cannot calibrate an empty cell", c);
            return fail(RK_ERR_BADARG, msg);
        }

        // The cell box comes from its one owner, with the RAW max_weight (may be +Inf).
        double L_c, U_c;
        cell_box(ct, c, st.min_weight, st.max_weight, st.bounds_mode, L_c, U_c);

        // 2b. L_c <= U_c
        if (L_c > U_c + 1e-12) {
            char msg[256];
            std::snprintf(msg, sizeof(msg),
                "cell %d: L_c=%.17g > U_c=%.17g (min_weight > max_weight)", c, L_c, U_c);
            return fail(RK_ERR_BADARG, msg);
        }

        // 3a. X_init[c] negative — must catch before the zero-cell check below
        if (X_init != nullptr && X_init[c] < 0.0) {
            char msg[256];
            std::snprintf(msg, sizeof(msg),
                "X_init[c=%d]=%.6g is negative — initial weights must be non-negative",
                c, X_init[c]);
            return fail(RK_ERR_BADARG, msg);
        }

        // 3b. X_init[c]==0 && L_c>0 → structural infeasibility (strict: any positive
        // floor is out of reach of a multiplicative solver)
        if (X_init != nullptr && X_init[c] <= 0.0 && L_c > 0.0) {
            char msg[256];
            std::snprintf(msg, sizeof(msg),
                "cell %d: X_init=0 but L_c=%.4g > 0; multiplicative solver cannot "
                "move zero cell above lower bound", c, L_c);
            return fail(RK_ERR_INFEAS, msg);
        }

        sum_L += L_c;
        sum_U += U_c;
    }

    // 3c. Structural zero-start margin: a category with target > 0 whose cells all
    // have X_init <= 0 can never gain mass under a multiplicative update. Shared by
    // every preentry caller so no method returns RK_OK with the start weights
    // unchanged.
    if (X_init != nullptr) {
        for (int k = 0; k < st.K; k++) {
            std::vector<char> has_mass(static_cast<size_t>(st.cat_counts[k]), 0);
            for (int c = 0; c < ct.M_cell; c++) {
                const int j = ct.g_per_cell[k][c];  // -1 = NA
                if (j >= 0 && X_init[c] > 0.0) has_mass[j] = 1;
            }
            for (int j = 0; j < st.cat_counts[k]; j++) {
                if (st.targets[k][j] > 0.0 && !has_mass[j]) {
                    char msg[256];
                    std::snprintf(msg, sizeof(msg),
                        "infeasible: margin %d category %d has target %.4g > 0 but no "
                        "positive start weight (structural zero)",
                        k + 1, j + 1, st.targets[k][j]);
                    return fail(RK_ERR_INFEAS, msg);
                }
            }
        }
    }

    // 4. Total capacity vs target mass n
    const double n = static_cast<double>(st.n);
    const double slack = sum_n_slack(st.n);  // every term is >= 0, so the sums do not cancel
    if (sum_L - n > slack) {
        char msg[256];
        std::snprintf(msg, sizeof(msg),
            "sum(L_c)=%.17g > n=%.17g: lower bounds exceed total target mass", sum_L, n);
        return fail(RK_ERR_INFEAS, msg);
    }
    if (n - sum_U > slack) {
        char msg[256];
        std::snprintf(msg, sizeof(msg),
            "sum(U_c)=%.17g < n=%.17g: upper bounds cannot contain total target mass", sum_U, n);
        return fail(RK_ERR_INFEAS, msg);
    }

    return RK_OK;
}

} // namespace lbw
