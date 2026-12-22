#pragma once
#include "leafblower.h"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace lbw {

// Validate inputs for rk_calibrate. Returns RK_OK or RK_ERR_BADARG.
// On RK_ERR_BADARG, sets result->status and result->message if result != nullptr.
// This is the single source of truth for input validation — called from both
// c_api.cpp (rk_calibrate C ABI path) and r_bridge.cpp (direct C++ path).
// The one owner of the list of algorithms that implement accelerate (SRAA).
// validate_calibrate_inputs rejects accelerate=1 for every other algorithm.
bool accelerate_supported(rk_algorithm_t alg);

// GH1-F23: the one owner of the list of algorithms that take metric l1_weight.
// validate_calibrate_inputs rejects the metric for every other one. newton_kl still judges it
// as max_err (dispatch_solver).
bool l1_weight_supported(rk_algorithm_t alg);

int validate_calibrate_inputs(int n, int K,
    const double* weights, const int32_t** group_ids,
    const int* cat_counts, const double** targets,
    const rk_params_t* p, rk_result_t* result, rk_algorithm_t alg);

} // namespace lbw
