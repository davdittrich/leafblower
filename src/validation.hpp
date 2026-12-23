#pragma once
#include "leafblower.h"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>

namespace lbw {

// The one owner of the list of algorithms that implement accelerate:
// raking (SQUAREM) and greenkhorn (SRAA).
// validate_calibrate_inputs rejects accelerate=1 for every other algorithm.
bool accelerate_supported(rk_algorithm_t alg);

// GH1-F23: the one owner of the list of algorithms that take metric l1_weight.
// validate_calibrate_inputs rejects the metric for every other one.
bool l1_weight_supported(rk_algorithm_t alg);

// The one input check of a calibration. Returns RK_OK, RK_ERR_BADARG or RK_ERR_INFEAS (a target above 0 for a
// category without rows). On an error, sets result->status and result->message if result != nullptr.
int validate_calibrate_inputs(int n, int K,
    const double* weights, const int32_t** group_ids,
    const int* cat_counts, const double** targets,
    const rk_params_t* p, rk_result_t* result);

} // namespace lbw
