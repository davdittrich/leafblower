#pragma once
#include "types.hpp"

namespace lbw {

struct NewtonCalibResult {
    CalibResult base;
    double lm_mu_final = 0.0;  // damping after the last step
    int    n_bounds_violated = 0;  // see finalize_weights_buf
    int    n_bounds_clamped  = 0;
    char   message[256] = {0};
};

NewtonCalibResult newton_calibrate(CalibState& st);

} // namespace lbw
