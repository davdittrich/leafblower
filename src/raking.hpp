#pragma once
#include <limits>
#include "types.hpp"
namespace lbw {
struct RakingResult {
    CalibResult base;
    char   message[256]                 = {};  // preentry failure text (as ChebyshevResult)
    // ── Raking-specific extras ──
    // +inf sentinel — every real KL objective is finite, so first-iter values
    // strictly improve the sentinel. 0.0 was a footgun for non-negative metrics.
    // CR-D11 (j7x8.11): cell-mode per-obs bound-violation diagnostic (count-only;
    // no clamp) / unit-mode count of rows moved to a bound.
    int    n_bounds_violated            = 0;
    int    n_bounds_clamped             = 0;
    // ── End extras ──
};
RakingResult raking_solve(CalibState& state);
} // namespace lbw
