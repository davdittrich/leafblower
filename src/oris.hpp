#pragma once
#include <vector>
#include "types.hpp"

namespace lbw {

struct ORISResult {
    CalibResult base;
    char   message[256]                 = {};  // preentry failure text (as ChebyshevResult)
    // ── ORIS-specific extras ──
    int    n_bounds_violated            = 0;   // cell-mode diagnostic: count of w_i outside bounds
    int    n_bounds_clamped             = 0;   // unit-mode action: count of w_i clamped
    // ── End ORIS-specific extras ──
};

// ORIS (Over-Relaxed Iterative Scaling; hard caps, then a margin-KL refinement). See
// docs/superpowers/specs/2026-04-23-ieppa-faithful-design.md (historical; solver renamed to ORIS).
ORISResult oris_solve(CalibState& state);

} // namespace lbw
