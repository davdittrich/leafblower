#pragma once
#include <vector>
#include "types.hpp"

namespace lbw {

struct ORISResult {
    CalibResult base;
    char   message[256]                 = {};  // preentry failure text (as ChebyshevResult)
    // ── ORIS-specific extras ──
    int    M_cell                       = 0;   // compression info
    int    n_cap_active                 = 0;   // cells with W[c] != 1 at convergence
    int    n_xcur_writes_per_iter_last = 0;  // X_cur writes in the LAST linear-path
                                             // iteration (reset per iteration, y2ks.8);
                                             // 0 outside the linear path
    // Infeasibility-damping diagnostics.
    double min_alpha_seen               = 1.0; // min alpha over all sweeps (flat path)
    double final_alpha                  = 1.0; // alpha at solver exit (flat path)
    int    n_bounds_violated            = 0;   // cell-mode diagnostic: count of w_i outside bounds
    int    n_bounds_clamped             = 0;   // unit-mode action: count of w_i clamped
    // ── Overlay diagnostics ──
    int    homotopy_levels_used         = 0;
    double homotopy_final_factor        = 1.0;
    int    greedy_sweeps_taken          = 0;
    double eta_final                    = 0.0;
    // ── SOR diagnostics ──
    double sor_min_omega                = 1.0;
    int    sor_n_damped                 = 0;
    double sor_omega_mean               = 1.0;
    int    sor_any_latched              = 0;
    int    sor_n_pinned_fb              = 0;
    int    sor_n_warmup_fb              = 0;
    int    sor_n_conv_fb                = 0;
    int    sor_n_resid_grew             = 0;
    int    sor_n_monotone_cd            = 0;
    // ── ORIS internal metrics ──
    double marginal_kl_at_iter          = 0.0;
    // ── Retained result slot (ORIS has no Anderson step: always 0) ──
    int    aa_accepted_count            = 0;
    // ── ALM diagnostics (oris_soft only; zero elsewhere) ──
    double alm_capacity_mu_final        = 0.0;
    int    alm_n_growth_events          = 0;
    double alm_max_dual_norm            = 0.0;
    double alm_sum_drift                = 0.0;
    // ── Retained result slot (ORIS has no SRAA path: always false) ──
    bool   sraa_demoted                 = false;
    // ── End ORIS-specific extras ──
};

// ORIS (Over-Relaxed Iterative Scaling; paper-faithful algBCD at C=0). See
// docs/superpowers/specs/2026-04-23-ieppa-faithful-design.md (historical; solver renamed to ORIS).
ORISResult oris_solve(CalibState& state);

} // namespace lbw
