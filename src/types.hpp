#pragma once
#include <cstdint>
#include <limits>
#include <vector>
#include "leafblower.h"   /* rk_bounds_mode_t */
#ifndef LBW_NO_R
#  include <R_ext/Print.h>
#else
#  include <cstdio>
#endif

namespace lbw {

// ── Overlay config ──────────────────────────────────────────────────
enum class SchedulerMode : int { ROUND_ROBIN = 0, GREEDY = 1 };
// ── End overlay config ─────────────────────────────────────────────

enum class CalibMetric : int {
    METHOD_DEFAULT = -1,  // not named by the caller; dispatch_solver sets default_metric(alg)
    MAX_ERR    = 0,
    MEAN_ERR   = 1,
    KL         = 2,
    CHI2       = 3,
    GRAKE_NORM   = 4,
    L1_WEIGHT    = 5,
    MARGINAL_KL  = 6    // Σ_k Σ_j t_kj log(t_kj / achieved_kj) — calibration quality
};

enum class CalibRule : int {
    THRESHOLD   = 0,
    IMPROVEMENT = 1,
    PLATEAU     = 2
};
enum class CalibStopWhen : int { ANY = 0, ALL = 1 };

struct CalibConvergenceCfg {
    double        pct_tol      = 0.001;
    double        absolute_tol = 0.0;
    CalibMetric   metric       = CalibMetric::MAX_ERR;
    CalibRule     rule         = CalibRule::IMPROVEMENT;
    CalibStopWhen stop_when    = CalibStopWhen::ANY;
};

// ── CalibResult: shared base fields present in every solver result struct ────
// Solver structs embed CalibResult and add solver-specific extras (message,
// n_factorizations, ORIS internals, etc.).
// Invariant: no ORIS-private diagnostics here.
struct CalibResult {
    int    status              = RK_ERR_NOCONV;
    int    iterations          = 0;
    double max_error           = 1.0;   // 1.0 is the dominant existing default
    double mean_error          = 0.0;
    double kl                  = 0.0;
    double marginal_kl         = 0.0;   // sum over the margins, of the returned weights
    double chi2                = 0.0;
    double l1_weight_change    = 0.0;
    double grake_norm          = 0.0;
    int    convergence_metric  = 0;
    int    convergence_rule    = 1;
    double convergence_tol     = 0.001;
    int    convergence_iter    = -1;
    double best_error          = std::numeric_limits<double>::infinity();
    int    best_iter           = 0;
    std::vector<double> best_weights;
    double convergence_solver_objective = std::numeric_limits<double>::infinity();
};
// ── End CalibResult ───────────────────────────────────────────────────────────

struct CalibState {
    int n;
    int K;
    double* weights;                   // caller-owned, n elements
    const int32_t** group_ids;        // caller-owned, K pointers to n int32_t elements
    const int* cat_counts;            // caller-owned, K elements
    const double** targets;           // caller-owned, K pointers to cat_counts[k] doubles
    double min_weight;
    double max_weight;
    double tol_abs;
    int inner_max_iter;
    int verbose;
    bool oris_auto_selected   = false;  // true iff AUTO routing selected ORIS; used for verbose prefix
    rk_bounds_mode_t bounds_mode = RK_BOUNDS_CELL;  /* P3.1: per-obs vs cell-aggregate bounds */
    // ── Overlay config ──
    SchedulerMode        scheduler = SchedulerMode::ROUND_ROBIN;  // margin order of raking
    CalibConvergenceCfg  convergence_cfg;
    int                  accelerate = -1;  // 1 on, 0 off, below 0 the default of the method: raking on, greenkhorn off
    double               ridge_lambda      = 0.0;   // Tikhonov ridge on dual λ: newton_kl only, H[k,k]+=; 0=off
    // ── End overlay config ──
    void (*log_fn)(const char* msg, void* ctx);
    void* log_ctx;

    void log(const char* msg) const {
        if (verbose <= 0) return;
        if (log_fn) {
            log_fn(msg, log_ctx);
        } else {
#ifndef LBW_NO_R
            REprintf("%s\n", msg);
#else
            fprintf(stderr, "%s\n", msg);
#endif
        }
    }
};

} // namespace lbw
