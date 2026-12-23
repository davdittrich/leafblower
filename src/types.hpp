#pragma once
#include <chrono>
#include <cstddef>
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

// The one table of algorithm names, indexed by rk_algorithm_t; both bridges read it. Slots 2, 7 and 8 stay empty.
// The names are the values of algorithm_used in the R result.
inline constexpr const char* kAlgNames[] = {
    "",           // 0 = RK_ALG_AUTO
    "oris",       // 1 = RK_ALG_ORIS
    "",           // 2 = (removed lbfgsb slot)
    "raking",     // 3 = RK_ALG_RAKING
    "sinkhorn",   // 4 = RK_ALG_SINKHORN
    "chebyshev",  // 5 = RK_ALG_CHEBYSHEV
    "greg",       // 6 = RK_ALG_GREG
    "",           // 7 = deprecated GRAKE
    "",           // 8 = (removed oris_soft slot)
    "greenkhorn", // 9 = RK_ALG_GREENKHORN
    "logit",      // 10 = RK_ALG_LOGIT
    "newton_kl",  // 11 = RK_ALG_NEWTON_KL
};
inline constexpr int kAlgNamesLen = 12;
static_assert(RK_ALG_NEWTON_KL == 11,
    "lbw::kAlgNames table needs update on enum change");
static_assert(sizeof(kAlgNames) / sizeof(kAlgNames[0]) == 12,
    "lbw::kAlgNames must cover all 12 enum slots 0..11");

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

// Names of CalibMetric, in enum order, as in harvest().
inline constexpr const char* kMetricNames[] = {"max_err", "mean_err", "kl", "chi2", "grake_norm", "l1_weight", "marginal_kl"};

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
    double convergence_solver_objective = std::numeric_limits<double>::infinity();
    bool   out_of_reach        = false;    // oris: proven that no weights within the caps meet the targets
    const char* failed         = nullptr;  // the part of a step that failed numerically; dispatch_solver writes the text
};
// ── End CalibResult ───────────────────────────────────────────────────────────

/// The result of dispatch_solver: the CalibResult part of the solver plus what the bridges report.
struct DispatchResult : CalibResult {
    rk_algorithm_t alg_used            = RK_ALG_ORIS;
    int            n_bounds_violated   = 0;
    int            n_bounds_clamped    = 0;
    char           solver_message[256] = {};
    bool           auto_retry          = false;  // status 1, 4 or 6 before the returned-total check (auto_solve)
    double         lm_mu_final         = 0.0;    // newton_kl only
};

/// The one path of both bridges: checks the input, solves, and fills *result with its text (rk_calibrate). dres holds
/// what the C result has no field for: lm_mu_final. category_rows, when given: K arrays that get the number of rows of
/// each category, unless the status is RK_ERR_BADARG.
int calibrate(int n, int K, double* weights, const int32_t** group_ids, const int* cat_counts, const double** targets,
              const rk_params_t* params, rk_result_t* result, DispatchResult& dres, int* const* category_rows = nullptr);

/// Writes base + the number (0, 1, ... in the order of first use) of the i-th value to code[i] and returns how many
/// distinct values there are. A value is width (4 or 8) bytes at values + i * stride; two values are equal when their
/// bits are. Stops with limit + 1 at more than limit distinct values, and with -1 when it has too little memory.
int number_distinct(const void* values, int width, std::ptrdiff_t stride, int n, int base, int limit, int* code) noexcept;

struct CellTable;

/// Thrown by CalibState::poll, caught by lbw::calibrate only.
struct Interrupted {};

struct CalibState {
    int n;
    int K;
    double* weights;                   // caller-owned, n elements
    const int32_t** group_ids;        // caller-owned, K pointers to n int32_t elements
    const int* cat_counts;            // caller-owned, K elements
    const double** targets;           // caller-owned, K pointers to cat_counts[k] doubles
    const CellTable* cells = nullptr; // of group_ids and the design weights, one table for all solvers of a run
    double min_weight;
    double max_weight;
    double tol_abs;
    int inner_max_iter;
    int verbose;
    bool oris_auto_selected   = false;  // set by auto_solve; used for verbose prefix
    rk_bounds_mode_t bounds_mode = RK_BOUNDS_CELL;  /* P3.1: per-obs vs cell-aggregate bounds */
    // ── Overlay config ──
    SchedulerMode        scheduler = SchedulerMode::ROUND_ROBIN;  // margin order of raking
    CalibConvergenceCfg  convergence_cfg;
    int                  accelerate = -1;  // 1 on, 0 off, below 0 the default of the method: raking on, greenkhorn off
    double               ridge_lambda      = 0.0;   // Tikhonov ridge on dual λ: newton_kl only, H[k,k]+=; 0=off
    // ── End overlay config ──
    void (*log_fn)(const char* msg, void* ctx);
    void* log_ctx;
    int (*poll_fn)(void* ctx) = nullptr;
    void* poll_ctx = nullptr;
    mutable std::chrono::steady_clock::time_point next_poll{};

    /// Ends the run when the caller wants that. Every loop of a solver reaches it: through BestExit::score or by itself.
    void poll() const {
        if (!poll_fn) return;
        const auto now = std::chrono::steady_clock::now();
        if (now < next_poll) return;
        next_poll = now + std::chrono::milliseconds(100);
        if (poll_fn(poll_ctx) != 0) throw Interrupted{};
    }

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
