#ifndef LEAFBLOWER_H
#define LEAFBLOWER_H

#ifdef __cplusplus
extern "C" {
#endif

#include <stddef.h>  /* size_t */
#include <stdint.h>  /* int32_t, int64_t */

/* Bounds enforcement mode (appended field in rk_params_t; default RK_BOUNDS_CELL) */
typedef enum {
    RK_BOUNDS_CELL = 0,  /* cell-aggregate bounds (current default; may violate per-obs) */
    RK_BOUNDS_UNIT = 1   /* per-observation strict bounds: kl_box_project fills each cell; the cell box counts only design-weight>0 rows at max_weight (cell_box) */
} rk_bounds_mode_t;

/* ── Overlay enums ── */
typedef enum { RK_SCHED_ROUND_ROBIN = 0, RK_SCHED_GREEDY = 1 } rk_scheduler_t;

/* ── End overlay enums ── */

/* ── Return codes ── */
#define RK_OK           0  /* Converged: the returned weights meet the selected criterion */
#define RK_ERR_NOCONV   1  /* Numerical failure or a rejected result; never a spent budget */
#define RK_ERR_INFEAS   2  /* Infeasible: a positive target without mass, bounds that cannot hold n, or a total that is not n */
#define RK_ERR_BADARG   3  /* Invalid argument */
#define RK_ERR_BUDGET   4  /* max_iterations spent before the convergence criterion was met */
#define RK_ERR_STALL    5  /* stopped early without progress; the selected metric misses its tolerance */
#define RK_ERR_BEST_REACHED 6  /* oris: stopped before the budget; best candidate reached, misses the tolerance */
#define RK_ERR_INTERRUPTED  7  /* poll_fn asked for a stop; the weights are undefined */

/* ── Algorithm selector ── */
typedef enum {
    RK_ALG_AUTO   = 0,   /* oris, then newton_kl when it can still help */
    RK_ALG_ORIS  = 1,
    /* 2 = removed (was RK_ALG_LBFGSB) */
    RK_ALG_RAKING    = 3,
    RK_ALG_SINKHORN  = 4,
    RK_ALG_CHEBYSHEV = 5,
    RK_ALG_GREG      = 6,
    /* 7 = removed (was RK_ALG_GRAKE) */
    /* 8 = removed (was RK_ALG_ORIS_SOFT) */
    RK_ALG_GREENKHORN = 9,   /* greedy coordinate-descent IPF (autumn::harvest style) */
    RK_ALG_LOGIT      = 10,  /* logit-link Newton calibration: two-sided KL distance to the design weights inside the bounds */
    RK_ALG_NEWTON_KL  = 11   /* damped Newton on the dual of the bounded KL problem */
} rk_algorithm_t;

/* ── Calibration parameters ── */
typedef struct {
    double          min_weight;      /* default 0.0; must be finite and >= 0 */
    double          max_weight;      /* default 5.0 */
    int             inner_max_iter;  /* step cap of every solver, the oris warm-start sweeps of
                                       * chebyshev and the refinement steps of oris included;
                                       * >= 1, default 500 */
    double          tol_abs;         /* convergence tolerance, default 1e-6.
                                       * Limit of the selected metric when the convergence rule names none. */
    rk_algorithm_t  algorithm;       /* default RK_ALG_AUTO */
    int             verbose;         /* 0=silent, 1=progress, 2=debug */
    void            (*log_fn)(const char* msg, void* ctx);
    void*           log_ctx;
    rk_bounds_mode_t bounds_mode;  /* default RK_BOUNDS_CELL */
    /* ── Overlay knobs ── */
    rk_scheduler_t    scheduler;        /* default RK_SCHED_ROUND_ROBIN; RK_SCHED_GREEDY for RK_ALG_RAKING only, else RK_ERR_BADARG */
    /* ── End overlay knobs ── */
    /* ── Convergence config ── */
    double pct_tol;          /* threshold for IMPROVEMENT/PLATEAU rules (default 0.001) */
    double absolute_tol;     /* threshold for THRESHOLD rule + stop_when secondary (default 0.0) */
    int    metric;           /* CalibMetric: -1=default of the method (rk_params_init): 3 for greg, 0 for chebyshev and logit, 6 for all others; 0=MAX_ERR 1=MEAN_ERR 2=KL 3=CHI2 4=GRAKE_NORM 5=L1_WEIGHT (RK_ERR_BADARG for greg, chebyshev, logit, greenkhorn) 6=MARGINAL_KL */
    int    rule;             /* CalibRule: 0=THRESHOLD 1=IMPROVEMENT 2=PLATEAU */
    int    stop_when;        /* 0=ANY 1=ALL */
    /* ── End convergence config ── */
    int             accelerate;         /* extrapolation (raking, greenkhorn): 1=on, 0=off, -1=default of the method (raking on, greenkhorn off) */
    double          ridge_lambda;       /* Tikhonov ridge on dual λ; 0.0 = off.
                                          * newton_kl: added to the Hessian diagonal before scaling and Cholesky.
                                          * No other solver reads it. */
    int             (*poll_fn)(void* ctx);  /* NULL, or called at most every .1 s; a return != 0 ends the run with
                                             * RK_ERR_INTERRUPTED. It must return: no longjmp, no exception */
    void*           poll_ctx;
} rk_params_t;

/* ── Result ── */
typedef struct {
    int             status;          /* RK_OK / RK_ERR_* */
    int             iterations;      /* outer iterations completed */
    double          max_error;       /* max calibration error of the returned weights */
    rk_algorithm_t  algorithm_used;  /* actual algorithm run (never RK_ALG_AUTO) */
    char            message[256];    /* null-terminated status message */
    int             n_bounds_violated;  /* cell-mode diagnostic: count of w_i outside bounds (no action) */
    int             n_bounds_clamped;   /* unit-mode action: count of w_i the box projection moved to a bound */
    /* ── Extended quality metrics ── */
    double mean_error;       /* L1-over-margins */
    double kl;               /* max KL across margins */
    double chi2;             /* total chi-square */
    double l1_weight_change;   /* sum|dX|/n of the last sweep, of the returned one with the metric l1_weight; logit: from the design */
    double grake_norm;         /* survey::grake normalized residual max_k|misfit|/(1+|pop|) */
    int    convergence_metric; /* CalibMetric at exit (0=MAX_ERR...) */
    int    convergence_rule;   /* CalibRule at exit (0=THRESHOLD...) */
    double convergence_tol;    /* threshold that fired */
    int    convergence_iter;   /* iteration at convergence; -1 unless status 0 */
    double best_error;         /* selected metric (convergence_metric) of the returned weights */
    int    best_iter;          /* iteration of the returned weights, 0 = the start weights */
    double convergence_solver_objective;  /* solver's mathematical objective at best_iter */
    double          margin_kl;       /* sum of the KL over all margins (metric marginal_kl) */
    /* Of the returned weights; NaN when they are not finite, and for RK_ERR_INFEAS and RK_ERR_BADARG */
    double          weight_kl;               /* KL divergence from equal weights: mean of w log w, for sum n */
    double          design_effect;           /* Kish (1965), as rk_design_effect */
    double          effective_observations;  /* n / design_effect */
    /* ── End extended quality metrics ── */
} rk_result_t;

/*
 * Design effect result (Kish 1965 + Henry & Valliant 2015 Eq 3.5).
 * Computed by rk_design_effect; populated entirely on success.
 */
typedef struct {
    double deff_K;        /* Kish (1965) Eq 2.4: n * Σw² / [Σw]². Always finite. */
    double deff_H;        /* H&V (2015) Eq 3.5: deff_K · σ̂²_u / σ̂²_y. NaN only if
                             outcome=NULL; when K==0 it equals deff_K (not NaN). */
    char   message[128];  /* Diagnostic string, set on RK_ERR_BADARG only. */
} rk_design_effect_result_t;

/*
 * Compute Kish + H&V design effects in a single C entry.
 *
 * weights[n]       Calibrated weights. All-finite, no NA, each >= 0, sum > 0.
 * outcome[n]       Outcome variable. All-finite, no NA. Pass NULL for Kish-only.
 *                  out->deff_H = NaN.
 * group_ids[K][n]  group_ids[k][i] in 0..cat_counts[k]-1, as for rk_calibrate but without -1.
 *                  Pass NULL when K=0 or outcome=NULL.
 * cat_counts[K]    Number of levels per margin (>= 1); a level can have no rows. Pass NULL when K=0.
 * n                Number of observations (>= 1).
 * K                Number of calibration margins (>= 0).
 *
 * Returns: RK_OK or RK_ERR_BADARG (out->message set).
 */
int rk_design_effect(
    const double* weights,
    const double* outcome,           /* nullable */
    const int32_t* const* group_ids, /* nullable when outcome=NULL or K=0 */
    const int*    cat_counts,        /* nullable when outcome=NULL or K=0 */
    int n, int K,
    rk_design_effect_result_t* out
);

/* Fill *p with safe defaults */
void rk_params_init(rk_params_t* p);

/* Zero-initialize *r (memset); call before passing to rk_calibrate */
void rk_result_init(rk_result_t* r);

/*
 * Calibrate survey weights in-place.
 *   n          : number of observations
 *   K          : number of calibration margins
 *   weights    : [n] on input = design weights, each finite and >= 0 (a negative
 *                weight returns RK_ERR_BADARG naming the first such row). Any
 *                positive scale is valid: the run scales them to sum n after the
 *                checks of the arguments.
 *                on output = calibrated weights. They sum to n within rounding
 *                (n * gamma_{4n+17}, gamma_k = k u / (1 - k u), u = 2^-53) for every
 *                status except RK_ERR_INFEAS, RK_ERR_BADARG, RK_ERR_INTERRUPTED and
 *                non-finite weights
 *   group_ids  : [K] array of pointers; group_ids[k][i] in {-1, 0..cat_counts[k]-1}
 *   cat_counts : [K] number of categories per margin
 *   targets    : [K] array of pointers; targets[k][j] = target proportion for cat j
 *   params     : calibration parameters (NULL = use defaults)
 *   result     : output result struct (NULL = ignore)
 * Returns one of: RK_OK, RK_ERR_NOCONV, RK_ERR_INFEAS, RK_ERR_BADARG,
 * RK_ERR_INTERRUPTED (poll_fn), RK_ERR_BUDGET (max_iterations spent before the criterion was met), RK_ERR_STALL
 * (stopped early without progress) or RK_ERR_BEST_REACHED (oris:
 * stopped before the budget; the best candidate is returned and misses the
 * tolerance). The solver's status is returned unchanged, except that the shared exit
 * check returns RK_ERR_NOCONV for non-finite weights and RK_ERR_INFEAS for a total
 * that is not n.
 *
 * C++17 note: [[nodiscard]] (LBW_NODISCARD) is applied to the rk_calibrate
 * DEFINITION in c_api.cpp, not to this header declaration. It is therefore
 * honoured only within c_api.cpp's own translation unit and is NOT visible to
 * external callers that compile against this C99-clean header alone.
 */
int rk_calibrate(
    int n, int K,
    double* weights,
    const int32_t** group_ids,
    const int* cat_counts,
    const double** targets,
    const rk_params_t* params,
    rk_result_t* result
);

#ifdef __cplusplus
}
#endif

#ifdef __cplusplus
static_assert(RK_ALG_AUTO == 0, "memset(0) default must equal RK_ALG_AUTO");
#endif

#endif /* LEAFBLOWER_H */
