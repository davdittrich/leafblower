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
    RK_BOUNDS_UNIT = 1   /* per-observation strict bounds via intra-cell water-filling; the cell box counts only design-weight>0 rows at max_weight (cell_box) */
} rk_bounds_mode_t;

/* ── Overlay enums ── */
typedef enum { RK_SCHED_ROUND_ROBIN = 0, RK_SCHED_GREEDY = 1 } rk_scheduler_t;
typedef enum { RK_ETA_FIXED = 0, RK_ETA_TANG_DYNAMIC = 1 } rk_eta_mode_t;

/* Homotopy config (default = single level = identity).
 * enabled is derived: (n_levels > 1) — callers must not rely on an enabled field. */
typedef struct {
    int    n_levels;
    double start_factor;
    double _reserved_end_factor; /* removed GH #1 F18: ABI slot kept; zeroed by rk_params_init, never read */
    double budget_split_p;
} rk_homotopy_cfg_t;
/* ── End overlay enums ── */

/* ── Return codes ── */
#define RK_OK           0  /* Converged: improvement criterion satisfied */
#define RK_ERR_NOCONV   1  /* Numerical failure or a rejected result; never a spent budget */
#define RK_ERR_INFEAS   2  /* Infeasible: empty cell with positive target */
#define RK_ERR_BADARG   3  /* Invalid argument */
#define RK_ERR_BUDGET   4  /* max_iterations spent before the convergence criterion was met */
#define RK_ERR_STALL    5  /* stopped early without progress; the selected metric misses its tolerance */
#define RK_ERR_BEST_REACHED 6  /* oris: stopped before the budget; best candidate reached, misses the tolerance */

/* ── Algorithm selector ── */
typedef enum {
    RK_ALG_AUTO   = 0,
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
    RK_ALG_NEWTON_KL  = 11   /* Newton-KL smooth dual calibration (zero-compression regime) */
} rk_algorithm_t;

/* ── Calibration parameters ── */
typedef struct {
    double          min_weight;      /* default 0.0; must be finite and >= 0 */
    double          max_weight;      /* default 5.0 */
    int             inner_max_iter;  /* step cap of every solver, the oris warm-start sweeps of
                                       * chebyshev included; >= 1, default 500. oris with
                                       * marginal_kl: the sweeps and the refinement each count
                                       * from the sweep where the refinement starts */
    int             _reserved_outer_max_iter; /* was outer_max_iter; kept for ABI compat; ignored */
    double          tol_abs;         /* convergence tolerance, default 1e-6.
                                       * ORIS: max absolute primal error max_k max_j |S_kj/W - tau_kj|.
                                       * (L-BFGS-B reference removed) */
    rk_algorithm_t  algorithm;       /* default RK_ALG_AUTO */
    int             verbose;         /* 0=silent, 1=progress, 2=debug */
    double          epsilon;         /* deprecated: no longer read by any solver; kept for ABI compat */
    int             _reserved_lbfgs_m; /* was lbfgs_m; kept for ABI compat; ignored */
    void            (*log_fn)(const char* msg, void* ctx);
    void*           log_ctx;
    rk_bounds_mode_t bounds_mode;  /* default RK_BOUNDS_CELL */
    /* ── Overlay knobs ── */
    rk_homotopy_cfg_t homotopy;         /* default: n_levels=1 (enabled iff n_levels>1) */
    rk_scheduler_t    scheduler;        /* default RK_SCHED_ROUND_ROBIN */
    rk_eta_mode_t     eta_mode;         /* default RK_ETA_FIXED */
    double            eta_start;
    double            eta_end;
    double            eta_schedule_power;
    /* ── End overlay knobs ── */
    /* ── Convergence config ── */
    double pct_tol;          /* threshold for IMPROVEMENT/PLATEAU rules (default 0.001) */
    double absolute_tol;     /* threshold for THRESHOLD rule + stop_when secondary (default 0.0) */
    int    metric;           /* CalibMetric: 0=MAX_ERR 1=MEAN_ERR 2=KL 3=CHI2 4=GRAKE_NORM 5=L1_WEIGHT (RK_ERR_BADARG for greg, chebyshev, logit, greenkhorn) 6=MARGINAL_KL */
    int    rule;             /* CalibRule: 0=THRESHOLD 1=IMPROVEMENT 2=PLATEAU */
    int    stop_when;        /* 0=ANY 1=ALL */
    /* ── SOR config (ORIS only) ── */
    int    sor_enabled;
    int    sor_auto;
    double sor_omega_init;
    double sor_omega_min;
    double sor_omega_max;    /* recovery ceiling; default 1.5; proven (0,2) (Thibault 2021) */
    double sor_omega_fixed;  /* -1.0 = use auto */
    int    sor_burnin;
    /* omega_mode_id: 0=heuristic (0.7/1.05 nudge), 1=fixed (omega_max),
     * 2=spectral (Lehmann 2022 residual-ratio estimator). Default=2. */
    int    sor_omega_mode_id;
    double          _reserved_capacity_penalty; /* removed GH #1 F64: ABI slot kept; zeroed by rk_params_init, never read */
    /* ── End convergence/SOR config ── */
    double          _reserved_tsvd_ratio; /* removed GH #1 F12: ABI slot kept; zeroed by rk_params_init, never read */
    int             accelerate;         /* opt-in to SRAA Anderson acceleration; 0=off (default), 1=on */
    int             _pad_aa_33kz;       /* restored from _pad_accelerate after e65t.1 NO-GO removal (33kz) */
    double          _reserved_alm_penalty; /* removed GH #1 F64: ABI slot kept; zeroed by rk_params_init, never read */
    double          ridge_lambda;       /* Tikhonov ridge on dual λ; 0.0 = off.
                                          * newton_kl: added to the Hessian diagonal before scaling and Cholesky.
                                          * No other solver reads it. */
} rk_params_t;

/* ── Result ── */
typedef struct {
    int             status;          /* RK_OK / RK_ERR_* */
    int             iterations;      /* outer iterations completed */
    double          max_error;       /* max calibration error of the returned weights */
    rk_algorithm_t  algorithm_used;  /* actual algorithm run (never RK_ALG_AUTO) */
    char            message[256];    /* null-terminated status message */
    int             n_xcur_writes_per_iter_last;  /* P1.1 diagnostic */
    double          min_alpha_seen;                 /* P2.1: min alpha over all sweeps; 1.0 if never damped */
    double          final_alpha;                    /* P2.1: alpha at solver exit */
    int             n_bounds_violated;  /* cell-mode diagnostic: count of w_i outside bounds (no action) */
    int             n_bounds_clamped;   /* unit-mode action: count of w_i the box projection moved to a bound */
    /* ── Overlay diagnostics ── */
    int             homotopy_levels_used;   /* actual levels run; 1 for single-pass (n_levels=1), not 0 */
    double          homotopy_final_factor;  /* max_weight multiplier at last level */
    int             greedy_sweeps_taken;    /* greedy scheduler sweeps per last inner pass */
    double          eta_final;             /* eta of the last homotopy level; 0.0 = N/A */
    /* ── End overlay diagnostics ── */
    /* ── Extended quality metrics ── */
    double mean_error;       /* L1-over-margins */
    double kl;               /* max KL across margins */
    double chi2;             /* total chi-square */
    double l1_weight_change;   /* L1 normalized weight change Σ|Δw|/n (renamed from pct_change) */
    double grake_norm;         /* survey::grake normalized residual max_k|misfit|/(1+|pop|) */
    int    convergence_metric; /* CalibMetric at exit (0=MAX_ERR...) */
    int    convergence_rule;   /* CalibRule at exit (0=THRESHOLD...) */
    double convergence_tol;    /* threshold that fired */
    int    convergence_iter;   /* iteration at convergence; -1 unless status 0 */
    double best_error;         /* selected metric (convergence_metric) of the returned weights */
    int    best_iter;          /* iteration of the returned weights, 0 = the start weights */
    double sor_min_omega;    /* ORIS only; non-ORIS = 1.0 */
    int    sor_n_damped;     /* ORIS only; non-ORIS = 0 */
    double sor_omega_mean;   /* ORIS only; mean realized omega (adapted steps); non-ORIS = 1.0 */
    int    sor_any_latched;  /* ORIS only; 1 if any margin permanently latched (gate 10); non-ORIS = 0 */
    int    sor_n_pinned_fb;  /* ORIS only; gate-2 fallback count; non-ORIS = 0 */
    int    sor_n_warmup_fb;  /* ORIS only; gate-3 fallback count; non-ORIS = 0 */
    int    sor_n_conv_fb;    /* ORIS only; gate-4/5 fallback count; non-ORIS = 0 */
    int    sor_n_resid_grew; /* ORIS only; gate-6 fallback count; non-ORIS = 0 */
    int    sor_n_monotone_cd;/* ORIS only; gate-10 cooldown count; non-ORIS = 0 */
    double convergence_solver_objective;  /* solver's mathematical objective at best_iter */
    int    _reserved_minimized_metric;    /* removed GH #1 F89: ABI slot kept; always 0 */
    /* removed GH #1 F64 (oris_soft diagnostics): ABI slots kept; always 0 */
    double          _reserved_alm_capacity_mu_final;
    int             _reserved_alm_n_growth_events;
    double          _reserved_alm_max_dual_norm;
    double          _reserved_alm_sum_drift;
    /* ── Convergence health checks ── */
    double          metric_first_check;  /* calibration metric at first kErrCheckInterval; Inf if not set */
    double          metric_prev_check;   /* calibration metric at second-to-last check; Inf if not set */
    int             prev_check_iter;     /* iteration at which metric_prev_check was captured; -1 if not set */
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
 * data_codes[n*K]  Row-major integer-coded categorical (0-based level indices).
 *                  Pass NULL when K=0 or outcome=NULL.
 * cat_counts[K]    Number of levels per margin (>= 2). Pass NULL when K=0.
 * n                Number of observations (>= 1).
 * K                Number of calibration margins (>= 0).
 *
 * Returns: RK_OK or RK_ERR_BADARG (out->message set).
 */
int rk_design_effect(
    const double* weights,
    const double* outcome,           /* nullable */
    const int*    data_codes,        /* nullable when outcome=NULL or K=0 */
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
 *                positive scale is valid: the solve scales them to sum n at entry;
 *                a return before the solve leaves the buffer as passed.
 *                on output = calibrated weights. They sum to n within rounding
 *                (n * gamma_{4n+17}, gamma_k = k u / (1 - k u), u = 2^-53) for every
 *                status except RK_ERR_INFEAS, RK_ERR_BADARG and non-finite weights
 *   group_ids  : [K] array of pointers; group_ids[k][i] in {-1, 0..cat_counts[k]-1}
 *   cat_counts : [K] number of categories per margin
 *   targets    : [K] array of pointers; targets[k][j] = target proportion for cat j
 *   params     : calibration parameters (NULL = use defaults)
 *   result     : output result struct (NULL = ignore)
 * Returns one of: RK_OK, RK_ERR_NOCONV, RK_ERR_INFEAS, RK_ERR_BADARG,
 * RK_ERR_BUDGET (max_iterations spent before the criterion was met), RK_ERR_STALL
 * (stopped early without progress) or RK_ERR_BEST_REACHED (oris:
 * stopped before the budget; the best candidate is returned and misses the
 * tolerance). The solver's status is returned unchanged, except that the shared exit
 * check returns RK_ERR_NOCONV for non-finite weights and RK_ERR_INFEAS for a returned or
 * best-iterate total that is not n.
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

/* ABI tripwires. If EXPECTED_RK_PARAMS_BYTES fails, a new field was added —
 * update this value after auditing ABI consumers. */
#ifdef __cplusplus
static_assert(RK_ALG_AUTO == 0, "memset(0) default must equal RK_ALG_AUTO");
/* rk_result_t tripwire. Linux x86_64, verified 2026-07-03: 536 bytes. */
#define EXPECTED_RK_RESULT_BYTES 536
static_assert(sizeof(rk_result_t) == EXPECTED_RK_RESULT_BYTES,
    "rk_result_t size changed; update EXPECTED_RK_RESULT_BYTES and ABI consumers");
/* ABI layout (2026-04-24): added overlay fields after bounds_mode.
 *   rk_homotopy_cfg_t (n_levels int + 4B pad + 3 doubles = 32B; enabled removed 2026-04-30)
 *   rk_scheduler_t (int, 4B) + rk_eta_mode_t (int, 4B)
 *   eta_start (double, 8B) + eta_end (double, 8B) + eta_schedule_power (double, 8B)
 * WU-A (2026-04-25): convergence redesign — criterion→metric+rule in rk_params_t:
 *   pct_tol (double, 8B) + absolute_tol (double, 8B)
 *   metric (int, 4B) + rule (int, 4B) + stop_when (int, 4B)
 *   sor_enabled (int, 4B) + sor_auto (int, 4B)
 *   sor_omega_init (double, 8B) + sor_omega_min (double, 8B) + sor_omega_max (double, 8B)
 *   sor_omega_fixed (double, 8B) + sor_burnin (int, 4B) + 4B pad
 * T4 (2026-04-29): capacity_penalty (double, 8B) after sor_burnin;
 * ztid.7 (2026-04-30): removed enabled int from rk_homotopy_cfg_t; total: 224B.
 * 8aex.3 (2026-05-02): added newton_tsvd_ratio (double) for Epic-H WH-e; +8B → 232B.
 * PY-2 (2026-05-03): added accelerate (int) + _pad (int) + alm_penalty (double); +16B → 248B.
 * ridge (2026-05-06): added ridge_lambda (double); +8B → 256B.
 * mj1p.1 (2026-05-31): added sor_omega_max (double); +8B → 264B.
 * mj1p.2 (2026-05-31): added sor_omega_mode_id (int, 4B) + capacity_penalty now 8B-aligned
 *   (int after sor_burnin; sor_burnin was already followed by 4B implicit pad before
 *   capacity_penalty double, so sor_omega_mode_id fills that pad slot); +0B net → 264B.
 * 33kz: sor_corun_aa (mj1p.3 _pad_accelerate repurpose) reversed → _pad_aa_33kz; 264B unchanged.
 * GH #1 F12: newton_tsvd_ratio removed, slot kept as _reserved_tsvd_ratio; 264B unchanged.
 * GH #1 F64: capacity_penalty and alm_penalty removed, slots kept as _reserved_*; 264B unchanged.
 * m02h.3: - gk_omega/sk_omega/sk_omega_mode_id/_pad_e65t4_3 (3×8B+pad removed); → 264B. */
#define EXPECTED_RK_PARAMS_BYTES 264
static_assert(sizeof(rk_params_t) == EXPECTED_RK_PARAMS_BYTES,
              "rk_params_t size changed; check ABI consumers");
#endif

#endif /* LEAFBLOWER_H */
