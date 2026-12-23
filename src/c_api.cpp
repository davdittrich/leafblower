#include "leafblower.h"
#include "validation.hpp"
#include "types.hpp"
#include "calib_dispatch.hpp"
#include "design_effect.hpp"
#include <cstring>
#include <cstdio>
#include <cmath>
#include <climits>
#include <cstdint>
#include <limits>
#include <algorithm>

static_assert(RK_ALG_ORIS == 1, "ORIS enum value frozen");  // slot 8 (was oris_soft) stays reserved

#define LBW_NODISCARD [[nodiscard]]

// Copies a DispatchResult into the C result. lm_mu_final and best_weights have no field there.
static void pack_dispatch_result_c(rk_result_t* dst, const lbw::DispatchResult& dres) noexcept {
    if (!dst) return;
    dst->status                       = dres.status;
    dst->iterations                   = dres.iterations;
    dst->max_error                    = dres.max_error;
    dst->algorithm_used               = dres.alg_used;
    dst->mean_error                   = dres.mean_error;
    dst->kl                           = dres.kl;
    dst->margin_kl                    = dres.marginal_kl;
    dst->chi2                         = dres.chi2;
    dst->l1_weight_change             = dres.l1_weight_change;
    dst->grake_norm                   = dres.grake_norm;
    dst->convergence_metric           = dres.convergence_metric;
    dst->convergence_rule             = dres.convergence_rule;
    dst->convergence_tol              = dres.convergence_tol;
    dst->convergence_iter             = dres.convergence_iter;
    dst->convergence_solver_objective = dres.convergence_solver_objective;
    dst->best_error                   = dres.best_error;
    dst->best_iter                    = dres.best_iter;
    dst->n_bounds_violated            = dres.n_bounds_violated;
    dst->n_bounds_clamped             = dres.n_bounds_clamped;
    std::strncpy(dst->message, dres.solver_message, sizeof(dst->message) - 1);
    dst->message[sizeof(dst->message) - 1] = '\0';
}

extern "C" {

void rk_params_init(rk_params_t* p) {
    if (!p) return;
    memset(p, 0, sizeof(*p));
    p->min_weight    = 0.0;
    p->max_weight    = 5.0;
    p->inner_max_iter = lbw::kDefaultMaxIter;
    p->tol_abs       = 1e-6;
    p->algorithm     = RK_ALG_AUTO;
    p->verbose       = 0;
    p->epsilon       = 0.0;   /* deprecated: not read by any solver; see leafblower.h */
    p->_reserved_lbfgs_m = 0;
    p->log_fn        = nullptr;
    p->log_ctx       = nullptr;
    p->bounds_mode   = RK_BOUNDS_CELL;  /* explicit for clarity; memset=0 already gives this */
    p->scheduler               = RK_SCHED_ROUND_ROBIN;
    p->pct_tol                 = 0.001;
    p->absolute_tol            = 0.0;
    p->metric                  = -1; /* the default of the method */
    p->rule                    = 1;  /* IMPROVEMENT */
    p->stop_when               = 0;  /* ANY */
    p->_reserved_sor_enabled = p->_reserved_sor_auto = 0;
    p->_reserved_sor_omega_init = p->_reserved_sor_omega_min = p->_reserved_sor_omega_fixed = 0.0;
    p->accelerate              = -1;   /* the default of the method */
    p->_pad_aa_33kz            = 0;
    p->ridge_lambda            = 0.0;   /* Tikhonov ridge on dual λ; 0.0 = off */
}

void rk_result_init(rk_result_t* r) {
    if (!r) return;
    memset(r, 0, sizeof(*r));
    r->best_error         = std::numeric_limits<double>::infinity();  /* Inf sentinel; R sees Inf not finite 1e308 */
    r->convergence_solver_objective = std::numeric_limits<double>::infinity();  /* Inf sentinel, consistent with best_error */
    r->convergence_rule                 = 1;      /* IMPROVEMENT */
    r->convergence_tol                  = 0.001;
    r->convergence_iter                 = -1;     /* -1 = did not converge */
}

static int validate_inputs(int n, int K,
                            const double* weights,
                            const int32_t** group_ids,
                            const int* cat_counts,
                            const double** targets,
                            const rk_params_t* p,
                            rk_result_t* result,
                            rk_algorithm_t alg) {
    return lbw::validate_calibrate_inputs(
        n, K, weights, group_ids, cat_counts, targets, p, result, alg);
}


// Return contract: on every status except RK_ERR_INFEAS and RK_ERR_BADARG, a finite
// output weight vector satisfies Σ weights[i] = n (n = number of observations) within
// lbw::sum_n_slack(n). finalize_weights_buf enforces it and dispatch_solver checks it
// (check_returned_weights). Non-finite weights give RK_ERR_NOCONV.
// Third-party callers should NOT apply their own sum/mean normalization —
// doing so silently invalidates bounds_mode="unit" strict-bounds guarantees,
// because oris's water-fill clamps would be re-pushed above max_weight.
// On RK_ERR_INFEAS / RK_ERR_BADARG the output weights are undefined.
// Input design weights may have any positive scale: dispatch_solver scales them to
// sum n at entry; a return before the solve leaves the buffer as passed.
LBW_NODISCARD int rk_calibrate(int n, int K,
                                double* weights,
                                const int32_t** group_ids,
                                const int* cat_counts,
                                const double** targets,
                                const rk_params_t* params,
                                rk_result_t* result) {
    rk_params_t defaults;
    rk_params_init(&defaults);
    const rk_params_t* p = params ? params : &defaults;

    if (result) {
        rk_result_init(result);
    }

    // GH1-F75: a number that names no method is an error, never a silent AUTO run.
    const int requested = static_cast<int>(p->algorithm);
    if (requested != RK_ALG_AUTO &&
        (requested < 0 || requested >= lbw::kAlgNamesLen || lbw::kAlgNames[requested][0] == '\0')) {
        if (result) {
            result->status = RK_ERR_BADARG;
            std::snprintf(result->message, sizeof(result->message),
                "algorithm %d names no method", requested);
        }
        return RK_ERR_BADARG;
    }
    int rc = validate_inputs(n, K, weights, group_ids, cat_counts, targets, p, result, p->algorithm);
    if (rc != RK_OK) return rc;

    std::vector<std::vector<double>> target_store;
    std::vector<const double*> target_ptrs = lbw::targets_over_sum(K, cat_counts, targets, target_store);

    lbw::CalibState st;
    lbw::init_calib_state(st, n, K, *p, weights, group_ids, cat_counts, target_ptrs.data());
    lbw::DispatchResult dres;
    lbw::dispatch_solver(p->algorithm, st, dres);
    pack_dispatch_result_c(result, dres);
    // sinkhorn, greg, chebyshev and newton_kl leave an empty message empty.
    const bool summary = requested != RK_ALG_SINKHORN && requested != RK_ALG_GREG &&
                         requested != RK_ALG_CHEBYSHEV && requested != RK_ALG_NEWTON_KL;
    if (result && summary && result->message[0] == '\0')
        std::snprintf(result->message, sizeof(result->message), "%s: %d iters, max_error=%.2e",
                      lbw::kAlgNames[dres.alg_used], dres.iterations, dres.max_error);
    return dres.status;
}

int rk_design_effect(
    const double* weights,
    const double* outcome,
    const int*    data_codes,
    const int*    cat_counts,
    int n, int K,
    rk_design_effect_result_t* out
) {
    if (out == nullptr || weights == nullptr) return RK_ERR_BADARG;
    return lbw::design_effect_compute(weights, outcome, data_codes, cat_counts, n, K, out);
}

} // extern "C"
