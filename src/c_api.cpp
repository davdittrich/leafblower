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

// Copies a DispatchResult into the C result. lm_mu_final has no field there.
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

    // The one owner of the result text. harvest() in R and Python shows it as the warning of status 1, 4, 5 and 6
    // and as the error of status 2 and 3. The solvers and the checks write a text only for a cause.
    const char *cause = dres.solver_message, *alg = lbw::kAlgNames[dres.alg_used],
               *metric = lbw::kMetricNames[dres.convergence_metric];
    char* out = dst->message;
    const std::size_t size = sizeof(dst->message);
    int len = 0;
    switch (dres.status) {
        case RK_ERR_BUDGET:
            len = std::snprintf(out, size, "%s: budget exhausted -- %s=%.2e at %d iters; the convergence criterion "
                                "is not met", alg, metric, dres.best_error, dres.iterations);
            break;
        case RK_ERR_STALL:
            len = std::snprintf(out, size, "%s: stopped without progress at %d iterations; %s=%.2e misses the tolerance",
                                alg, dres.iterations, metric, dres.best_error);
            break;
        case RK_ERR_BEST_REACHED:
            len = std::snprintf(out, size, "%s best reached in %d iterations (best at iteration %d); %s=%.2e misses the "
                                "tolerance", alg, dres.iterations, dres.best_iter, metric, dres.best_error);
            break;
        default:
            if (cause[0] != '\0') std::snprintf(out, size, "%s", cause);
            else std::snprintf(out, size, "%s: %s%d iters, max_error=%.2e", alg,
                               dres.status == RK_ERR_NOCONV ? "numerical failure after " : "", dres.iterations, dres.max_error);
            return;
    }
    const int room = static_cast<int>(size) - len - 4;  // for the cause, without " (", ")" and the final 0
    if (cause[0] != '\0' && len >= 0 && room > 0) std::snprintf(out + len, size - len, " (%.*s)", room, cause);
}

// The quality of the returned weights, which sum to n: their KL divergence from equal weights and their Kish design effect.
// w log w - w + 1 has the mean of w log w and no negative term, so nothing cancels near equal weights.
static void weight_quality(int n, const double* w, rk_result_t& r) noexcept {
    r.weight_kl = lbw::weight_kl_of(w, [](std::size_t) { return 1.0; }, n, n);
    rk_design_effect_result_t d;
    if (rk_design_effect(w, nullptr, nullptr, nullptr, n, 0, &d) != RK_OK) return;
    r.design_effect = d.deff_K;
    r.effective_observations = n / d.deff_K;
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
    p->log_fn        = nullptr;
    p->log_ctx       = nullptr;
    p->bounds_mode   = RK_BOUNDS_CELL;  /* explicit for clarity; memset=0 already gives this */
    p->scheduler               = RK_SCHED_ROUND_ROBIN;
    p->pct_tol                 = 0.001;
    p->absolute_tol            = 0.0;
    p->metric                  = -1; /* the default of the method */
    p->rule                    = 1;  /* IMPROVEMENT */
    p->stop_when               = 0;  /* ANY */
    p->accelerate              = -1;   /* the default of the method */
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
    r->weight_kl = r->design_effect = r->effective_observations = std::numeric_limits<double>::quiet_NaN();
}

// Return contract: on every status except RK_ERR_INFEAS and RK_ERR_BADARG, a finite
// output weight vector satisfies Σ weights[i] = n (n = number of observations) within
// lbw::sum_n_slack(n). finalize_weights_buf enforces it and dispatch_solver checks it
// (check_returned_weights). Non-finite weights give RK_ERR_NOCONV.
// Third-party callers should NOT apply their own sum/mean normalization —
// doing so silently invalidates bounds_mode="unit" strict-bounds guarantees,
// because it would push weights at max_weight above it.
// On RK_ERR_INFEAS / RK_ERR_BADARG / RK_ERR_INTERRUPTED the output weights are undefined.
// Input design weights may have any positive scale: lbw::calibrate scales them to
// sum n after the checks of the arguments.
LBW_NODISCARD int rk_calibrate(int n, int K,
                                double* weights,
                                const int32_t** group_ids,
                                const int* cat_counts,
                                const double** targets,
                                const rk_params_t* params,
                                rk_result_t* result) {
    lbw::DispatchResult dres;
    return lbw::calibrate(n, K, weights, group_ids, cat_counts, targets, params, result, dres);
}

int rk_design_effect(
    const double* weights,
    const double* outcome,
    const int32_t* const* group_ids,
    const int*    cat_counts,
    int n, int K,
    rk_design_effect_result_t* out
) {
    if (out == nullptr || weights == nullptr) return RK_ERR_BADARG;
    return lbw::design_effect_compute(weights, outcome, group_ids, cat_counts, n, K, out);
}

} // extern "C"

int lbw::calibrate(int n, int K, double* weights, const int32_t** group_ids, const int* cat_counts,
                   const double** targets, const rk_params_t* params, rk_result_t* result, DispatchResult& dres,
                   int* const* category_rows) {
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
    const int rc = lbw::validate_calibrate_inputs(n, K, weights, group_ids, cat_counts, targets, p, result);
    if (rc != RK_OK) return rc;

    std::vector<std::vector<double>> target_store;
    std::vector<const double*> target_ptrs = lbw::targets_over_sum(K, cat_counts, targets, target_store);

    lbw::normalize_to_sum_n(weights, n);  // GH1-F16: the solve is scale-free in d
    lbw::CellTable cells;
    lbw::build_cell_table(n, K, group_ids, cat_counts, weights, cells);  // the validation owns its limits
    std::vector<int> rows;
    std::vector<char> has_mass;
    int status = RK_OK;
    for (int k = 0; k < K; k++) {
        rows.assign(cat_counts[k], 0);
        has_mass.assign(cat_counts[k], 0);
        for (int c = 0; c < cells.M_cell; c++) if (const int g = cells.g_per_cell[k][c]; g >= 0) {
            rows[g] += cells.n_per_cell[c];
            has_mass[g] |= cells.mass[c] > 0.0;
        }
        if (category_rows) std::copy(rows.begin(), rows.end(), category_rows[k]);
        // Every method scales the design weights, so a category without design weight stays at 0. R and Python replace
        // "margin <k>, category <j>" by the names.
        for (int j = 0; j < cat_counts[k] && status == RK_OK; j++) if (!has_mass[j] && targets[k][j] > 0.0) {
            status = RK_ERR_INFEAS;
            if (!result) continue;
            result->status = status;
            std::snprintf(result->message, sizeof(result->message),
                          "infeasible problem: margin %d, category %d has the target %.6g, but %s",
                          k + 1, j + 1, targets[k][j], rows[j] ? "all its rows have the design weight 0" : "no rows");
        }
    }
    if (status != RK_OK) return status;

    lbw::CalibState st;
    lbw::init_calib_state(st, n, K, *p, weights, group_ids, cat_counts, target_ptrs.data());
    st.cells = &cells;
    try {
        lbw::dispatch_solver(p->algorithm, st, dres);
    } catch (const lbw::Interrupted&) {
        if (result) {
            result->status = RK_ERR_INTERRUPTED;
            std::snprintf(result->message, sizeof(result->message), "interrupted");
        }
        return RK_ERR_INTERRUPTED;
    }
    pack_dispatch_result_c(result, dres);
    if (result && dres.status != RK_ERR_INFEAS && dres.status != RK_ERR_BADARG) weight_quality(n, weights, *result);
    return dres.status;
}
