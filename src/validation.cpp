#include "validation.hpp"
#include "types.hpp"
#include <cstddef>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <limits>
#include <vector>

namespace lbw {

bool accelerate_supported(rk_algorithm_t alg)
{
    return alg == RK_ALG_RAKING || alg == RK_ALG_GREENKHORN;
}

bool l1_weight_supported(rk_algorithm_t alg)
{
    return alg != RK_ALG_GREG && alg != RK_ALG_CHEBYSHEV && alg != RK_ALG_LOGIT &&
           alg != RK_ALG_GREENKHORN;
}

int validate_calibrate_inputs(int n, int K,
    const double* weights, const int32_t** group_ids,
    const int* cat_counts, const double** targets,
    const rk_params_t* p, rk_result_t* result)
{
    auto err = [&](const char* msg) -> int {
        if (result) {
            result->status = RK_ERR_BADARG;
            snprintf(result->message, 256, "%s", msg);
        }
        return RK_ERR_BADARG;
    };

    if (K <= 0)     return err("at least one margin is required");
    if (!weights)   return err("weights pointer is NULL");
    if (!group_ids) return err("group_ids pointer is NULL");
    if (!cat_counts)return err("cat_counts pointer is NULL");
    if (!targets)   return err("targets pointer is NULL");
    if (n <= 0)     return err("n must be > 0");
    if (K > 64)     return err("K exceeds maximum (64); too many margin columns");

    // CR-D2 (j7x8.2): NaN bounds slip past the min>=max check (all NaN comparisons
    // are false) and propagate to garbage weights returned as RK_OK. min_weight must
    // be finite; max_weight may be +Inf (legal unbounded) but not NaN. A -Inf
    // max_weight is caught by the min>=max check below (finite min >= -Inf).
    if (!std::isfinite(p->min_weight))
        return err("min_weight must be finite");
    // GH1-F40: the KL solvers cannot reach a negative weight, so -w would be returned as
    // status 0. Reject for every method (owner ruling 2026-12-21); -0.0 passes.
    if (p->min_weight < 0.0) {
        char buf[64];
        snprintf(buf, sizeof buf, "min_weight must be >= 0; got %.6g", p->min_weight);
        return err(buf);
    }
    if (std::isnan(p->max_weight))
        return err("max_weight must not be NaN");
    if (p->min_weight >= p->max_weight)
        return err("min_weight must be strictly less than max_weight");

    // GH #1 G1: accelerate has no meaning for the other algorithms; reject, never drop.
    // Reads p->algorithm (the caller's request, so AUTO is rejected), not the resolved alg.
    if (p->accelerate > 0 && !accelerate_supported(p->algorithm))
        return err("accelerate=TRUE is only supported for method='raking' or 'greenkhorn'");

    // GH1-F52: the greedy margin order is an option of raking; reject, never drop. AUTO as above.
    if (p->scheduler != RK_SCHED_ROUND_ROBIN && p->algorithm != RK_ALG_RAKING)
        return err("scheduler='greedy' is only supported for method='raking'");

    // cat_counts checks + overflow guard
    size_t total_cats = 0;
    for (int k = 0; k < K; k++) {
        if (cat_counts[k] <= 0)
            return err("cat_counts[k] must be > 0 for all k");
        total_cats += (size_t)cat_counts[k];
        // A level without rows is valid at target 0, so n is no bound. The levels plus one NA
        // code per margin must fit int (cell keys, category offsets).
        if (total_cats + (size_t)(k + 1) > (size_t)std::numeric_limits<int>::max())
            return err("too many categories: sum of (cat_counts[k] + 1) exceeds INT_MAX");
    }
    if (total_cats > 0 && (size_t)n > SIZE_MAX / 2 / (size_t)total_cats)
        return err("problem too large for platform size_t");

    // Initial weight checks
    bool any_positive = false;   // a flag, not a sum: a sum has a scale and can overflow
    for (int i = 0; i < n; i++) {
        if (!std::isfinite(weights[i]))
            return err("NaN or Inf in initial weights[]");
        // Sign rule on the RAW d_i, before any scaling (-0.0 and 0 stay valid).
        if (weights[i] < 0.0) {
            char msg[256];
            std::snprintf(msg, sizeof(msg),
                "weights[%d] = %.6g is negative; design weights must be >= 0", i, weights[i]);
            return err(msg);
        }
        any_positive = any_positive || weights[i] > 0.0;
    }
    if (!any_positive)
        return err("total weight is zero or negative");

    // targets checks
    for (int k = 0; k < K; k++) {
        if (!targets[k]) return err("targets[k] is NULL");
        double sum = 0.0;
        for (int j = 0; j < cat_counts[k]; j++) {
            if (!std::isfinite(targets[k][j]))
                return err("NaN or Inf in targets[]");
            if (targets[k][j] < 0.0)
                return err("targets[k][j] < 0");
            sum += targets[k][j];
        }
        if (std::fabs(sum - 1.0) > 1e-6)
            return err("targets[k] does not sum to 1 (within 1e-6)");
    }

    // group_ids range validation fused with the B13 seen-bitmap — one O(n*K)
    // pass. CR-H12: was a k-outer sequential range scan followed by a separate
    // i-outer STRIDED bitmap pass; the strided pass is folded into the
    // sequential one (same (k,g) set marked, so verdicts are byte-identical).
    // B13: NA-only category with positive target → structural INFEAS.
    std::vector<std::vector<bool>> seen(K);
    for (int k = 0; k < K; k++) seen[k].assign(cat_counts[k], false);
    for (int k = 0; k < K; k++) {
        if (!group_ids[k]) return err("group_ids[k] is NULL");
        for (int i = 0; i < n; i++) {
            int g = group_ids[k][i];
            if (g < -1)
                return err("group_ids[k][i] < -1: only -1 (NA) is valid");
            if (g >= cat_counts[k])
                return err("group_ids[k][i] >= cat_counts[k]");
            if (g >= 0) seen[k][g] = true;  // g in [0, cat_counts): B13 mark
        }
    }
    // B13 check: targeted but not-in-data categories — O(K×max_cats)
    for (int k = 0; k < K; k++) {
        for (int j = 0; j < cat_counts[k]; j++) {
            if (!seen[k][j] && targets[k][j] > 1e-12) {
                char msg[256];
                std::snprintf(msg, sizeof(msg),
                    "margin %d, category %d: target=%.6g but 0 observations assigned "
                    "(all NA or missing); structurally infeasible problem",
                    k, j, targets[k][j]);
                if (result) {
                    result->status = RK_ERR_INFEAS;
                    std::snprintf(result->message, 256, "%s", msg);
                }
                return RK_ERR_INFEAS;
            }
        }
    }

    if (!(p->pct_tol >= 0.0 && std::isfinite(p->pct_tol) && p->absolute_tol >= 0.0 && std::isfinite(p->absolute_tol)))
        return err("the convergence tolerances must be finite and >= 0");
    if (!(p->ridge_lambda >= 0.0 && std::isfinite(p->ridge_lambda)))
        return err("ridge_lambda must be finite and >= 0");
    if (!std::isfinite(p->tol_abs) || p->tol_abs <= 0.0)
        return err("tol_abs must be finite and positive");
    if (p->inner_max_iter < 1)
        return err("inner_max_iter (max_iterations) must be >= 1");

    /* Enum range guards: prevent silent UB from out-of-range static_cast */
    if (p->metric < -1 || p->metric > 6)
        return err("metric out of range [-1,6]: -1=default of the method 0=MAX_ERR 1=MEAN_ERR 2=KL 3=CHI2 4=GRAKE_NORM 5=L1_WEIGHT 6=MARGINAL_KL");
    // GH1-F23 (owner ruling 2026-12-22): reject, never replace, a metric the method does not measure.
    if (p->metric == static_cast<int>(CalibMetric::L1_WEIGHT) && !l1_weight_supported(p->algorithm)) {
        char msg[256];
        std::snprintf(msg, sizeof msg,
            "method '%s' does not measure the weight change of metric 'l1_weight' (shorthand 'pct'); supported metrics: "
            "max_err, mean_err, kl, chi2, grake_norm, marginal_kl", kAlgNames[p->algorithm]);
        return err(msg);
    }
    if (p->rule < 0 || p->rule > 2)
        return err("rule out of range [0,2]: 0=THRESHOLD 1=IMPROVEMENT 2=PLATEAU");
    if (p->stop_when < 0 || p->stop_when > 1)
        return err("stop_when out of range [0,1]: 0=ANY 1=ALL");

    return RK_OK;
}

} // namespace lbw
