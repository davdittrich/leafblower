#include "leafblower.h"
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <algorithm>
#include <csetjmp>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include "calib_dispatch.hpp"
static inline double scalar_real(SEXP x, const char* name) {
    if (TYPEOF(x) != REALSXP || LENGTH(x) != 1)
        Rf_error("leafblower: '%s' must be a length-1 numeric (got type %s length %d)",
                 name, Rf_type2char(TYPEOF(x)), (int)LENGTH(x));
    return REAL(x)[0];
}
static inline int scalar_int(SEXP x, const char* name) {
    if (TYPEOF(x) != INTSXP || LENGTH(x) != 1)
        Rf_error("leafblower: '%s' must be a length-1 integer (got type %s length %d)",
                 name, Rf_type2char(TYPEOF(x)), (int)LENGTH(x));
    if (INTEGER(x)[0] == NA_INTEGER) Rf_error("leafblower: '%s' must be an integer, not NA", name);
    return INTEGER(x)[0];
}


extern "C" {
SEXP C_rk_calibrate(SEXP, SEXP, SEXP, SEXP, SEXP,
                    SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP,
                    SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_leafblower_cell_table_probe(SEXP, SEXP);
SEXP C_kl_box_project_probe(SEXP, SEXP, SEXP, SEXP);
SEXP C_lbw_margin_groups(SEXP, SEXP, SEXP, SEXP);
SEXP C_lbw_expand_obs(SEXP, SEXP, SEXP, SEXP);
SEXP C_lbw_metric_probe(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP C_lbw_weight_kl(SEXP, SEXP, SEXP);
SEXP C_lbw_distinct(SEXP);
SEXP C_lbw_recode(SEXP, SEXP);
SEXP C_lbw_chebyshev_warm(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
}

// The calls into R during a run. Both can jump out (Rprintf checks for an interrupt, too), and a jump must not skip the
// destructors of the core. So the jump ends here, the run ends by itself, and C_rk_calibrate continues the jump.
struct RCalls {
    SEXP token;           // R_MakeUnwindCont()
    const char* msg;      // the line to print, or NULL: only check for an interrupt
    bool jumped;
};
static SEXP r_call(void* p) {
    const char* msg = static_cast<RCalls*>(p)->msg;
    if (msg) Rprintf("[leafblower] %s\n", msg); else R_CheckUserInterrupt();
    return R_NilValue;
}
static void r_call_end(void* buf, Rboolean jump) {
    if (jump) longjmp(*static_cast<jmp_buf*>(buf), 1);
}
static void r_log_trampoline(const char* msg, void* ctx) {
    RCalls* r = static_cast<RCalls*>(ctx);
    if (r->jumped) return;
    r->msg = msg;
    jmp_buf buf;
    if (setjmp(buf)) r->jumped = true;
    else R_UnwindProtect(r_call, r, r_call_end, &buf, r->token);
}
static int r_poll(void* ctx) {
    r_log_trampoline(nullptr, ctx);
    return static_cast<RCalls*>(ctx)->jumped;
}

extern "C" {

SEXP C_rk_design_effect(SEXP, SEXP, SEXP, SEXP);  // defined below

#if LBW_HAS_GLIBC_MVEC
// configure built every file with -mavx2, and this binary can run on another computer. This function has no AVX
// instruction, so it can report the missing CPU feature before a call reaches the solvers.
__attribute__((target("no-avx")))
#endif
void R_init_leafblower(DllInfo* dll) {
#if LBW_HAS_GLIBC_MVEC
    if (!__builtin_cpu_supports("avx2"))
        Rf_error("leafblower: this build needs a CPU with AVX2. Install the package from source on this computer.");
#endif
    static const R_CallMethodDef call_methods[] = {
        {"C_rk_calibrate",       (DL_FUNC)&C_rk_calibrate,       20},
        {"C_leafblower_cell_table_probe", (DL_FUNC)&C_leafblower_cell_table_probe, 2},
        {"C_kl_box_project_probe", (DL_FUNC)&C_kl_box_project_probe, 4},
        {"C_lbw_margin_groups",  (DL_FUNC)&C_lbw_margin_groups,  4},
        {"C_lbw_expand_obs",     (DL_FUNC)&C_lbw_expand_obs,     4},
        {"C_lbw_metric_probe",   (DL_FUNC)&C_lbw_metric_probe,   6},
        {"C_lbw_weight_kl",      (DL_FUNC)&C_lbw_weight_kl,      3},
        {"C_lbw_distinct",       (DL_FUNC)&C_lbw_distinct,       1},
        {"C_lbw_recode",         (DL_FUNC)&C_lbw_recode,         2},
        {"C_lbw_chebyshev_warm", (DL_FUNC)&C_lbw_chebyshev_warm, 6},
        {"C_rk_design_effect",           (DL_FUNC)&C_rk_design_effect,           4},
        {NULL, NULL, 0}
    };
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}

// list(code, first) of a logical, integer, double or character vector: x[first][code] is x. Values with different bits
// (0 and -0, one text in two encodings) can have two codes. R keeps one copy of a text, so its pointer stands for it.
SEXP C_lbw_distinct(SEXP x) {
    const int n = Rf_length(x);
    const void* values = nullptr;
    int width = 8;
    switch (TYPEOF(x)) {
    case LGLSXP:  values = LOGICAL_RO(x); width = 4; break;
    case INTSXP:  values = INTEGER_RO(x); width = 4; break;
    case REALSXP: values = REAL_RO(x); break;
    case STRSXP:  values = STRING_PTR_RO(x); width = sizeof(SEXP); break;
    default: Rf_error("leafblower: a column of type %s has no distinct values", Rf_type2char(TYPEOF(x)));
    }
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
    SET_VECTOR_ELT(out, 0, Rf_allocVector(INTSXP, n));
    int* code = INTEGER(VECTOR_ELT(out, 0));
    const int size = lbw::number_distinct(values, width, width, n, 1, n, code);
    if (size < 0) Rf_error("leafblower: out of memory");
    SET_VECTOR_ELT(out, 1, Rf_allocVector(INTSXP, size));
    int* first = INTEGER(VECTOR_ELT(out, 1));
    for (int i = 0, k = 0; k < size; ++i) if (code[i] == k + 1) first[k++] = i + 1;
    UNPROTECT(1);
    return out;
}

// ids[code], and -1 where the code or its id is NA. Any other code outside 1..length(ids) is an error: a corrupt factor.
SEXP C_lbw_recode(SEXP ids, SEXP code) {
    if (TYPEOF(ids) != INTSXP || TYPEOF(code) != INTSXP) Rf_error("leafblower: ids and code must be integer vectors");
    const int n = Rf_length(code);
    const unsigned size = Rf_length(ids);
    const int *id = INTEGER_RO(ids), *from = INTEGER_RO(code);
    SEXP out = PROTECT(Rf_allocVector(INTSXP, n));
    int* to = INTEGER(out);
    for (int i = 0; i < n; ++i) {
        const unsigned at = static_cast<unsigned>(from[i]) - 1u;
        if (at < size) to[i] = id[at] == NA_INTEGER ? -1 : id[at];
        else if (from[i] == NA_INTEGER) to[i] = -1;
        else Rf_error("leafblower: row %d has the factor code %d, but the factor has %u levels", i + 1, from[i], size);
    }
    UNPROTECT(1);
    return out;
}

// Every C++ object of a run lives here, and R allocates and stops only outside: Rf_error and a failed allocation jump
// over destructors (R-exts 5.5).
static bool run_core(int n, int K, double* weights, const int32_t** group_ids, const int* cat_counts,
                     const double** targets, const rk_params_t& p, rk_result_t& r, double& lm_mu_final, int** rows, char (&failure)[512]) {
    try {
        lbw::DispatchResult d;
        if (lbw::calibrate(n, K, weights, group_ids, cat_counts, targets, &p, &r, d, rows) == RK_ERR_BADARG) {
            std::snprintf(failure, sizeof(failure), "leafblower: invalid arguments \342\200\224 %s", r.message);
            return false;
        }
        lm_mu_final = d.lm_mu_final;
        return true;
    } catch (const std::exception& e) {
        std::snprintf(failure, sizeof(failure), "leafblower: internal solver error \342\200\224 %s", e.what());
    } catch (...) {
        std::snprintf(failure, sizeof(failure), "leafblower: internal solver error \342\200\224 unknown exception");
    }
    return false;
}

// Main calibration bridge. No object with a destructor lives in it (run_core).
// group_ids_sexp: VECSXP of K pre-encoded INTSXP (0-indexed, -1=OOV/NA)
// cat_counts_sexp: INTSXP of length K (category counts)
// targets_sexp: VECSXP of K REALSXP (proportions)
// n_obs_sexp: INTSXP scalar (number of observations)
// Returns: list(weights=double[n], result=list(status, iterations, max_error, algorithm_used, message, ...),
//               rows=list of K integer vectors: the number of rows of each category)
SEXP C_rk_calibrate(SEXP group_ids_sexp, SEXP cat_counts_sexp,
                    SEXP targets_sexp,   SEXP n_obs_sexp,
                    SEXP min_weight_sexp, SEXP max_weight_sexp,
                    SEXP method_sexp, SEXP verbose_sexp,
                    SEXP inner_max_iter_sexp, SEXP start_weights_sexp,
                    SEXP tol_abs_sexp, SEXP bounds_mode_sexp,
                    SEXP scheduler_sexp,
                    /* Convergence config (WU-A) */
                    SEXP pct_tol_sexp, SEXP absolute_tol_sexp,
                    SEXP metric_sexp, SEXP rule_sexp, SEXP stop_when_sexp,
                    /* SQUAREM */
                    SEXP accelerate_sexp,
                    /* Tikhonov ridge on dual λ; 0.0 = off. */
                    SEXP ridge_lambda_sexp) {
    if (TYPEOF(group_ids_sexp) != VECSXP) Rf_error("group_ids must be a list");
    const int K = LENGTH(group_ids_sexp);
    const int n = scalar_int(n_obs_sexp, "n_obs");
    if (n <= 0) Rf_error("n_obs must be a positive integer");
    if (TYPEOF(cat_counts_sexp) != INTSXP) Rf_error("cat_counts must be an integer vector");
    if (LENGTH(cat_counts_sexp) != K) Rf_error("cat_counts length != number of margins (K)");
    if (TYPEOF(targets_sexp) != VECSXP || LENGTH(targets_sexp) < K)
        Rf_error("targets must be a list of length >= number of margins (K)");

    // The core reads the ids and the targets in place; the arguments stay protected during the call.
    static_assert(std::is_same<int, std::int32_t>::value,
                  "R INTSXP (C int) must be int32_t to alias as const int32_t*");
    const int* cat_counts = INTEGER(cat_counts_sexp);
    const int32_t** group_ids = (const int32_t**) R_alloc(K, sizeof(int32_t*));
    const double** targets = (const double**) R_alloc(K, sizeof(double*));
    for (int k = 0; k < K; k++) {
        SEXP gid = VECTOR_ELT(group_ids_sexp, k), tgt = VECTOR_ELT(targets_sexp, k);
        if (TYPEOF(gid) != INTSXP) Rf_error("group_ids[[%d]] must be an integer vector", k + 1);
        if (LENGTH(gid) != n) Rf_error("group_ids[[%d]] length != n", k + 1);
        if (TYPEOF(tgt) != REALSXP) Rf_error("targets[[%d]] must be a numeric vector", k + 1);
        if (LENGTH(tgt) != cat_counts[k]) Rf_error("targets[[%d]] length != cat_counts[%d]", k + 1, k + 1);
        group_ids[k] = INTEGER_RO(gid);
        targets[k] = REAL_RO(tgt);
    }
    if (!Rf_isNull(start_weights_sexp) && (TYPEOF(start_weights_sexp) != REALSXP || LENGTH(start_weights_sexp) != n))
        Rf_error("leafblower: start_weights must be numeric of length n=%d (got type %s length %d)",
                 n, Rf_type2char(TYPEOF(start_weights_sexp)), (int)LENGTH(start_weights_sexp));

    // Set calibration params
    rk_params_t p;
    rk_params_init(&p);
    p.min_weight     = scalar_real(min_weight_sexp, "min_weight");
    p.max_weight     = scalar_real(max_weight_sexp, "max_weight");
    p.verbose        = scalar_int(verbose_sexp, "verbose");
    p.accelerate     = scalar_int(accelerate_sexp, "accelerate");
    p.inner_max_iter = scalar_int(inner_max_iter_sexp, "max_iter");
    p.tol_abs        = scalar_real(tol_abs_sexp, "tol_abs");
    p.bounds_mode    = (rk_bounds_mode_t) scalar_int(bounds_mode_sexp, "bounds_mode");
    RCalls calls = {PROTECT(R_MakeUnwindCont()), nullptr, false};
    p.log_fn         = (p.verbose > 0) ? r_log_trampoline : nullptr;
    p.poll_fn        = r_poll;
    p.log_ctx = p.poll_ctx = &calls;
    if (TYPEOF(scheduler_sexp) != STRSXP || LENGTH(scheduler_sexp) != 1)
        Rf_error("scheduler must be a length-1 character string");
    p.scheduler = strcmp(CHAR(STRING_ELT(scheduler_sexp, 0)), "greedy") == 0 ? RK_SCHED_GREEDY : RK_SCHED_ROUND_ROBIN;
    /* Convergence config (WU-A) */
    p.pct_tol        = scalar_real(pct_tol_sexp, "pct_tol");
    p.absolute_tol   = scalar_real(absolute_tol_sexp, "absolute_tol");
    p.metric         = scalar_int(metric_sexp, "metric");
    p.rule           = scalar_int(rule_sexp, "rule");
    p.stop_when      = scalar_int(stop_when_sexp, "stop_when");
    p.ridge_lambda   = scalar_real(ridge_lambda_sexp, "ridge_lambda");
    if (TYPEOF(method_sexp) != STRSXP || LENGTH(method_sexp) != 1)
        Rf_error("method must be a length-1 character string");
    const char* method = CHAR(STRING_ELT(method_sexp, 0));
    int alg = RK_ALG_AUTO;
    if (strcmp(method, "auto") != 0) {
        alg = lbw::kAlgNamesLen - 1;
        while (alg > 0 && strcmp(method, lbw::kAlgNames[alg]) != 0) alg--;
        if (alg == 0) Rf_error("method: unrecognized algorithm \"%s\"", method);
    }
    p.algorithm = (rk_algorithm_t) alg;

    // out owns wts and res; each scalar below is adopted by res before the next allocation.
    const char* out_names[] = {"weights", "result", "rows", ""};
    SEXP out = PROTECT(Rf_mkNamed(VECSXP, out_names));
    SEXP wts = Rf_allocVector(REALSXP, n);
    SET_VECTOR_ELT(out, 0, wts);
    const char* names[] = {
        "status", "iterations", "max_error", "algorithm_used", "message", "n_bounds_violated", "n_bounds_clamped",
        "mean_error", "kl", "chi2", "l1_weight_change", "best_error", "best_iter", "grake_norm",
        "convergence_metric", "convergence_rule", "convergence_tol", "convergence_iter", "solver_objective",
        "lm_mu_final", "margin_kl", "weight_kl", "design_effect", "effective_observations", ""};
    SEXP res = Rf_mkNamed(VECSXP, names);
    SET_VECTOR_ELT(out, 1, res);
    SEXP rows_sexp = Rf_allocVector(VECSXP, K);
    SET_VECTOR_ELT(out, 2, rows_sexp);
    int** rows = (int**) R_alloc(K, sizeof(int*));
    for (int k = 0; k < K; k++) {
        SET_VECTOR_ELT(rows_sexp, k, Rf_allocVector(INTSXP, cat_counts[k]));
        rows[k] = INTEGER(VECTOR_ELT(rows_sexp, k));
    }

    // The core replaces the start weights (any positive scale) by the result.
    if (Rf_isNull(start_weights_sexp)) std::fill_n(REAL(wts), n, 1.0);
    else memcpy(REAL(wts), REAL(start_weights_sexp), (size_t)n * sizeof(double));
    rk_result_t r;
    rk_result_init(&r);
    double lm_mu_final = 0.0;
    char failure[512];
    const bool ok = run_core(n, K, REAL(wts), group_ids, cat_counts, targets, p, r, lm_mu_final, rows, failure);
    if (calls.jumped) R_ContinueUnwind(calls.token);
    if (!ok) Rf_error("%s", failure);

    SET_VECTOR_ELT(res, 0, Rf_ScalarInteger(r.status));
    SET_VECTOR_ELT(res, 1, Rf_ScalarInteger(r.iterations));
    SET_VECTOR_ELT(res, 2, Rf_ScalarReal(r.max_error));
    SET_VECTOR_ELT(res, 3, Rf_mkString(lbw::kAlgNames[r.algorithm_used]));
    SET_VECTOR_ELT(res, 4, Rf_mkString(r.message));
    SET_VECTOR_ELT(res, 5, Rf_ScalarInteger(r.n_bounds_violated));
    SET_VECTOR_ELT(res, 6, Rf_ScalarInteger(r.n_bounds_clamped));
    SET_VECTOR_ELT(res, 7, Rf_ScalarReal(r.mean_error));
    SET_VECTOR_ELT(res, 8, Rf_ScalarReal(r.kl));
    SET_VECTOR_ELT(res, 9, Rf_ScalarReal(r.chi2));
    SET_VECTOR_ELT(res, 10, Rf_ScalarReal(r.l1_weight_change));
    SET_VECTOR_ELT(res, 11, Rf_ScalarReal(r.best_error));
    SET_VECTOR_ELT(res, 12, Rf_ScalarInteger(r.best_iter));
    SET_VECTOR_ELT(res, 13, Rf_ScalarReal(r.grake_norm));
    SET_VECTOR_ELT(res, 14, Rf_ScalarInteger(r.convergence_metric));
    SET_VECTOR_ELT(res, 15, Rf_ScalarInteger(r.convergence_rule));
    SET_VECTOR_ELT(res, 16, Rf_ScalarReal(r.convergence_tol));
    SET_VECTOR_ELT(res, 17, Rf_ScalarInteger(r.convergence_iter));
    SET_VECTOR_ELT(res, 18, Rf_ScalarReal(r.convergence_solver_objective));
    SET_VECTOR_ELT(res, 19, Rf_ScalarReal(lm_mu_final));
    SET_VECTOR_ELT(res, 20, Rf_ScalarReal(r.margin_kl));
    SET_VECTOR_ELT(res, 21, Rf_ScalarReal(r.weight_kl));
    SET_VECTOR_ELT(res, 22, Rf_ScalarReal(r.design_effect));
    SET_VECTOR_ELT(res, 23, Rf_ScalarReal(r.effective_observations));
    UNPROTECT(2);  // calls.token, out
    return out;
}

// test-only: kl_box_project of x onto sum S within [lo, hi]; the attribute "mult" is its multiplier
extern "C" SEXP C_kl_box_project_probe(SEXP x, SEXP lo, SEXP hi, SEXP S) {
    const int m = Rf_length(x);
    if (TYPEOF(x) != REALSXP || TYPEOF(lo) != REALSXP || TYPEOF(hi) != REALSXP ||
        TYPEOF(S) != REALSXP || Rf_length(lo) != m || Rf_length(hi) != m || Rf_length(S) != 1)
        Rf_error("x, lo and hi must be doubles of one length, S one double");
    SEXP out = PROTECT(Rf_duplicate(x));
    int* idx = (int*) R_alloc(m, sizeof(int));
    for (int i = 0; i < m; i++) idx[i] = i;
    const double *l = REAL(lo), *h = REAL(hi);
    double mult = 1.0;
    lbw::kl_box_project(REAL(out), idx, m, REAL(S)[0], [=](int i) { return l[i]; },
                        [=](int i) { return h[i]; }, nullptr, &mult);
    Rf_setAttrib(out, Rf_install("mult"), PROTECT(Rf_ScalarReal(mult)));
    UNPROTECT(2);
    return out;
}

// test-only: exposes CellTable internals for unit tests
extern "C" SEXP C_leafblower_cell_table_probe(SEXP r_group_ids_list, SEXP r_n) {
    if (TYPEOF(r_group_ids_list) != VECSXP)
        Rf_error("group_ids must be a list");
    int n = scalar_int(r_n, "r_n");
    int K = Rf_length(r_group_ids_list);
    // CR-D8 (j7x8.8): validate ALL inputs in a leak-free pre-pass (nothing
    // allocated yet) before any dereference. This registered entry point is
    // .Call-able directly, bypassing the R wrapper's coercion — a short or
    // non-INTSXP vector previously OOB-read (the loop reads INTEGER(v)[i] for
    // i<n) or hit an accessor error, and a negative/huge n fed a std::vector
    // allocation. Mirrors the main entry's CXX.1 discipline.
    if (n < 0)
        Rf_error("n must be non-negative, got %d", n);
    if (K == 0 && n > 0)
        Rf_error("group_ids is empty but n (%d) > 0", n);
    if (K > lbw::K_MAX)
        Rf_error("K (%d) exceeds K_MAX (%d)", K, lbw::K_MAX);
    for (int k = 0; k < K; k++) {
        SEXP v = VECTOR_ELT(r_group_ids_list, k);
        if (TYPEOF(v) != INTSXP)
            Rf_error("group_ids[[%d]] must be an integer vector", k + 1);
        if (Rf_length(v) < n)
            Rf_error("group_ids[[%d]] length (%d) < n (%d)", k + 1,
                     (int) Rf_length(v), n);
    }
    // Extract pointers (all inputs validated above).
    std::vector<const int32_t*> gid_ptrs(K);
    std::vector<int> cat_counts(K);
    for (int k = 0; k < K; k++) {
        SEXP v = VECTOR_ELT(r_group_ids_list, k);
        gid_ptrs[k] = (const int32_t*) INTEGER(v);
        // Derive cat_counts from max value + 1 (excluding -1)
        int max_g = -1;
        for (int i = 0; i < n; i++) {
            int g = gid_ptrs[k][i];
            if (g > max_g) max_g = g;
        }
        cat_counts[k] = (max_g < 0) ? 1 : (max_g + 1);
    }
    std::vector<double> uniform_weights(n, 1.0);
    lbw::CellTable ct;
    int rc = lbw::build_cell_table(n, K, gid_ptrs.data(), cat_counts.data(),
                                    uniform_weights.data(), ct);
    if (rc != 0) Rf_error("build_cell_table failed (rc=%d)", rc);

    // Build return list: list(M_cell, cell_of, n_per_cell)
    SEXP ret = PROTECT(Rf_allocVector(VECSXP, 3));
    SET_VECTOR_ELT(ret, 0, Rf_ScalarInteger(ct.M_cell));
    SEXP cell_of_sexp = PROTECT(Rf_allocVector(INTSXP, n));
    std::memcpy(INTEGER(cell_of_sexp), ct.cell_of.data(), (size_t)n * sizeof(int));
    SET_VECTOR_ELT(ret, 1, cell_of_sexp);
    SEXP npc = PROTECT(Rf_allocVector(INTSXP, ct.M_cell));
    std::memcpy(INTEGER(npc), ct.n_per_cell.data(), (size_t)ct.M_cell * sizeof(int));
    SET_VECTOR_ELT(ret, 2, npc);
    SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
    SET_STRING_ELT(names, 0, Rf_mkChar("M_cell"));
    SET_STRING_ELT(names, 1, Rf_mkChar("cell_of"));
    SET_STRING_ELT(names, 2, Rf_mkChar("n_per_cell"));
    Rf_setAttrib(ret, R_NamesSymbol, names);
    UNPROTECT(4);  // ret + cell_of_sexp + npc + names
    return ret;
}

// ── Test-only hooks on the exit path (tests/testthat/test-exit-hooks.R, GH1-F6) ──────
namespace {
void hook_check_real(SEXP x, int n, const char* name) {
    if (TYPEOF(x) != REALSXP || Rf_length(x) != n)
        Rf_error("%s must be a double vector of length %d", name, n);
}

// Every check runs before the first C++ allocation: Rf_error must not jump over a destructor.
void hook_check_margins(SEXP group_ids, SEXP targets, int n) {
    if (TYPEOF(group_ids) != VECSXP || TYPEOF(targets) != VECSXP)
        Rf_error("group_ids and targets must be lists");
    const int K = Rf_length(group_ids);
    if (n < 1 || K < 1 || K > lbw::K_MAX || Rf_length(targets) != K)
        Rf_error("need n >= 1 and 1 to %d margins with one target vector each", lbw::K_MAX);
    for (int k = 0; k < K; k++) {
        SEXP g = VECTOR_ELT(group_ids, k), t = VECTOR_ELT(targets, k);
        if (TYPEOF(g) != INTSXP || Rf_length(g) != n)
            Rf_error("group_ids[[%d]] must be an integer vector of length %d", k + 1, n);
        if (TYPEOF(t) != REALSXP || Rf_length(t) < 1)
            Rf_error("targets[[%d]] must be a non-empty double vector", k + 1);
        for (int i = 0; i < n; i++)
            if (INTEGER(g)[i] < -1 || INTEGER(g)[i] >= Rf_length(t))
                Rf_error("group_ids[[%d]] has an entry outside [-1, %d)", k + 1, Rf_length(t));
    }
}

// CalibState over the R inputs; `w` is the weight buffer the core reads and writes.
struct HookState {
    std::vector<const int32_t*> gid;
    std::vector<const double*>  tgt;
    std::vector<int>            cats;
    std::vector<double>         w;
    lbw::CellTable              cells;
    lbw::CalibState             st{};
    HookState(SEXP group_ids, SEXP targets, SEXP weights)
        : w(REAL(weights), REAL(weights) + Rf_length(weights)) {
        const int K = Rf_length(group_ids);
        for (int k = 0; k < K; k++) {
            gid.push_back(INTEGER(VECTOR_ELT(group_ids, k)));
            tgt.push_back(REAL(VECTOR_ELT(targets, k)));
            cats.push_back(Rf_length(VECTOR_ELT(targets, k)));
        }
        st.n = static_cast<int>(w.size());
        st.K = K;
        st.weights    = w.data();
        st.group_ids  = gid.data();
        st.cat_counts = cats.data();
        st.targets    = tgt.data();
        st.max_weight = std::numeric_limits<double>::max();
        st.tol_abs    = 1e-6;
        st.inner_max_iter = 500;
        lbw::build_cell_table(st.n, K, gid.data(), cats.data(), w.data(), cells);
        st.cells = &cells;
    }
};
} // namespace

// test-only: lbw::MarginGroups on a table with one cell per element of the margins (0-based, -1 = missing).
// Returns list(sums of x, sums over the missing cells, 1 + A'a, A diag(d) A', its e).
extern "C" SEXP C_lbw_margin_groups(SEXP cells, SEXP cat_counts, SEXP x_and_d, SEXP a) {
    if (TYPEOF(cells) != VECSXP || TYPEOF(cat_counts) != INTSXP || TYPEOF(x_and_d) != REALSXP || TYPEOF(a) != REALSXP)
        Rf_error("cells must be a list, cat_counts integer, x_and_d and a double");
    const int K = Rf_length(cells), M = Rf_length(x_and_d) / 2, nc = Rf_length(a);
    if (K < 1 || K > lbw::K_MAX || Rf_length(cat_counts) != K) Rf_error("need 1 to %d margins", lbw::K_MAX);
    int sum = 0;
    for (int k = 0; k < K; k++) {
        SEXP g = VECTOR_ELT(cells, k);
        if (TYPEOF(g) != INTSXP || Rf_length(g) != M) Rf_error("each margin needs one integer per cell");
        for (int c = 0; c < M; c++) if (INTEGER(g)[c] < -1 || INTEGER(g)[c] >= INTEGER(cat_counts)[k]) Rf_error("category out of range");
        sum += INTEGER(cat_counts)[k];
    }
    if (sum != nc) Rf_error("a needs one value per category");
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 5));
    const int size[] = {nc, K, M, nc * nc, nc + K};
    for (int i = 0; i < 5; i++) SET_VECTOR_ELT(out, i, Rf_allocVector(REALSXP, size[i]));
    auto part = [&](int i) { return REAL(VECTOR_ELT(out, i)); };
    {
        lbw::CellTable ct;
        ct.M_cell = M;
        for (int k = 0; k < K; k++) {
            const int* g = INTEGER(VECTOR_ELT(cells, k));
            ct.g_per_cell.emplace_back(g, g + M);
            ct.has_na.push_back(std::count(g, g + M, -1) > 0);
        }
        lbw::MarginGroups groups(ct, K, INTEGER(cat_counts));
        groups.sums(REAL(x_and_d), part(0), part(1));
        groups.spread(1.0, REAL(a), part(2));
        groups.normal_equations(REAL(x_and_d) + M, part(3), nc, part(4));
    }
    UNPROTECT(1);
    return out;
}

// test-only: lbw::expand_obs on one cell table. d and cell (0-based) per row, X and D per cell.
extern "C" SEXP C_lbw_expand_obs(SEXP d, SEXP cell, SEXP X, SEXP D) {
    const int n = Rf_length(d), M = Rf_length(X);
    hook_check_real(d, n, "d");
    hook_check_real(X, M, "X");
    hook_check_real(D, M, "D");
    if (TYPEOF(cell) != INTSXP || Rf_length(cell) != n)
        Rf_error("cell must be an integer vector of length %d", n);
    for (int i = 0; i < n; i++)
        if (INTEGER(cell)[i] < 0 || INTEGER(cell)[i] >= M)
            Rf_error("cell has an entry outside [0, %d)", M);
    SEXP out = PROTECT(Rf_allocVector(REALSXP, n));
    {
        lbw::CellTable ct;
        ct.M_cell = M;
        ct.cell_of.assign(INTEGER(cell), INTEGER(cell) + n);
        lbw::expand_obs(ct, REAL(X), REAL(D), REAL(d), REAL(out), n);
    }
    UNPROTECT(1);
    return out;
}

// test-only: the metric and status chain of an exit on given weights. metrics =
// compute_cell_metrics at total W; max_error and status_regated = report_returned_metrics
// and regate_on_selected_metric at abs_tol; status, message and auto_retry after check_returned_weights.
extern "C" SEXP C_lbw_metric_probe(SEXP group_ids, SEXP targets, SEXP w, SEXP W,
                                   SEXP status_in, SEXP abs_tol) {
    const int n = Rf_length(w), s_in = scalar_int(status_in, "status_in");
    const double W_tot = scalar_real(W, "W"), tol = scalar_real(abs_tol, "abs_tol");
    hook_check_real(w, n, "w");
    hook_check_margins(group_ids, targets, n);
    double m_out[7] = {}, max_error = 0.0;
    int rc = 0, status_regated = s_in, status = s_in;
    bool auto_retry = false;
    char message[256] = {};
    {
        HookState h(group_ids, targets, w);
        lbw::CellTable ct;
        const std::vector<double> ones(n, 1.0);
        rc = lbw::build_cell_table(n, h.st.K, h.gid.data(), h.cats.data(), ones.data(), ct);
        if (rc == 0) {
            std::vector<double> X(ct.M_cell, 0.0);
            for (int i = 0; i < n; i++) X[ct.cell_of[i]] += h.w[i];
            std::vector<double> bucket(*std::max_element(h.cats.begin(), h.cats.end()));
            const lbw::CellMetrics m = lbw::compute_cell_metrics(h.st, ct, X, W_tot, bucket);
            const double v[7] = {m.errRp, m.mean_err, m.kl, m.chi2, m.grake_norm, m.l1, m.marginal_kl};
            std::copy(v, v + 7, m_out);
            lbw::DispatchResult out;
            lbw::CalibResult base;
            base.status = s_in;
            const double metric = lbw::report_returned_metrics(h.st, ct, h.w.data(), base);
            max_error = base.max_error;
            h.st.tol_abs = tol;
            lbw::regate_on_selected_metric(base, h.st, metric, 0);
            status_regated = base.status;
            out.status = base.status;
            lbw::check_returned_weights(h.st, out);
            status = out.status;
            auto_retry = out.auto_retry;
            std::snprintf(message, sizeof(message), "%s", out.solver_message);
        }
    }
    if (rc != 0) Rf_error("build_cell_table failed (rc=%d)", rc);
    const char* names[] = {"metrics", "max_error", "status_regated", "status", "message", "auto_retry", ""};
    SEXP ret = PROTECT(Rf_mkNamed(VECSXP, names));
    const char* m_names[] = {"errRp", "mean_err", "kl", "chi2", "grake_norm", "l1", "marginal_kl", ""};
    SEXP met = PROTECT(Rf_mkNamed(REALSXP, m_names));
    std::copy(m_out, m_out + 7, REAL(met));
    SET_VECTOR_ELT(ret, 0, met);
    SET_VECTOR_ELT(ret, 1, Rf_ScalarReal(max_error));
    SET_VECTOR_ELT(ret, 2, Rf_ScalarInteger(status_regated));
    SET_VECTOR_ELT(ret, 3, Rf_ScalarInteger(status));
    SET_VECTOR_ELT(ret, 4, Rf_mkString(message));
    SET_VECTOR_ELT(ret, 5, Rf_ScalarLogical(auto_retry));
    UNPROTECT(2);
    return ret;
}

// test-only: lbw::compute_weight_kl on given masses.
extern "C" SEXP C_lbw_weight_kl(SEXP X, SEXP X_init, SEXP n) {
    const int M = Rf_length(X);
    hook_check_real(X, M, "X");
    hook_check_real(X_init, M, "X_init");
    const int n_i = scalar_int(n, "n");
    return Rf_ScalarReal(lbw::compute_weight_kl(REAL(X), REAL(X_init), M, n_i));
}

// test-only: chebyshev_ipm with an obs-level warm vector and without one.
extern "C" SEXP C_lbw_chebyshev_warm(SEXP group_ids, SEXP targets, SEXP weights, SEXP warm,
                                     SEXP min_weight, SEXP max_weight) {
    const int n = Rf_length(weights);
    hook_check_real(weights, n, "weights");
    hook_check_real(warm, n, "warm");
    const double lo = scalar_real(min_weight, "min_weight"), hi = scalar_real(max_weight, "max_weight");
    hook_check_margins(group_ids, targets, n);
    const char* names[] = {"warm", "cold", "status_warm", "status_cold", ""};
    SEXP ret = PROTECT(Rf_mkNamed(VECSXP, names));
    SEXP ww = PROTECT(Rf_allocVector(REALSXP, n)), wc = PROTECT(Rf_allocVector(REALSXP, n));
    int s_warm = 0, s_cold = 0;
    {
        HookState hw(group_ids, targets, weights), hc(group_ids, targets, weights);
        hw.st.min_weight = hc.st.min_weight = lo;
        hw.st.max_weight = hc.st.max_weight = hi;
        s_warm = lbw::chebyshev_ipm(hw.st, std::vector<double>(REAL(warm), REAL(warm) + n)).base.status;
        s_cold = lbw::chebyshev_ipm(hc.st).base.status;
        std::copy(hw.w.begin(), hw.w.end(), REAL(ww));
        std::copy(hc.w.begin(), hc.w.end(), REAL(wc));
    }
    SET_VECTOR_ELT(ret, 0, ww);
    SET_VECTOR_ELT(ret, 1, wc);
    SET_VECTOR_ELT(ret, 2, Rf_ScalarInteger(s_warm));
    SET_VECTOR_ELT(ret, 3, Rf_ScalarInteger(s_cold));
    UNPROTECT(3);
    return ret;
}

SEXP C_rk_design_effect(SEXP weights_sexp, SEXP outcome_sexp, SEXP group_ids_sexp, SEXP cat_counts_sexp) {
    if (TYPEOF(weights_sexp) != REALSXP)
        Rf_error("design_effect: 'weights' must be REALSXP (got TYPEOF=%d)", TYPEOF(weights_sexp));
    const int n = Rf_length(weights_sexp);
    const double* outcome = nullptr;
    if (!Rf_isNull(outcome_sexp)) {
        if (TYPEOF(outcome_sexp) != REALSXP || Rf_length(outcome_sexp) != n)
            Rf_error("design_effect: 'outcome' must be NULL or a double vector of length %d", n);
        outcome = REAL(outcome_sexp);
    }
    const int K = outcome ? Rf_length(group_ids_sexp) : 0;
    const int32_t** group_ids = nullptr;
    const int* cat_counts = nullptr;
    if (K > 0) {
        if (TYPEOF(group_ids_sexp) != VECSXP || TYPEOF(cat_counts_sexp) != INTSXP || Rf_length(cat_counts_sexp) != K)
            Rf_error("design_effect: 'group_ids' must be a list and 'cat_counts' an integer vector of the same length");
        cat_counts = INTEGER(cat_counts_sexp);
        group_ids = (const int32_t**) R_alloc(K, sizeof(int32_t*));
        for (int k = 0; k < K; k++) {
            SEXP g = VECTOR_ELT(group_ids_sexp, k);
            if (TYPEOF(g) != INTSXP || Rf_length(g) != n)
                Rf_error("design_effect: group_ids[[%d]] must be an integer vector of length %d", k + 1, n);
            group_ids[k] = INTEGER_RO(g);
        }
    }

    rk_design_effect_result_t out;
    const int status = rk_design_effect(REAL(weights_sexp), outcome, group_ids, cat_counts, n, K, &out);
    if (status != RK_OK)
        Rf_error("design_effect: %s", out.message);

    SEXP res       = PROTECT(Rf_allocVector(VECSXP, 3));
    SEXP res_names = PROTECT(Rf_allocVector(STRSXP, 3));
    SET_VECTOR_ELT(res, 0, Rf_ScalarReal(out.deff_K));
    SET_STRING_ELT(res_names, 0, Rf_mkChar("deff_K"));
    SET_VECTOR_ELT(res, 1, Rf_ScalarReal(out.deff_H));
    SET_STRING_ELT(res_names, 1, Rf_mkChar("deff_H"));
    SET_VECTOR_ELT(res, 2, Rf_mkString(out.message));
    SET_STRING_ELT(res_names, 2, Rf_mkChar("message"));
    Rf_setAttrib(res, R_NamesSymbol, res_names);
    UNPROTECT(2);  // res_names adopted by res; res returned (protected by caller)
    return res;
}

} // extern "C"
