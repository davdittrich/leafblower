#pragma once
// calib_dispatch.hpp — shared CalibMetric / CalibRule helpers (WU-B).
// Eliminates triplicated switch blocks across oris, raking, and lbfgsb_solver.
//
// Semantics:
//   select_metric — map CalibMetric enum → the pre-computed scalar value.
//   apply_rule    — apply a CalibRule stopping condition, updating prev in-place.
//
// apply_rule behaviour (all rules require tol > 0 and finite curr):
//   THRESHOLD  : curr < tol, or a KL metric below its rounding level (kl_rounding_level)
//   IMPROVEMENT: |curr - prev| / prev < tol
//                Special: curr <= 1e-15 → trivially converged (metric at machine zero).
//                Skip (false) when prev is non-finite or prev <= 1e-15 (first check).
//   PLATEAU    : !(curr < prev * (1 - tol))  — i.e. metric did not improve by ≥tol fraction.
//                A KL metric <= 1e-15 has fired too, as in IMPROVEMENT.
//                Skip (false) when prev is non-finite (first check).
//
// The caller is responsible for passing the correct local variable names for each
// metric; lbfgsb passes pct_change for L1_WEIGHT because it is a batch solver.

#include "leafblower.h"
#include "types.hpp"
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <numeric>
#include "cell_table.hpp"
#include "calib_validate.hpp"
#include <vector>
#include <algorithm>
#include <cassert>
#include <cfloat>
#include <cstring>
#include "lbw_math.hpp"
#include "sinkhorn.hpp"
#include "greg.hpp"
#include "greenkhorn.hpp"
#include "logit_calib.hpp"
#include "oris.hpp"
#include "chebyshev.hpp"
#include "raking.hpp"
#include "newton_calib.hpp"

namespace lbw {

// Single source of truth for rk_algorithm_t -> algorithm name (SC1, plan
// 07). Positional, indexed by the enum value; slots 2 (removed LBFGSB) and
// 7 (withdrawn GRAKE) stay permanently empty holes (CLAUDE.md: "enum slots
// 2 and 7 permanently reserved"). Both bridges read from this ONE table;
// previously r_bridge.cpp and c_api.cpp each carried an independent,
// hand-synced copy that had already drifted (r_bridge: lowercase canonical
// names identical to kAlgMap's keys below; c_api: different display
// spellings -- "ORIS"/"ORIS-soft"/"(reserved)"/"(gap)" -- for the same
// slots). r_bridge.cpp's spellings win: they feed a STRUCTURED, tested
// SEXP result field (r_bridge.cpp's res_list element 3, the R-visible
// `algorithm_used` string), not just free text, so they cannot change.
// c_api.cpp's spellings only ever fed rk_result_t's default `message` free
// text (grepped: no R/Python test or R/harvest.R asserts on that specific
// capitalization) and converge to these canonical names with this
// migration -- see 02-07-SUMMARY.md for the observability finding.
inline constexpr const char* kAlgNames[] = {
    "",           // 0 = RK_ALG_AUTO
    "oris",       // 1 = RK_ALG_ORIS
    "",           // 2 = (removed lbfgsb slot)
    "raking",     // 3 = RK_ALG_RAKING
    "sinkhorn",   // 4 = RK_ALG_SINKHORN
    "chebyshev",  // 5 = RK_ALG_CHEBYSHEV
    "greg",       // 6 = RK_ALG_GREG
    "",           // 7 = deprecated GRAKE
    "oris_soft",  // 8 = RK_ALG_ORIS_SOFT
    "greenkhorn", // 9 = RK_ALG_GREENKHORN
    "logit",      // 10 = RK_ALG_LOGIT
    "newton_kl",  // 11 = RK_ALG_NEWTON_KL
};
inline constexpr int kAlgNamesLen = 12;
static_assert(RK_ALG_NEWTON_KL == 11,
    "lbw::kAlgNames table needs update on enum change");
static_assert(sizeof(kAlgNames) / sizeof(kAlgNames[0]) == 12,
    "lbw::kAlgNames must cover all 12 enum slots 0..11");

// Select the active metric value from the pre-computed metric set.
// The caller provides all seven metric values in canonical order; only the
// one matching `metric` is used. marginal_kl defaults to 0.0 for callers
// that pre-date MARGINAL_KL=6 and do not compute it.
inline double select_metric(
    CalibMetric metric,
    double max_err,
    double mean_err,
    double kl,
    double chi2,
    double grake_norm,
    double l1_weight,
    double marginal_kl = 0.0) noexcept
{
    switch (metric) {
        case CalibMetric::MAX_ERR:     return max_err;
        case CalibMetric::MEAN_ERR:    return mean_err;
        case CalibMetric::KL:          return kl;
        case CalibMetric::CHI2:        return chi2;
        case CalibMetric::GRAKE_NORM:  return grake_norm;
        case CalibMetric::L1_WEIGHT:   return l1_weight;
        case CalibMetric::MARGINAL_KL: return marginal_kl;
    }
    return max_err;  // unreachable; exhaustive enum silences -Wreturn-type
}

/// The value of a KL metric that rounding alone can give an exact fit of n rows; 0 for the
/// other metrics. A share of the returned weights is exact to the relative error
/// g = 8 (n + 4) 2^-53 (cell sums, expansion to rows, sums over the rows), and a margin whose
/// shares are off by g has KL <= g^2 / 2. A KL is >= 0, so below this level no later step can
/// gain more than the level itself: a stop threshold under it counts as reached. The status
/// still compares the returned weights with the user's own tolerance.
inline double kl_rounding_level(CalibMetric metric, int n, int K) noexcept {
    const double g = 8.0 * (n + 4.0) * 0x1p-53;
    if (metric == CalibMetric::KL)          return 0.5 * g * g;      // max over margins
    if (metric == CalibMetric::MARGINAL_KL) return 0.5 * g * g * K;  // sum over margins
    return 0.0;
}

// Apply the stopping rule. kl_level = kl_rounding_level of the metric that curr holds.
// `prev` is read here and updated to curr ONLY when the rule did NOT fire
// (converged == false).  When convergence fires, prev is left at its
// pre-call value so the caller can distinguish "at-convergence baseline"
// from the halting curr.  Callers that continue iterating despite a fired
// rule (e.g. stop_when=ALL waiting on a second criterion) must update prev
// themselves (see check_convergence below).
//
// Note: lbfgsb_solver does NOT use this helper because it is a batch solver
// with no per-iteration baseline; it retains its own THRESHOLD-only logic.
inline bool apply_rule(
    CalibRule rule,
    double    curr,
    double&   prev,   // in-out: updated to curr on return ONLY when not converged
    double    tol,
    double    kl_level) noexcept
{
    if (!std::isfinite(curr) || tol <= 0.0) return false;

    bool converged = false;
    switch (rule) {
        case CalibRule::THRESHOLD:
            converged = (curr < std::max(tol, kl_level));
            break;

        case CalibRule::IMPROVEMENT: {
            // When curr is at machine-zero the metric cannot improve further;
            // treat relative change as 0 (trivially converged).
            if (curr <= 1e-15) {
                converged = true;
            } else if (std::isfinite(prev) && prev > 1e-15) {
                const double rel = std::fabs(curr - prev) / prev;
                converged = (rel < tol);
            }
            // else: first check (prev==inf) or prev near-zero → skip
            break;
        }

        case CalibRule::PLATEAU:
            // Converge when curr did NOT drop by at least tol fraction vs prev.
            // Skip on first check (prev==inf).
            // B17: when prev=0 and curr>0, !(curr < 0*(1-tol)) = !(curr < 0) fires
            // spuriously — a non-zero metric after a zero baseline is a rebound,
            // not a plateau. Only evaluate when prev>0 or when both prev=0 and
            // curr=0 (metric genuinely flatlined at zero → legitimate plateau).
            if (std::isfinite(prev) && (prev > 0.0 || curr <= 0.0)) {
                converged = !(curr < prev * (1.0 - tol)) ||
                            (kl_level > 0.0 && prev > 0.0 && curr <= 1e-15);
            }
            break;
    }

    // Route A: early-return on short-circuit halt — prev retains at-convergence
    // baseline value, NOT the post-halt curr.  This prevents prev from leaking
    // the halting curr into any re-entry path (homotopy restart, SRAA, diagnostics).
    if (converged) return true;

    prev = curr;   // sliding-window baseline for next call (only when not converged)
    return false;
}

struct CellMetrics {
    double errRp       = 0.0;
    double mean_err    = 0.0;
    double kl          = 0.0;   // MAX over margins of per-margin KL (back-compat)
    double chi2        = 0.0;
    double grake_norm  = 0.0;
    double l1          = 0.0;
    double marginal_kl = 0.0;   // SUM over margins of per-margin KL (flat-path marginal_kl)
};

/// Unified best-iterate tracker shared across all solvers.
/// Each solver maintains one instance and calls update() every iteration.
/// Replaces ad-hoc best_metric_seen / best_iter_val / best_objective_seen
/// variables that were duplicated (with inconsistent init semantics) across
/// oris, raking, sinkhorn, greenkhorn, and newton_calib.
struct BestIterTracker {
    double best_metric    = std::numeric_limits<double>::infinity();
    double best_objective = std::numeric_limits<double>::infinity(); // weight-KL at best iter
    int    best_iter      = -1;
    std::vector<double> best_weights;

    /// Returns true if this is a new best (metric strictly improved).
    bool update(double metric, double objective, int iter,
                const std::vector<double>& weights) {
        if (metric < best_metric) {
            best_metric    = metric;
            best_objective = objective;
            best_iter      = iter;
            best_weights   = weights;
            return true;
        }
        return false;
    }

    bool has_best() const { return best_iter >= 0; }
};

/// Convenience overload: select the convergence metric value from a CellMetrics struct.
inline double select_metric(CalibMetric metric, const CellMetrics& m) noexcept {
    return select_metric(metric, m.errRp, m.mean_err, m.kl, m.chi2,
                         m.grake_norm, m.l1, m.marginal_kl);
    // marginal_kl now tracked (Σ_k per-margin KL) — previously omitted, which
    // defaulted to 0.0 and instant-triggered convergence for metric="marginal_kl".
}

/// The ABSOLUTE part of the stop predicate as one threshold: a metric meets the run's
/// tolerance iff `curr < convergence_abs_tol(...)`. check_convergence's abs-only and
/// fallback branches call it. absolute_tol when set; with pct_tol also set under
/// THRESHOLD (apply_rule: curr < pct_tol), an ANY run halts on either (the larger)
/// and an ALL run needs both (the smaller); pct_tol alone under THRESHOLD; otherwise
/// `tol_abs_fallback`. The history-based part (IMPROVEMENT / PLATEAU relative change)
/// has no meaning on a single returned vector and is dropped, so a relative-rule run
/// with no absolute_tol is judged on the fallback.
inline double convergence_abs_tol(const CalibConvergenceCfg& cfg,
                                  double tol_abs_fallback) noexcept {
    const bool have_pct = (cfg.pct_tol > 0.0), have_abs = (cfg.absolute_tol > 0.0);
    const bool pct_thr  = have_pct && cfg.rule == CalibRule::THRESHOLD;
    if (have_abs && pct_thr)
        return (cfg.stop_when == CalibStopWhen::ANY)
                   ? std::max(cfg.absolute_tol, cfg.pct_tol)
                   : std::min(cfg.absolute_tol, cfg.pct_tol);
    if (have_abs) return cfg.absolute_tol;
    return pct_thr ? cfg.pct_tol : tol_abs_fallback;
}

// Returns true when the convergence criterion fires. Updates prev_metric via apply_rule.
// CalibState::tol_abs is the threshold when neither pct_tol nor absolute_tol is set.
//
// prev_metric contract (post-call):
//   - Halting (returns true):  prev_metric retains pre-call value (at-convergence baseline).
//   - Continuing (returns false): prev_metric = curr (sliding-window updated for next check).
//
// For stop_when=ALL: apply_rule fires when the pct criterion alone is met, but the driver
// continues until abs also fires.  In that case apply_rule leaves prev un-updated (Route A);
// we restore prev_metric = curr here so the next check computes improvement/plateau correctly.
inline bool check_convergence(
    const CalibState& st,
    const CellMetrics& m,
    double& prev_metric) noexcept
{
    const CalibConvergenceCfg& cfg = st.convergence_cfg;
    const double level = kl_rounding_level(cfg.metric, st.n, st.K);
    const double curr = select_metric(cfg.metric, m);
    const bool have_pct = (cfg.pct_tol > 0.0), have_abs = (cfg.absolute_tol > 0.0);
    const bool c_abs = have_abs && (curr < std::max(cfg.absolute_tol, level));
    const bool c_pct = have_pct && apply_rule(cfg.rule, curr, prev_metric, cfg.pct_tol, level);
    if (have_pct && have_abs) {
        const bool halting = (cfg.stop_when == CalibStopWhen::ALL)
                             ? (c_pct && c_abs) : (c_pct || c_abs);
        // apply_rule left prev un-updated when c_pct fired (Route A).  If the driver is
        // continuing (not halting), advance the sliding window so the next check has a
        // correct baseline.
        if (!halting && c_pct) prev_metric = curr;
        return halting;
    }
    if (have_pct) return c_pct;
    return curr < std::max(convergence_abs_tol(cfg, st.tol_abs), level);  // abs-only or fallback
}

// GH1-F8: a target is a share of the weight that has a category in its margin. In a margin with
// missing rows (CellTable::has_na) the constraint of category j is S_j = t_j D, D = the sum of the
// S_j; the missing mass is free. The five functions below are the only owners of that rule.

/// D, the weight that the targets of margin k refer to: `W` in a margin without missing rows. A
/// margin without any weight in its categories has no shares: against W its targets are not met.
inline double margin_total(const CellTable& ct, int k, const double* S, int nj, double W) noexcept {
    if (!ct.has_na[k]) return W;
    double D = 0.0;
    for (int j = 0; j < nj; j++) D += S[j];
    return D > 0.0 ? D : W;
}

/// The targets of each margin divided by their sum, which the validation allows to be 1 +- 1e-6. A sum
/// that equals 1 within its own rounding keeps every bit. store owns the values; the return value points into it.
inline std::vector<const double*> targets_over_sum(int K, const int* cat_counts, const double* const* t,
                                                   std::vector<std::vector<double>>& store) {
    store.resize(K);
    std::vector<const double*> out(K);
    for (int k = 0; k < K; k++) {
        store[k].assign(t[k], t[k] + cat_counts[k]);
        const double sum = std::accumulate(store[k].begin(), store[k].end(), 0.0);
        if (std::fabs(sum - 1.0) > cat_counts[k] * DBL_EPSILON)
            for (double& v : store[k]) v /= sum;
        out[k] = store[k].data();
    }
    return out;
}

/// e^x / (1 + e^x): the part of a total whose log odds are x, exact also when it is tiny.
inline double odds_share(double x) noexcept {
    return x > 0.0 ? 1.0 / (1.0 + std::exp(-x)) : std::exp(x) / (1.0 + std::exp(x));
}

/// The KL projection of the masses (S, na) onto {S_j = t_j c, all masses sum to B}: c = B c0 / (c0 + na),
/// log c0 = sum t_j log(S_j / t_j). na_factor = c / c0 is the factor of the missing cells, equal
/// to prod f_j^t_j over the factors f_j = t_j c / S_j. odds = log(c / missing).
/// False: a category with a target has no mass.
struct NamedMass { double c, missing, na_factor, log_c0, odds; };
inline bool named_mass(const double* t, const double* S, int nj, double na, double B, NamedMass& m) noexcept {
    m.log_c0 = 0.0;
    for (int j = 0; j < nj; j++) {
        if (!(t[j] > 0.0)) continue;
        if (!(S[j] > 0.0 && S[j] <= DBL_MAX)) return false;
        m.log_c0 += t[j] * (std::log(S[j]) - std::log(t[j]));
    }
    m.odds      = m.log_c0 - std::log(na);  // na = 0: +Inf
    m.c         = B * odds_share(m.odds);
    m.missing   = B * odds_share(-m.odds);
    m.na_factor = B / (std::exp(m.log_c0) + na);
    return true;
}

/// The values of c that the box allows in margin k: t_j c within the bounds of category j, and
/// B - c within the bounds of the missing cells. Empty: the margin cannot meet its targets.
/// at_lo, at_hi: the category that sets the end, -1 for the missing cells.
struct NamedRange {
    double lo, hi;
    int at_lo = -1, at_hi = -1;
    bool empty() const noexcept { return lo > hi * (1.0 + 1e-9); }
};
inline NamedRange named_range(const CalibState& st, const CellTable& ct, int k, const double* L,
                              const double* U, double B) {
    const int nj = st.cat_counts[k];
    std::vector<double> l(nj + 1, 0.0), u(nj + 1, 0.0);
    for (int c = 0; c < ct.M_cell; c++) {
        const int g = ct.g_per_cell[k][c], j = g < 0 ? nj : g;
        l[j] += L[c]; u[j] += U[c];
    }
    NamedRange r{std::max(B - u[nj], 0.0), B - l[nj]};
    for (int j = 0; j < nj; j++) {
        const double t = st.targets[k][j];
        if (t > 0.0) {
            if (l[j] / t > r.lo) { r.lo = l[j] / t; r.at_lo = j; }
            if (u[j] / t < r.hi) { r.hi = u[j] / t; r.at_hi = j; }
        } else if (l[j] > 0.0) r.hi = -1.0;
    }
    return r;
}

/// The exact KL projection inside the box: the root of d = sum t_j log m_j - log m_na, m = the box
/// multipliers for the masses t_j c and the missing mass. u is log c when the missing cells keep
/// their masses, log(c / missing) when c + missing is fixed: d rises with u, with slope >= 1. u is
/// the root without active bounds, in [lo, hi] after the clamp. d(u, size) returns d and the sum of its
/// absolute terms; d of the returned u is in d_out: not 0 only at an end of the range.
template <class F>
inline double named_root(double lo, double hi, double u, F&& d, double& d_out) {
    double d_lo = 0.0, d_hi = 0.0;
    u = std::min(std::max(u, lo), hi);
    for (int i = 0;; i++) {
        double size = 0.0;
        d_out = d(u, size);
        if (!(std::fabs(d_out) > 1e-10 * size + 1e-15) || i == 50) return u;
        (d_out > 0.0 ? hi : lo) = u;
        (d_out > 0.0 ? d_hi : d_lo) = d_out;
        double next = u - d_out;
        if (d_hi > 0.0 && d_lo < 0.0) {
            next = lo - d_lo * (hi - lo) / (d_hi - d_lo);
            if (i % 3 == 2 || !std::isfinite(next)) next = 0.5 * (lo + hi);
        }
        next = std::min(std::max(next, lo), hi);
        if (next == u) return u;
        u = next;
    }
}

/// Multipliers r of the rows S_j - t_j D to the terms of the cells: r_j - t'r (a missing cell has none).
inline void row_multipliers(const CalibState& st, const CellTable& ct, const int* off, double* r) noexcept {
    for (int k = 0; k < st.K; k++) {
        if (!ct.has_na[k]) continue;
        double* rk = r + off[k];
        double s = 0.0;
        for (int j = 0; j < st.cat_counts[k]; j++) s += st.targets[k][j] * rk[j];
        for (int j = 0; j < st.cat_counts[k]; j++) rk[j] -= s;
    }
}

/// N = A diag(D) A' of the categories to P N P', the matrix of the rows S_j - t_j D, for the margins
/// with missing rows. e: A D 1 on entry, P A D 1 on return. v (optional, size nn): there the
/// diagonal of P N P' - e e' / d0 as a sum of non-negative terms (d0 = sum D).
inline void normal_rows(const CalibState& st, const CellTable& ct, const int* off, double* N,
                        std::size_t nn, double* e, double* v, double d0) {
    std::vector<double> s(nn);
    for (int k = 0; k < st.K; k++) {
        if (!ct.has_na[k]) continue;
        const int nj = st.cat_counts[k];
        const std::size_t a0 = off[k];
        const double* t = st.targets[k];
        double E = 0.0;
        for (int j = 0; j < nj; j++) E += e[a0 + j];
        std::fill(s.begin(), s.end(), 0.0);
        for (int j = 0; j < nj; j++) for (std::size_t b = 0; b < nn; b++) s[b] += N[(a0 + j) * nn + b];
        for (int j = 0; j < nj; j++) for (std::size_t b = 0; b < nn; b++) N[(a0 + j) * nn + b] -= t[j] * s[b];
        for (std::size_t a = 0; a < nn; a++) {
            if (a >= a0 && a < a0 + nj) continue;
            for (int j = 0; j < nj; j++) N[a * nn + a0 + j] = N[(a0 + j) * nn + a];
        }
        for (int i = 0; i < nj; i++) {
            double o = 0.0;
            for (int j = 0; j < nj; j++) if (j != i) o += e[a0 + j];
            const double u = 1.0 - t[i], p = e[a0 + i];
            for (int j = 0; j < nj; j++)
                N[(a0 + i) * nn + a0 + j] = i == j ? u * u * p + t[i] * t[i] * o
                                                   : t[i] * t[j] * E - t[j] * p - t[i] * e[a0 + j];
            if (v) v[a0 + i] = d0 > 0.0 ? (u * u * p * (d0 - p) + t[i] * t[i] * o * (d0 - o) + 2.0 * t[i] * u * p * o) / d0 : 0.0;
        }
        for (int j = 0; j < nj; j++) s[j] = e[a0 + j];
        for (int j = 0; j < nj; j++) {
            double o = 0.0;
            for (int i = 0; i < nj; i++) if (i != j) o += s[i];
            e[a0 + j] = (1.0 - t[j]) * s[j] - t[j] * o;
        }
    }
}

/// Aggregate cell masses X[] into margin k bucket[0..nj).
/// bucket must be pre-allocated to at least nj elements.
/// Zeroes bucket[0..nj) before accumulating.
inline void aggregate_to_margin(
    const CellTable& ct,
    const std::vector<double>& X,
    int k, int nj,
    double* bucket) noexcept
{
    std::fill(bucket, bucket + nj, 0.0);
    for (int c = 0; c < ct.M_cell; c++) {
        int g = ct.g_per_cell[k][c];
        if (g >= 0 && g < nj) bucket[g] += X[c];
    }
}

/// aggregate_to_margin for all K margins in one read of X: bucket receives the margins one
/// after the other, and na[k] the mass of margin k in no category (id -1). Each sum adds the
/// same terms in the same order, so it has the same bits.
/// Eight margins per pass keep eight sums in flight; one margin alone waits on its own last
/// addition. Raw pointers: -D_GLIBCXX_ASSERTIONS checks every vector index.
inline void aggregate_all_margins(const CalibState& st, const CellTable& ct,
                                  const double* X, double* bucket, double* na) noexcept {
    constexpr int B = 8;
    const int M = ct.M_cell;
    std::fill(na, na + st.K, 0.0);
    for (int k0 = 0; k0 < st.K; k0 += B) {
        const int m = std::min(B, st.K - k0);
        const int* g[B];
        unsigned nj[B];
        double* b[B];
        for (int t = 0; t < m; t++) {
            g[t]  = ct.g_per_cell[k0 + t].data();
            nj[t] = static_cast<unsigned>(st.cat_counts[k0 + t]);
            b[t]  = bucket;
            std::fill(bucket, bucket + nj[t], 0.0);
            bucket += nj[t];
        }
        auto pass = [&](int width) {
            for (int c = 0; c < M; c++) {
                const double x = X[c];
                for (int t = 0; t < width; t++) {
                    const unsigned j = static_cast<unsigned>(g[t][c]);  // NA (-1) is above nj
                    if (j < nj[t]) b[t][j] += x; else na[k0 + t] += x;
                }
            }
        };
        if (m == B) pass(B); else pass(m);
    }
}

/// NaN-sticky maximum: once m is NaN it stays NaN, so a non-finite residual is never
/// hidden behind a finite one.
inline void max_nan(double& m, double v) noexcept { if (v > m || std::isnan(v)) m = v; }

constexpr double kMetricEps = 1e-10;

/// h(x) = x - log(1 + x) for -0.2929 < x < 0.4142 without cancellation (fdlibm log kernel).
inline double x_minus_log1p(double x) noexcept {
    const double s = x / (2.0 + x), z = s * s;
    const double R = z * (6.666666666666735130e-01 + z * (3.999999999940941908e-01 +
        z * (2.857142874366239149e-01 + z * (2.222219843214978396e-01 +
        z * (1.818357216161805012e-01 + z * (1.531383769920937332e-01 +
        z * 1.479819860511658591e-01))))));
    return s * (x - R);
}

/// X log(X / D) - X + D for X >= 0, D > 0: X * h((D - X) / X) >= 0, 0 only at X = D.
/// d = D - X; pass it when the caller has it with less rounding.
inline double weight_kl_term(double X, double D, double d) noexcept {
    if (X == 0.0) return D;
    const double x = d / X, r = X / D;
    if (x > -0.2929 && x < 0.4142) return X * x_minus_log1p(x);
    return d + X * (std::isnormal(r) ? std::log(r) : std::log(X) - std::log(D));
}

/// The ONE owner of the KL term: one bin with target share T and achieved mass S of total W.
/// T > 0: t * h((s - t) / t) >= 0 with t = T + e, s = S / W + e, so S = 0 stays finite.
/// T = 0: the share S / W. Shares and targets that each sum to 1 make the sum over the bins
/// the generalized KL of the smoothed shares: every term is >= 0, relative error <= 1e-14
/// for T * W in the normal range (fma: S - T * W has one rounding).
/// The sum of T * log(t / s) has terms of both signs that cancel near a fit.
inline double kl_bin(double S, double W, double T) noexcept {
    if (!(T > 0.0)) return S / W;
    const double t = T + kMetricEps, d = std::fma(-T, W, S) / W, x = d / t;
    if (x > -0.2929 && x < 0.4142) return t * x_minus_log1p(x);
    return d - t * std::log((S / W + kMetricEps) / t);
}

// Compute 5 calibration metrics over all K margins from cell-level weight vector X.
// W = sum(X) — passed in to avoid recomputation.
// bucket: scratch, grown here to the total number of categories + K on the first call.
// kl and marginal_kl sum kl_bin over the bins of a margin. Every share is one of margin_total.
// extra=false skips chi2 and grake_norm and leaves them
// 0: errRp, mean_err, kl and marginal_kl come from the same single aggregation.
// A non-finite cell mass, or a W that is not finite and above 0, makes every metric NaN.
// The test is on entry because a NaN in an NA cell never reaches a bin.
inline CellMetrics compute_cell_metrics(
    const CalibState& st, const CellTable& ct,
    const std::vector<double>& X, double W,
    std::vector<double>& bucket, bool extra = true)
{
    CellMetrics m;
    bool finite = std::isfinite(W) && W > 0.0;
    const double* x = X.data();
    for (int c = 0; c < ct.M_cell; c++) finite &= std::isfinite(x[c]);
    if (!finite) {
        m.errRp = m.mean_err = m.kl = m.marginal_kl = m.chi2 = m.grake_norm =
            std::numeric_limits<double>::quiet_NaN();
        return m;
    }
    std::size_t n_bins = 0;
    for (int k = 0; k < st.K; k++) n_bins += static_cast<std::size_t>(st.cat_counts[k]);
    if (bucket.size() < n_bins + st.K) bucket.resize(n_bins + st.K);
    aggregate_all_margins(st, ct, x, bucket.data(), bucket.data() + n_bins);
    double mean_sum = 0.0;
    const double* S = bucket.data();
    for (int k = 0; k < st.K; S += st.cat_counts[k], k++) {
        const int nj = st.cat_counts[k];
        const double tot = margin_total(ct, k, S, nj, W);
        double max_k = 0.0, kl_k = 0.0;
        for (int j = 0; j < nj; j++) {
            double S_p = S[j] / tot, T = st.targets[k][j];
            double err = std::fabs(S_p - T);
            if (err > max_k)        max_k = err;
            if (err > m.errRp)      m.errRp = err;
            kl_k += kl_bin(S[j], tot, T);
            if (!extra) continue;
            double obs = S[j], pop = T * tot;
            // Pearson chi2: (obs - pop)^2 / pop. Skip bins with pop <= kMetricEps:
            // T_j = 0 means the bin is not part of the test (no expected count), and the
            // chi2 contribution is undefined under standard Pearson semantics. Prior
            // kChi2Floor=1.0 Laplace smoothing distorted contributions for rare bins
            // (pop ~ O(1)) by halving them; spec-correct treatment is exclusion.
            if (pop > kMetricEps)   m.chi2 += (obs - pop) * (obs - pop) / pop;
            double nm = std::fabs(obs - pop) / (1.0 + std::fabs(pop));
            if (nm > m.grake_norm)  m.grake_norm = nm;
        }
        mean_sum += max_k;
        if (kl_k > m.kl) m.kl = kl_k;   // MAX over margins (back-compat)
        m.marginal_kl += kl_k;          // SUM over margins (flat-path marginal_kl)
    }
    m.mean_err = (st.K > 0) ? mean_sum / static_cast<double>(st.K) : 0.0;
    return m;
}

/// Exact sign of a sum of 5 doubles (Shewchuk 1997, Grow-Expansion).
inline int exact_sign5(const double t[5]) noexcept {
    double e[5];
    int m = 0;
    for (int j = 0; j < 5; ++j) {
        double q = t[j];
        for (int i = 0; i < m; ++i) {
            const double s = q + e[i], bv = s - q;
            e[i] = (q - (s - bv)) + (e[i] - bv);
            q = s;
        }
        e[m++] = q;
    }
    for (int i = m - 1; i >= 0; --i)
        if (e[i] != 0.0) return e[i] > 0.0 ? 1 : -1;
    return 0;
}

/// sign((ph + pl) * 2^S - (k + h/2) * mD), h = +1 or -1.
inline int expand_mid_sign(double ph, double pl, int S, double mD, double k, double h) noexcept {
    const double kh = k * mD, kl = std::fma(k, mD, -kh);
    const double t[5] = {std::ldexp(ph, S), std::ldexp(pl, S), -kh, -kl, -0.5 * h * mD};
    return exact_sign5(t);
}

/// d * X / D for finite d, X, D > 0 whose quotient or product leaves the normal range.
/// Correctly rounded (ties to even) when the exact value lies below 2^-1022; a normal
/// result carries at most two roundings, relative error below 2^-52.
inline double expand_slow(double d, double X, double D) noexcept {
    int ed, ex, eD;
    const double md = std::frexp(d, &ed), mx = std::frexp(X, &ex), mD = std::frexp(D, &eD);
    const double ph = md * mx, pl = std::fma(md, mx, -ph), qh = ph / mD;
    const int e = ed + ex - eD, S = e + 1074;         // result = A * 2^-1074, A = (ph+pl)/mD * 2^S
    if (S < -1) return 0.0;                           // A < 2^(S+1) <= 1/2
    const double a = std::ldexp(qh, S);               // |a - A| < 2 for a < 2^52 + 4
    if (a >= 0x1p52 + 4.0) return std::ldexp(qh, e);  // normal result: two roundings
    double k = std::nearbyint(a);
    for (;;) {
        const int up = expand_mid_sign(ph, pl, S, mD, k, 1.0);
        if (up > 0 || (up == 0 && std::fmod(k, 2.0) != 0.0)) { k += 1.0; continue; }
        const int dn = expand_mid_sign(ph, pl, S, mD, k, -1.0);
        if (dn < 0 || (dn == 0 && std::fmod(k, 2.0) != 0.0)) { k -= 1.0; continue; }
        return std::ldexp(k, -1074);
    }
}

/// True when r = X / D and p = d * r prove that the exact d * X / D is normal, so p is
/// within 2^-52 of it. Both compares are strict: r == DBL_MIN may come from a subnormal
/// quotient that rounded up.
inline bool expand_fast_ok(double r, double p) noexcept {
    return r > DBL_MIN && r <= DBL_MAX && p > DBL_MIN && p <= DBL_MAX;
}

/// One row's share d of a cell of mass X and design mass D: d * X / D, contract of
/// expand_slow. A non-finite or negative argument gives NaN, never a valid-looking weight.
inline double expand_one(double d, double X, double D) noexcept {
    if (!(d >= 0.0 && d <= DBL_MAX && X >= 0.0 && X <= DBL_MAX && D >= 0.0 && D <= DBL_MAX))
        return std::numeric_limits<double>::quiet_NaN();
    if (X == 0.0 || D == 0.0 || d == 0.0) return 0.0;
    const double r = X / D, p = d * r;
    return expand_fast_ok(r, p) ? p : expand_slow(d, X, D);
}

/// GH1-F6: the ONE cell-to-row expansion: w_i = d_i * X_c / D_c with D_c = sum of d over the
/// cell. No per-obs clamp here (it distorts the margins) and no absolute mass guard: a
/// positive design mass of any size carries its solved mass. D_c is a running sum of
/// d_i >= 0 and rounding is monotone, so d_i <= D_c and the result is at most
/// X_c (1 + 2^-52): finite for every X_c the exits form. w may alias d.
inline void expand_obs(const CellTable& ct, const double* X, const double* D,
                       const double* d, double* w, int n) {
    std::vector<double> r(ct.M_cell);
    // expand_fast_ok(r[c], p) is p > above[c] and p <= DBL_MAX. A cell at 0 is common
    // (min_weight = 0) and its product 0 is exact, so it takes the same path: a branch per row
    // on the mass costs more than the whole expansion.
    std::vector<double> above(ct.M_cell);
    for (int c = 0; c < ct.M_cell; c++) {
        r[c] = (D[c] > 0.0) ? X[c] / D[c] : 0.0;
        above[c] = (X[c] == 0.0 && D[c] > 0.0 && D[c] <= DBL_MAX) ? -1.0
                 : (r[c] > DBL_MIN && r[c] <= DBL_MAX)            ? DBL_MIN : DBL_MAX;
    }
    for (int i = 0; i < n; i++) {
        const int c = ct.cell_of[i];
        assert(!(d[i] > D[c]));
        const double p = d[i] * r[c];
        w[i] = (p > above[c] && p <= DBL_MAX) ? p : expand_one(d[i], X[c], D[c]);
    }
}

/// Sentinel for "unbounded" max_weight upper bound. Chosen as 1e300 (not
/// std::numeric_limits<double>::infinity()) to preserve bit-exact numerical
/// behavior under clamp/multiply: a finite sentinel saturates products and
/// keeps downstream weight × cell-count arithmetic finite. parity_bench
/// rtol=1e-6 vs prior literal-1e300 build is the gate.
inline constexpr double kUnboundedSentinel = 1e300;

/// Default of rk_params_t::inner_max_iter. ORIS sizes its early homotopy levels from it.
inline constexpr int kDefaultMaxIter = 500;

/// Minimum total weight for which the Σw=n renormalization (norm = n/total_w) is
/// applied. Below this, total_w is treated as degenerate-zero: weights are left
/// unchanged rather than scaled by an enormous norm (a subnormal total_w ~1e-310
/// would overflow norm to +inf). 1e-100 keeps n/total_w well within double range
/// for any realistic n while rejecting only physically-meaningless near-zero sums.
#ifndef LBW_KMIN_SAFE_TOTAL_WEIGHT_DEFINED
#define LBW_KMIN_SAFE_TOTAL_WEIGHT_DEFINED
inline constexpr double kMinSafeTotalWeight = 1e-100;
#endif

/// The cap a box uses: at most kUnboundedSentinel, so that cap × cell count stays finite.
inline double resolve_hi(double max_weight) noexcept {
    return std::min(max_weight, kUnboundedSentinel);
}
inline double resolve_hi(const CalibState& st) noexcept { return resolve_hi(st.max_weight); }

// The per-cell box owner is cell_box / compute_cell_bounds in cell_table.hpp.

/// Exact KL box projection: x_i <- clamp(g * v_i, lo_i, hi_i) with sum x = S,
/// where v_i = x_i on entry. The ONE owner of every "fixed total under box
/// bounds" projection (cell-mass bound (bound_cell_mass), unit-mode finalize, raking
/// category fill, sinkhorn capacity step, oris_soft exit, Chebyshev warm start). Variable fixing (Bitran-Hax
/// 1981; Kiwiel 2008, JOTA 136): per pass the trial is t_i = g * v_i with g = (S - C) / sum v (multiply
/// only); only when sum v or g is not finite, or |g| < DBL_MIN, the free set is scaled
/// by its max v, t_i = g' * (v_i / vmax), g' = (S - C) / sum(v_i / vmax). The
/// violation side with the larger total excess (Up = sum(t_i - hi_i), Dn =
/// sum(lo_i - t_i)) is fixed at its bound, both sides when Up == Dn. C and the
/// sums are recomputed from the sets every pass (no running subtraction). Each
/// violating pass fixes >= 1 entry, so there is no pass cap and no sort.
/// `idx[0..m)` lists the entries of x to project; it is REORDERED (free set in
/// the prefix, fixed entries in the tail), so pass scratch, not the owner list.
/// lo(i)/hi(i) give the bounds of entry i. v_i <= 0 entries sit at lo_i. An
/// infeasible S gives all lo (S <= sum lo) or the bounds at capacity (S >=
/// sum hi over v > 0 plus lo over v = 0). A non-finite v_i makes the whole group
/// NaN (a solver failure must surface, never a valid-looking bound).
/// prior (GH1-F20, optional): when the entries v > 0 cannot hold S even at hi, they sit at hi
/// and the entries with v <= 0 and prior > 0 share the rest in the shape of prior, within
/// their bounds (the same projection, one level deep). Without prior they stay at lo.
/// Writes only confirmed pins first and the free values last. Returns the number
/// of entries returned at a bound that differs from their input (clamp actions).
/// mult (GH1-N2, optional) receives the multiplier g of the result: x_i = clamp(g v_i, lo_i, hi_i)
/// for every v_i > 0. When all of them sit on a bound, a range of g gives the same x, and mult is
/// the g of that range nearest to 1. NaN for a non-finite entry.
template <class LoF, class HiF>
inline int kl_box_project(double* x, int* idx, int m, double S, LoF lo, HiF hi,
                          const double* prior = nullptr, double* mult = nullptr) noexcept {
    if (mult) *mult = 1.0;
    if (m <= 0) return 0;
    double g_lo = 0.0, g_hi = std::numeric_limits<double>::infinity();  // mult: the range of g
    double sum_lo = 0.0, cap = 0.0;
    // prior only: the shortfall r + rc = S - cap by Neumaier's sum, taken while positive. Cap
    // terms are >= 0, so an S once covered stays covered, and rounding cannot hide a shortfall.
    double r = S, rc = 0.0;
    bool short_of_S = (prior != nullptr);
    for (int t = 0; t < m; ++t) {
        const double v = x[idx[t]];
        if (!std::isfinite(v)) {
            for (int u = 0; u < m; ++u)
                x[idx[u]] = std::numeric_limits<double>::quiet_NaN();
            if (mult) *mult = std::numeric_limits<double>::quiet_NaN();
            return 0;
        }
        // A multiplicative projection cannot lift v <= 0 off lo.
        const double l_t = lo(idx[t]), cap_t = row_has_support(v) ? hi(idx[t]) : l_t;
        sum_lo += l_t;
        cap    += cap_t;
        if (short_of_S) {
            const double s = r - cap_t;
            rc += (std::fabs(r) >= cap_t) ? (r - s) - cap_t : (-cap_t - s) + r;
            r = s;
            short_of_S = (r + rc > 0.0);
        }
    }
    int n_clamp = 0;
    auto pin = [&](int t, double b) {
        double& xi = x[idx[t]];
        if (mult && xi > 0.0 && lo(idx[t]) < hi(idx[t])) {
            if (b == lo(idx[t])) g_hi = std::min(g_hi, b / xi);
            else                 g_lo = std::max(g_lo, b / xi);
        }
        if (xi != b) ++n_clamp;
        xi = b;
    };
    // Rounding can leave g_lo one bit above g_hi.
    auto pinned_mult = [&] { if (mult) *mult = std::clamp(1.0, std::min(g_lo, g_hi), g_hi); };
    if (short_of_S) {
        double Sz = r + rc;  // the shortfall plus the lo of the entries that share it
        int z = 0;
        for (int t = 0; t < m; ++t) {
            const int i = idx[t];
            if (x[i] > 0.0)        { pin(t, hi(i)); continue; }
            if (!(prior[i] > 0.0)) { pin(t, lo(i)); continue; }
            Sz += lo(i);
            x[i] = prior[i];
            std::swap(idx[t], idx[z++]);
        }
        pinned_mult();
        return n_clamp + kl_box_project(x, idx, z, Sz, lo, hi);
    }
    if (S <= sum_lo || S >= cap) {
        // Infeasible S: all lo at sum_lo; at cap, hi where v > 0. When sum_lo == cap both give it.
        const bool at_lo = (S <= sum_lo || cap == sum_lo);
        for (int t = 0; t < m; ++t) {
            const int i = idx[t];
            pin(t, (at_lo || !(x[i] > 0.0)) ? lo(i) : hi(i));
        }
        pinned_mult();
        return n_clamp;
    }
    // sum v over the free set. A kept entry stays at its place t, so adding it here gives the
    // prefix order of a separate loop, and the same bits.
    double ssum = 0.0;
    int nf = m;
    for (int t = 0; t < nf; ) {
        const double v = x[idx[t]];
        if (v > 0.0) { ssum += v; ++t; continue; }
        pin(t, lo(idx[t]));
        std::swap(idx[t], idx[--nf]);
    }
    while (nf > 0) {
        double C = 0.0;
        for (int t = nf; t < m; ++t) C += x[idx[t]];
        // Fast path: g = (S - C) / sum v, trial g * v (multiply only). With a
        // finite sum and finite g, v <= sum v bounds g * v by |S - C| (no
        // overflow). Otherwise, and when g underflows, rescale by vmax (vs = 1 / vmax; v * vs <= 1).
        double mp = (S - C) / ssum;
        double vs = 1.0;
        if (!std::isfinite(ssum) || !std::isfinite(mp) || std::fabs(mp) < DBL_MIN) {
            double vmax = 0.0;
            for (int t = 0; t < nf; ++t) vmax = std::max(vmax, x[idx[t]]);
            ssum = 0.0;
            for (int t = 0; t < nf; ++t) ssum += x[idx[t]] / vmax;
            mp = (S - C) / ssum;
            vs = vmax;  // trial = mp * (v / vmax)
        }
        const bool scaled = (vs != 1.0);
        auto trial = [&](double v) { return scaled ? mp * (v / vs) : mp * v; };
        double up = 0.0, dn = 0.0;
        for (int t = 0; t < nf; ++t) {
            const int i = idx[t];
            const double tr = trial(x[i]);
            if (tr > hi(i))      up += tr - hi(i);
            else if (tr < lo(i)) dn += lo(i) - tr;
        }
        if (up == 0.0 && dn == 0.0) {
            for (int t = 0; t < nf; ++t) {
                const int i = idx[t];
                x[i] = trial(x[i]);
            }
            if (mult) *mult = mp / vs;
            return n_clamp;
        }
        const bool fix_up = (up >= dn), fix_lo = (dn >= up);
        ssum = 0.0;
        for (int t = 0; t < nf; ) {
            const int i = idx[t];
            const double v = x[i], tr = trial(v);
            if (fix_up && tr > hi(i))      { pin(t, hi(i)); std::swap(idx[t], idx[--nf]); }
            else if (fix_lo && tr < lo(i)) { pin(t, lo(i)); std::swap(idx[t], idx[--nf]); }
            else { ssum += v; ++t; }
        }
    }
    pinned_mult();
    return n_clamp;
}

/// One pass of kl_box_project_all: sorts every entry by its trial g v. C = the mass on a bound,
/// sv = sum v of the free entries, so phi(g) = C + g sv. Write also stores y = clamp(g v, lo, hi).
/// A function of its own: gcc then keeps the loop in vector form at every call site.
template <bool Write>
inline void box_pass(const double* x, double* y, int m, double g, const double* lo,
                     const double* hi, double& C_out, double& sv_out) noexcept {
    double C = 0.0, sv = 0.0;
#pragma omp simd reduction(+:C, sv)
    for (int i = 0; i < m; ++i) {
        const double v = x[i], l = lo[i], h = hi[i], t = g * v;
        const bool pos = v > 0.0, over = pos && t > h, under = pos && t < l;
        C  += (over ? h : (under ? l : (pos ? 0.0 : l))) + 0.0 * v;  // NaN if v is not finite
        sv += (pos && !over && !under) ? v : 0.0;
        // min and max, not branches: gcc vectorizes only this form.
        if constexpr (Write) y[i] = std::max(l, std::min(pos ? t : l, h));
    }
    C_out = C;
    sv_out = sv;
}

/// kl_box_project over a whole array, in vector passes: y = the projection of s * x onto sum S,
/// by semismooth Newton on phi(g) = sum clamp(g v, lo, hi) = S over v = x. The multiplier takes
/// s in, so s * x is never formed. A pass (box_pass) gives phi(g) and the linear piece for the
/// next g. phi is nondecreasing, and a pass with phi(g) = S (up to the rounding of S) has the
/// projection's multiplier. An entry v <= 0 goes to lo. y must not overlap x.
/// No fixed point (S outside the range, a non-finite entry, a cycle) goes to kl_box_project,
/// which always ends (idx: m scratch; prior: see there). g0 is the multiplier of s * x (1 without
/// a fixed point), a start for the next, similar input: it saves passes and moves the result by
/// rounding only. mult (optional) receives the multiplier of s * x in every case (kl_box_project).
/// With mult, a failed Newton run starts again from a bisection on log g: x can span hundreds of
/// orders of magnitude there, and kl_box_project needs a pass for almost each of them.
inline void kl_box_project_all(const double* x, double s, double* y, int* idx, int m, double S,
                               const double* lo, const double* hi, double& g0,
                               const double* prior = nullptr, double* mult = nullptr) noexcept {
    double g = g0 * s;
    bool solved = false, near = false;
    double C = 0.0, sv = 0.0;
    const auto newton = [&] { for (int k = 0; k < 12 && !solved; ++k) {
        if (near) box_pass<true>(x, y, m, g, lo, hi, C, sv);
        else      box_pass<false>(x, y, m, g, lo, hi, C, sv);
        // C >= S: the entries on a bound hold too much, so g is too large.
        const double next = (C < S) ? (S - C) / sv : 0.5 * g;
        if (!(sv > 0.0 && next > 0.0 && next <= DBL_MAX)) break;
        // (next - g) sv = S - phi(g). S scales the test: S - C has the rounding error of S, and
        // an entry on its bound can flip. A solved pass keeps the g that it summed and wrote.
        solved = near && C < S && std::fabs(next - g) * sv <= 4.0 * DBL_EPSILON * S;
        // The step is small: the next pass is likely the last, so it writes y too.
        near = std::fabs(next - g) <= 1e-5 * g;
        if (!solved) g = next;
    } };
    newton();
    if (!solved && mult) {
        double a = -700.0, b = 700.0;
        while (b - a > 1.0) {
            g = std::exp(0.5 * (a + b));
            box_pass<false>(x, y, m, g, lo, hi, C, sv);
            (C + g * sv < S ? a : b) = 0.5 * (a + b);
        }
        near = false;
        newton();
    }
    g0 = solved ? g / s : 1.0;
    if (mult) *mult = g0;
    if (!solved) {
        for (int i = 0; i < m; ++i) y[i] = s * x[i];
        std::iota(idx, idx + m, 0);
        kl_box_project(y, idx, m, S, [=](int i) { return lo[i]; }, [=](int i) { return hi[i]; }, prior,
                       mult);
    }
}

/// GH #1 T4a, GH1-F20: the ONE owner of the exit cell masses, in both bounds modes: scale to
/// sum n, then bound. X holds cell masses, D the design cell masses, L and U the cell box of
/// the mode (compute_cell_bounds). Y must not overlap X or D.
/// A cell without design mass counts as 0 in the total (its rows cannot carry mass; X * 0 keeps
/// a non-finite X visible as NaN). A total that is not finite or not above kMinSafeTotalWeight
/// leaves Y unscaled and returns false; check_returned_weights then stops it.
/// If every scaled cell s * X_c, s = n / total, is inside [L_c, U_c], Y = s * X. Else Y is the
/// exact KL box projection of s * X onto sum n (kl_box_project_all). A zero cell takes its lower
/// bound; when the other cells cannot hold n, the zero cells share the rest in the shape of D. A
/// cell with D_c = 0 has the box [0, 0] and goes to 0 (cell_box, preentry check 3b).
/// idx: M scratch. g: the multiplier's start and result (kl_box_project_all).
inline bool bound_cell_mass(const double* X, const double* D, int M, int n, const double* L,
                            const double* U, std::vector<int>& idx, double& g, double* Y) noexcept {
    double W = 0.0;
#pragma omp simd reduction(+:W)
    for (int c = 0; c < M; c++) W += (D[c] > 0.0) ? X[c] : X[c] * 0.0;
    const bool scaled = std::isfinite(W) && W > kMinSafeTotalWeight;
    if (!scaled) {
        for (int c = 0; c < M; c++) Y[c] = (D[c] > 0.0) ? X[c] : X[c] * 0.0;
        return false;
    }
    const double s = static_cast<double>(n) / W;
    bool inside = true;
    for (int c = 0; c < M && inside; c++)
        inside = !(s * X[c] < L[c] || s * X[c] > U[c]);
    if (inside) {
        for (int c = 0; c < M; c++) Y[c] = s * X[c];
    } else {
        kl_box_project_all(X, s, Y, idx.data(), M, static_cast<double>(n), L, U, g, D);
    }
    return true;
}

/// Exit-time weight finalization shared by solvers: cell masses X (design masses D) and
/// design weights d to row weights w. The order is scale, bounds, one expansion:
/// (1) and (2) bound_cell_mass, both modes: the cell masses go to total n, then into the cell
///     box of the mode at total n; nothing rescales after it. A degenerate total stays
///     unscaled and fails check_returned_weights.
///     Preentry admits only boxes that can hold n, so Σw = n within sum_n_slack.
/// (3) bounds_mode==CELL (cell mean within the bounds): expand_obs
///     shares each mass out by design weight, so the within-cell shape stays (no per-obs
///     clamp: that distorts marginals). A cell whose obs share one design weight gets that
///     weight clamped to the bounds (it is the cell mean; the clamp removes rounding only).
///     An obs can still sit outside the bounds when design weights differ inside its cell,
///     or when its cell has no positive mass; n_bounds_violated counts those obs.
///     bounds_mode==UNIT: expand_obs, then each cell with a row outside
///     [min_weight, max_weight] is projected (kl_box_project) from its DESIGN weights onto
///     its bounded mass Y_c, the total oris_exit_cells scores. The design weights decide
///     which rows can reach the cap (cell_box), so a supported row that the expansion
///     rounds to 0 keeps its capacity, and the rows can hold Y_c. The other cells keep the
///     expansion's bits. n_bounds_clamped counts the rows the fill moved to a bound.
/// w may alias d (the final iterate, st.weights); best snapshots pass their own buffer.
inline void finalize_weights_buf(const double* X, const double* D, const double* d, double* w,
                                 const CalibState& st, const CellTable& ct,
                                 int& n_bounds_violated, int& n_bounds_clamped) {
    const int n = st.n, M = ct.M_cell;
    std::vector<double> Y(M);
    n_bounds_violated = 0;
    n_bounds_clamped  = 0;
    std::vector<double> L, U;
    compute_cell_bounds(ct, st.min_weight, resolve_hi(st), st.bounds_mode, L, U);
    std::vector<int> cell_idx(M);
    double g = 1.0;
    const bool scaled = bound_cell_mass(X, D, M, n, L.data(), U.data(), cell_idx, g, Y.data());

    if (st.bounds_mode == RK_BOUNDS_CELL) {
        std::vector<char> one_w(M, 2);  // obs of a cell: 2 none yet, 1 one shared design weight, 0 mixed
        if (scaled) {
            std::vector<double> d1(M);
            for (int i = 0; i < n; i++) {
                const int c = ct.cell_of[i];
                if (one_w[c] == 2) { d1[c] = d[i]; one_w[c] = 1; }
                else if (d[i] != d1[c]) one_w[c] = 0;
            }
        }
        expand_obs(ct, Y.data(), D, d, w, n);
        // In a cell whose obs share one weight, that weight IS the cell mean (a cell mass of 0
        // implies min_weight = 0):
        // clamp it to [min_weight, max_weight]. The mean is already inside up to the
        // rounding of the bounded mass and the expansion; this removes only that rounding
        // (in-range weights are untouched, byte for byte).
        for (int i = 0; i < n; i++) {
            const int c = ct.cell_of[i];
            if (one_w[c] == 1) w[i] = std::clamp(w[i], st.min_weight, st.max_weight);
            if (w[i] > st.max_weight || w[i] < st.min_weight) ++n_bounds_violated;
        }
        return;
    }

    std::vector<double> d_copy;
    if (w == d) { d_copy.assign(d, d + n); d = d_copy.data(); }
    expand_obs(ct, Y.data(), D, d, w, n);
    const double lo_w = st.min_weight, hi_w = st.max_weight;
    std::vector<char> binding(M, 0);  // a NaN row is neither side: a NaN cell stays NaN
    for (int i = 0; i < n; i++)
        if (w[i] > hi_w || w[i] < lo_w) binding[ct.cell_of[i]] = 1;
    std::vector<std::vector<int>> rows(M);
    for (int i = 0; i < n; i++)
        if (binding[ct.cell_of[i]]) rows[ct.cell_of[i]].push_back(i);
    std::vector<double> x;    // the cell's design weights, projected in place
    std::vector<int> idx;
    for (int c = 0; c < M; c++) {
        const int m = static_cast<int>(rows[c].size());
        if (m == 0) continue;
        x.resize(m); idx.resize(m);
        for (int t = 0; t < m; t++) { x[t] = d[rows[c][t]]; idx[t] = t; }
        kl_box_project(x.data(), idx.data(), m, Y[c],
                       [lo_w](int) { return lo_w; }, [hi_w](int) { return hi_w; });
        for (int t = 0; t < m; t++) {
            double& wi = w[rows[c][t]];
            if ((x[t] == lo_w || x[t] == hi_w) && x[t] != wi) ++n_bounds_clamped;
            wi = x[t];
        }
    }
}

/// GH #1 S2c: report the cell-metric fields (max_error, mean_error, kl, chi2,
/// grake_norm) from the RETURNED obs weights `w` (aggregated to cell masses, W = sum w),
/// so a solver whose iterate differs from what finalize_weights_buf returns (unit
/// water-fill, cell-mode pre-bounds scale, best-iterate expansion) never reports the
/// iterate. This is the proportion-space residual of compute_cell_metrics, for every
/// solver. Zero returned mass: every
/// achieved proportion is 0, so the honest max_error is the largest target (the other
/// fields are left unchanged). Non-finite returned mass: every field and the return
/// value are NaN.
/// Returns the run's SELECTED convergence metric on the returned weights
/// (select_metric(cfg.metric)); in the degenerate case the largest target. For
/// l1_weight the value is the solver's last iterate change (base.l1_weight_change),
/// because that metric is not a function of the returned weights. Feed it to
/// regate_status.
inline double report_returned_metrics(const CalibState& st, const CellTable& ct,
                                      const double* w, CalibResult& base) {
    std::vector<double> X_ret(ct.M_cell, 0.0);
    for (int i = 0; i < st.n; i++) X_ret[ct.cell_of[i]] += w[i];
    double W_ret = 0.0;
    for (int c = 0; c < ct.M_cell; c++) W_ret += X_ret[c];
    if (!std::isfinite(W_ret)) {
        const double nan = std::numeric_limits<double>::quiet_NaN();
        base.max_error = base.mean_error = base.kl = base.marginal_kl = base.chi2 = base.grake_norm = nan;
        return nan;
    }
    if (W_ret > 0.0) {
        const int max_nj = st.K ? *std::max_element(st.cat_counts, st.cat_counts + st.K) : 0;
        std::vector<double> bucket(max_nj);
        const CellMetrics m = compute_cell_metrics(st, ct, X_ret, W_ret, bucket);
        base.max_error  = m.errRp;
        base.mean_error = m.mean_err;
        base.kl         = m.kl;
        base.marginal_kl = m.marginal_kl;
        base.chi2       = m.chi2;
        base.grake_norm = m.grake_norm;
        // l1_weight is a weight-vector change, not a function of the returned weights
        // (m.l1 is never set): the gate reads the change the solver measured.
        return st.convergence_cfg.metric == CalibMetric::L1_WEIGHT
                   ? base.l1_weight_change
                   : select_metric(st.convergence_cfg.metric, m);
    }
    double max_t = 0.0;
    for (int k = 0; k < st.K; k++)
        for (int j = 0; j < st.cat_counts[k]; j++)
            max_t = std::max(max_t, st.targets[k][j]);
    base.max_error = max_t;
    return max_t;
}

/// GH1-F14: status of a run that ends after `steps` steps with its tolerance missed: 4 when
/// it took every step max_iterations allows, else 5.
inline int unmet_status(int steps, const CalibState& st) noexcept {
    return steps >= st.inner_max_iter ? RK_ERR_BUDGET : RK_ERR_STALL;
}

/// kxna.20 (CR-C7c), GH #1 S2c: demote a converged result whose RETURNED weights miss
/// the tolerance (owner decision 2026-12-21: status 0 only when the run's selected
/// metric, computed on the returned weights, meets its tolerance). RK_OK ->
/// `demoted`, unmet_status() for a solver exit (best-effort valid weights; NOT hard INFEAS
/// — matches jy0m.1/.2 + harvest.R STALL vocabulary; ORIS classifies its own status in
/// oris_finalize). Works in either bounds_mode: the unit water-fill can leave a fully-pinned cell off-target, the
/// cell-mode pre-bounds scale can push a cell mean past the cap, and a relative
/// stopping rule can fire while the margins still miss the tolerance.
///
/// `returned_metric` MUST be measured on the RETURNED weights, in the units of `tol`.
/// A NaN or Inf metric does not meet any tolerance, so it demotes like every other miss;
/// check_returned_weights then sets status 1 when the weights themselves are not finite.
/// Never clobbers an already-non-OK status (e.g. an INFEAS promotion wins).
inline void regate_status(CalibResult& base, double returned_metric, double tol,
                          int demoted = RK_ERR_STALL) noexcept {
    if (base.status == RK_OK && !(returned_metric < tol)) {
        base.status           = demoted;
        base.convergence_iter = -1;  // no valid convergence — matches other non-OK exits
    }
}

/// regate_status on the run's own stop predicate: tolerance =
/// convergence_abs_tol(st.convergence_cfg, st.tol_abs), `selected_returned_metric` =
/// the return value of report_returned_metrics, `steps` = the steps the run took.
inline void regate_on_selected_metric(CalibResult& base, const CalibState& st,
                                      double selected_returned_metric, int steps) noexcept {
    regate_status(base, selected_returned_metric,
                  convergence_abs_tol(st.convergence_cfg, st.tol_abs), unmet_status(steps, st));
}

/// Builds prefix-sum cat_offset[k] and returns n_cats_total.
/// cat_offset[k] = sum of cat_counts[0..k-1].
inline int build_cat_offset(int K, const int* cat_counts,
                             std::vector<int>& cat_offset) noexcept
{
    cat_offset.resize(K);
    int nct = 0;
    for (int k = 0; k < K; k++) { cat_offset[k] = nct; nct += cat_counts[k]; }
    return nct;
}

/// Returns max(cat_counts[0..K-1]), or 0 when K==0.
inline int max_cats_count(int K, const int* cat_counts) noexcept {
    if (K == 0) return 0;
    return *std::max_element(cat_counts, cat_counts + K);
}

// GH1-F34: true only when no cell masses u with L <= u <= U and total n meet every margin target
// T = targets * n. For any finite r and nu, with g_c = sum_k r[k, g_ck] (a missing value adds no
// term), such a u has
//   r'T = sum_c g_c u_c <= nu n + sum_c max((g_c - nu) L_c, (g_c - nu) U_c),
// so a larger r'T is a proof (Farkas). nu is the g of the cell where a fill from L toward U in
// descending g reaches n: it makes the right side smallest.
// Rounding, with u = eps / 2 and G_c = sum_k |r[k, g_ck]|: r'T has nct products and sums of terms
// whose T carries one rounding and up to nct more from targets that sum to 1 only after rounding:
// (2 nct + 1) u sum |r| T. The K-term sum g_c and the subtraction of nu err by K u (G_c + |nu|);
// the maximum changes by at most U_c times that (0 <= L <= U). The product, the rounding of U_c
// and the M-term sum add (M + 2) u (G_c + |nu|) U_c; nu n and that sum add (M + 3) u |nu| n.
// The factor (M + nct + K + 4) eps is at least the total in every term, and the factor 2 in
// eps = 2 u covers the second-order terms and the rounding of the bound itself. U = Inf or an
// overflow makes the bound Inf or NaN: no proof.
inline bool proven_out_of_reach(const CalibState& st, const CellTable& ct,
                                const std::vector<int>& cat_offset, const std::vector<double>& r,
                                const std::vector<double>& L, const std::vector<double>& U) {
    const int M = ct.M_cell;
    const double n = static_cast<double>(st.n);
    std::vector<double> g(M, 0.0), G(M, 0.0), q(r);
    row_multipliers(st, ct, cat_offset.data(), q.data());
    double rT = 0.0, size = 0.0;
    for (int k = 0; k < st.K; k++) {
        const double *rk = q.data() + cat_offset[k], *r0 = r.data() + cat_offset[k];
        double R = 0.0;  // with missing rows: the bound of the terms of row_multipliers, and the right side is 0
        for (int j = 0; j < st.cat_counts[k]; j++) {
            if (ct.has_na[k]) { R += st.targets[k][j] * std::fabs(r0[j]); continue; }
            const double t = rk[j] * (st.targets[k][j] * n);
            rT += t;
            size += std::fabs(t);
        }
        for (int c = 0; c < M; c++) {
            const int j = ct.g_per_cell[k][c];
            if (j >= 0 && j < st.cat_counts[k]) { g[c] += rk[j]; G[c] += std::fabs(r0[j]) + R; }
        }
    }
    if (!std::isfinite(size)) return false;  // also keeps NaN out of the sort

    std::vector<int> order(M);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) { return g[a] > g[b]; });
    double room = n, nu = g[order.back()];
    for (int c = 0; c < M; c++) room -= L[c];
    for (int c : order) if ((room -= U[c] - L[c]) <= 0.0) { nu = g[c]; break; }

    double support = nu * n;
    size += std::fabs(support);
    for (int c = 0; c < M; c++) {
        const double f = g[c] - nu;
        support += f * (f > 0.0 ? U[c] : L[c]);
        size += (G[c] + std::fabs(nu)) * U[c];
    }
    return rT - support > (static_cast<double>(M) + r.size() + st.K + 4.0) *
                              std::numeric_limits<double>::epsilon() * size;
}

/// The slope of the margin KL in the mass of a cell, times n, at the category sums S of a point with
/// total n: s_c = the sum of dl over the categories of cell c (a missing row has none). dl[a] is
/// n times the slope of kl_bin(S_a, D, t_a) summed over the margin, D = margin_total. With p_j the
/// shares and s_j the slope of kl_bin in the share j, it is (n / D) (s_j - sum p_i s_i), and
/// sum p_i s_i = -kMetricEps sum_{t_i > 0} s_i, so no difference of close numbers occurs. A margin
/// without missing rows has the constant total n: dl = s_j. level = true gives the slope of
/// D(y) / D KL_k(y) in a margin with missing rows, which adds KL_k: that function is convex in y.
inline void margin_kl_slope(const CalibState& st, const CellTable& ct, const int* off, const double* S,
                            double n, bool level, double* dl, double* s) {
    std::fill(s, s + ct.M_cell, 0.0);
    for (int k = 0; k < st.K; k++) {
        const int nj = st.cat_counts[k];
        const double *Sk = S + off[k], *t = st.targets[k];
        double* d = dl + off[k];
        const double tot = margin_total(ct, k, Sk, nj, n);
        double add = 0.0;
        for (int j = 0; j < nj; j++) {
            d[j] = t[j] > 0.0 ? std::fma(-t[j], tot, Sk[j]) / n / (Sk[j] / n + kMetricEps * (tot / n)) : 1.0;
            add += (level ? kl_bin(Sk[j], tot, t[j]) : 0.0) + (t[j] > 0.0 ? kMetricEps * d[j] : 0.0);
        }
        if (ct.has_na[k]) for (int j = 0; j < nj; j++) d[j] = (d[j] + add) * (n / tot);
        const int* g = ct.g_per_cell[k].data();
        for (int c = 0; c < ct.M_cell; c++) s[c] += g[c] >= 0 ? d[g[c]] : 0.0;
    }
}

/// The tangent bound of a convex function of the cell masses with slope s / n at X: no masses in the
/// box [L, U] with the total of X have a value more than this below the present one. Every multiplier
/// gives a valid bound, and every term is >= 0. The lower of two is used: the mean of s over the free
/// mass F, and the smallest s of a cell that can move.
inline double tangent_gap(int M, const double* s, const double* X, const double* F, const double* L,
                          const double* U, double n) noexcept {
    double W = 0.0, mean = 0.0, lo = DBL_MAX, gap1 = 0.0, gap2 = 0.0;
    for (int c = 0; c < M; c++) {
        W += F[c];
        mean += F[c] * s[c];
        if (U[c] > L[c]) lo = std::min(lo, s[c]);
    }
    if (W > 0.0) mean /= W;
    for (int c = 0; c < M; c++) {
        gap1 += (s[c] - mean) * (X[c] - (s[c] > mean ? L[c] : U[c]));
        gap2 += (s[c] - lo) * (X[c] - L[c]);
    }
    return std::min(gap1, gap2) / n;
}

/// Populate standard convergence metadata on a result struct.
/// ResT must have: .base.status (int), .base.convergence_metric (int),
///                 .base.convergence_rule (int), .base.convergence_tol (double),
///                 .base.convergence_iter (int).
template <typename ResT>
inline void mark_converged(ResT& res, const CalibConvergenceCfg& cfg, int iter,
                           double tol_abs_fallback) noexcept {
    res.base.status             = RK_OK;
    res.base.convergence_metric = static_cast<int>(cfg.metric);
    res.base.convergence_rule   = static_cast<int>(cfg.rule);
    // CR-C10b (kxna.22): when NEITHER cfg tol is set, check_convergence halts on the
    // st.tol_abs fallback (`curr < tol_abs_fallback`), so report that same value here
    // instead of a misleading pct_tol=0.0. Other cases unchanged (abs-only -> abs;
    // any pct set -> pct), preserving existing reporting.
    res.base.convergence_tol    = (cfg.absolute_tol > 0.0 && cfg.pct_tol == 0.0) ? cfg.absolute_tol
                                : (cfg.pct_tol > 0.0)                            ? cfg.pct_tol
                                : tol_abs_fallback;
    res.base.convergence_iter   = iter;
}

// Full cell-table setup: build_cell_table + X_init + bounds + cat_offset + validate.
// ResT must have: res.base.status (int) and res.message (char[]).
// Returns RK_OK on success, otherwise sets res.base.status + res.message and returns error code.
template <typename ResT>
inline int solver_setup_ct(
    CalibState&              st,
    CellTable&               ct,
    std::vector<double>&     X_init,
    double&                  hi_eff,
    std::vector<double>&     L_cell,
    std::vector<double>&     U_cell,
    std::vector<int>&        cat_offset,
    int&                     n_cats_total,
    ResT&                    res) noexcept
{
    static_assert(
        std::is_class<typename std::remove_reference<decltype(
            std::declval<ResT>().base)>::type>::value,
        "solver_setup_ct<ResT>: ResT must have a .base member (CalibResultBase). "
        "Valid types: RakingResult, ORISResult, ChebyshevResult, etc."
    );
    if (build_cell_table(st.n, st.K, st.group_ids, st.cat_counts, st.weights, ct) != 0) {
        res.base.status = RK_ERR_BADARG;
        std::strncpy(res.message, "build_cell_table failed", sizeof(res.message) - 1);
        res.message[sizeof(res.message) - 1] = '\0';
        return RK_ERR_BADARG;
    }
    X_init.assign(ct.M_cell, 0.0);
    for (int i = 0; i < st.n; i++) X_init[ct.cell_of[i]] += st.weights[i];
    hi_eff = lbw::resolve_hi(st);
    lbw::compute_cell_bounds(ct, st.min_weight, hi_eff, st.bounds_mode, L_cell, U_cell);
    n_cats_total = lbw::build_cat_offset(st.K, st.cat_counts, cat_offset);
    rk_result_t tmp = {};
    if (calib_validate_preentry(ct, st, &tmp, X_init.data(), n_cats_total) != RK_OK) {
        res.base.status = tmp.status;
        std::strncpy(res.message, tmp.message, sizeof(res.message) - 1);
        res.message[sizeof(res.message) - 1] = '\0';
        return tmp.status;
    }
    return RK_OK;
}

// Partial cell-table setup for raking: build_cell_table + X_init + bounds +
// capacity/negativity pre-entry validation. No cat_offset. ResT needs
// res.base.status and res.message (char[]).
// Returns RK_OK on success, otherwise sets res.base.status + res.message and returns error code.
template <typename ResT>
inline int solver_setup_ct_base(
    CalibState&              st,
    CellTable&               ct,
    std::vector<double>&     X_init,
    double&                  hi_eff,
    std::vector<double>&     L_cell,
    std::vector<double>&     U_cell,
    ResT&                    res) noexcept
{
    if (build_cell_table(st.n, st.K, st.group_ids, st.cat_counts, st.weights, ct) != 0) {
        res.base.status = RK_ERR_BADARG;
        return RK_ERR_BADARG;
    }
    X_init.assign(ct.M_cell, 0.0);
    for (int i = 0; i < st.n; i++) X_init[ct.cell_of[i]] += st.weights[i];
    hi_eff = lbw::resolve_hi(st);
    lbw::compute_cell_bounds(ct, st.min_weight, hi_eff, st.bounds_mode, L_cell, U_cell);
    // CR-D4 (j7x8.4): run the same capacity/negativity feasibility check the 6
    // full-setup solvers run, so raking rejects negative-weight / structurally-
    // infeasible input up front (RK_ERR_BADARG/INFEAS) instead of letting a negative
    // mass reach log() and burning the full NOCONV budget. n_cats_total=0 skips the
    // cat-count-limit gate — raking IS the high-cardinality fallback, so it does not
    // apply.
    rk_result_t tmp = {};
    int vrc = calib_validate_preentry(ct, st, &tmp, X_init.data(), /*n_cats_total=*/0);
    if (vrc != RK_OK) {
        res.base.status = tmp.status;
        std::snprintf(res.message, sizeof(res.message), "%s", tmp.message);
        return vrc;
    }
    return RK_OK;
}

/// Weight-space KL: Σ_c X[c]*log(X[c]/X_init[c]) / n.
/// ratio_buf and weight_buf are caller-owned scratch of size >= M_cell.
/// A zero mass contributes 0. A non-finite mass gives NaN, never a masked 0.
inline double compute_weight_kl(
    const std::vector<double>& X,
    const std::vector<double>& X_init,
    int M_cell, int n,
    double* ratio_buf,
    double* weight_buf) noexcept
{
    const double inv_n = 1.0 / static_cast<double>(n);
    int valid = 0;
    double tail = 0.0;
    for (int c = 0; c < M_cell; c++) {
        if (!std::isfinite(X[c]) || !std::isfinite(X_init[c]))
            return std::numeric_limits<double>::quiet_NaN();
        if (X_init[c] > 0.0 && X[c] > 0.0) {
            const double r = X[c] / X_init[c];
            if (std::isnormal(r)) {
                ratio_buf[valid]  = r;
                weight_buf[valid] = X[c];
                valid++;
            } else {  // |log r| > 708: the difference of the logs does not cancel
                tail += X[c] * (std::log(X[c]) - std::log(X_init[c])) * inv_n;
            }
        }
    }
    lbw::bulk_log(ratio_buf, ratio_buf, valid);
    double wkl = 0.0;
    for (int i = 0; i < valid; i++) wkl += weight_buf[i] * ratio_buf[i] * inv_n;
    return wkl + tail;
}

/// GH1-F23: the ONE best rule and exit of the solvers. A candidate is
/// a vector of cell masses X. It is scored by the run's selected metric on the cell sums of the
/// weights the exit returns for it: one bound_cell_mass on the exit box (max_weight, never a
/// homotopy level's wider box), as in finalize_weights_buf. The winner is the candidate with the
/// lowest finite score (wins() has the tie rule); X is kept, not its scaled copy.
/// The start is step 0, a candidate at every budget. For l1_weight the score is the change
/// sum |X - X_prev| / n of one sweep, and the start scores +Inf (it has no sweep).
/// The steps a solver offers must not depend on max_iterations: then a larger budget only adds
/// candidates and never returns a worse value, up to the rounding bound of a tie.
/// D (design cell masses) and ct must outlive the object. The loop control of a solver keeps
/// its own values; only its best rule and exit live here.
struct BestExit {
    const CellTable& ct;
    const std::vector<double>& D;
    const CalibMetric metric;
    const bool l1, extra;
    std::vector<double> L, U;    // the exit box
    std::vector<double> X_prev;  // l1_weight only: X one sweep before the next kept candidate
    std::vector<double> bucket;  // scratch of compute_cell_metrics
    CellMetrics cm;              // of the last score; zeros when its total W is not above 0
    double W = 0.0;              // total of the last score
    BestIterTracker best;
    double v_min = std::numeric_limits<double>::infinity(), v_win = v_min, kl_win = v_min;

    BestExit(const CalibState& st, const CellTable& ct_, const std::vector<double>& D_,
             const std::vector<double>* start = nullptr)
        : ct(ct_), D(D_), metric(st.convergence_cfg.metric), l1(metric == CalibMetric::L1_WEIGHT),
          extra(metric == CalibMetric::CHI2 || metric == CalibMetric::GRAKE_NORM),
          st_(st), Y_(ct_.M_cell), idx_(ct_.M_cell) {
        compute_cell_bounds(ct, st.min_weight, resolve_hi(st), st.bounds_mode, L, U);
        const std::vector<double>& X = start ? *start : D;
        score(X);
        best.best_iter    = 0;
        best.best_weights = X;
        const double v = select_metric(metric, cm);
        if (!l1 && W > 0.0 && std::isfinite(v) && wins(v)) best.best_metric = v;
        if (l1) X_prev = D;
    }

    /// Scores X into cm and W. False: the total of X is degenerate, so it stays unscaled.
    bool score(const std::vector<double>& X) {
        const int M = ct.M_cell;
        const bool scaled = bound_cell_mass(X.data(), D.data(), M, st_.n, L.data(), U.data(),
                                            idx_, g_, Y_.data());
        const double* y = Y_.data();
        double s = 0.0;
#pragma omp simd reduction(+:s)
        for (int c = 0; c < M; c++) s += y[c];
        W = s;
        cm = (W <= 0.0) ? CellMetrics{} : compute_cell_metrics(st_, ct, Y_, W, bucket, extra);
        return scaled;
    }

    /// max_err and mean_err often repeat over many steps. Values closer than the rounding error of
    /// a share are a tie, and the margin KL decides, never the last bit. The winner stays within one
    /// tie of the lowest value seen, and a value that meets the tolerance beats one that does not.
    bool wins(double v) noexcept {
        const double tol = convergence_abs_tol(st_.convergence_cfg, st_.tol_abs);
        const bool share = metric == CalibMetric::MAX_ERR || metric == CalibMetric::MEAN_ERR;
        const double lim = std::min(v_min, v) + (share ? 8.0 * (st_.n + 4.0) * 0x1p-53 : 0.0);
        const bool win = (v < tol) != (v_win < tol) ? v < tol
                       : v <= lim && (v_win > lim || (share && cm.marginal_kl < kl_win));
        v_min = std::min(v_min, v);
        if (win) { v_win = v; kl_win = cm.marginal_kl; }
        return win;
    }

    /// Keeps the X that score() just scored when it wins.
    void keep(const std::vector<double>& X, int step) {
        double v = 0.0;
        if (l1) {
            for (int c = 0; c < ct.M_cell; c++) v += std::fabs(X[c] - X_prev[c]);
            v /= static_cast<double>(st_.n);
            X_prev = X;
        } else {
            v = select_metric(metric, cm);
        }
        if (!(W > 0.0 && std::isfinite(v) && wins(v))) return;
        best.best_metric = best.best_objective = v;  // no second comparison: a tie can win with a larger v
        best.best_iter    = step;
        best.best_weights = X;
    }

    void offer(const std::vector<double>& X, int step) { score(X); keep(X, step); }

    /// The cell masses of the last score: total n, inside the box.
    const std::vector<double>& exit_cells() const noexcept { return Y_; }

private:
    const CalibState& st_;
    std::vector<double> Y_;
    std::vector<int> idx_;
    double g_ = 1.0;  // multiplier of the last score, the start of the next (kl_box_project_all)
};

/// GH1-F23: writes the winner of `be` to st.weights (design weights on entry) and to
/// base.best_weights, and reports the run from it. Sanctioned order: scale to n, bounds, one
/// expansion (finalize_weights_buf); nothing rescales after it, and nothing clamps rows in cell
/// mode (that distorts the margins). Returns the run's selected metric on the returned weights
/// (report_returned_metrics), the value for regate_on_selected_metric.
inline double return_best(CalibState& st, const BestExit& be, CalibResult& base,
                          int& n_bounds_violated, int& n_bounds_clamped) {
    const std::vector<double>& X = be.best.best_weights;
    base.best_error         = be.best.best_metric;
    base.best_iter          = be.best.best_iter;
    base.convergence_metric = static_cast<int>(be.metric);  // best_error is on this scale
    if (be.l1) base.l1_weight_change = be.best.best_metric;
    std::vector<double> ratio(be.ct.M_cell), mass(be.ct.M_cell);
    base.convergence_solver_objective =
        compute_weight_kl(X, be.D, be.ct.M_cell, st.n, ratio.data(), mass.data());
    finalize_weights_buf(X.data(), be.D.data(), st.weights, st.weights, st, be.ct,
                         n_bounds_violated, n_bounds_clamped);
    base.best_weights.assign(st.weights, st.weights + st.n);
    return report_returned_metrics(st, be.ct, st.weights, base);
}

// ── Shared solver dispatch (SC1, leafblower-rywn) ──────────────────────────
//
// Neutral, internal, ABI-unconstrained result type shared by both FFI
// callers' solver dispatch. A strict superset of rk_result_t's field set
// (see plan 02-01 Task 1's inventory, bd comment on leafblower-rywn):
// c_api.cpp narrows it into rk_result_t (frozen 536B ABI); r_bridge.cpp
// marshals it in full into the SEXP result list (unchanged 49-element
// surface). Every member default-initializes to the same value the
// corresponding res_* local in r_bridge.cpp::C_rk_calibrate used before
// this migration.
struct DispatchResult {
    int             status                       = RK_ERR_NOCONV;
    int             iterations                   = 0;
    double          max_error                    = 1.0;
    rk_algorithm_t  alg_used                     = RK_ALG_ORIS;
    double          mean_error                   = 0.0;
    double          kl                           = 0.0;
    /* SUPERSET-ONLY: the sum of the KL over the margins (result$margin_kl in R). */
    double          marginal_kl                  = 0.0;
    double          chi2                         = 0.0;
    double          l1_weight_change             = 0.0;
    double          grake_norm                   = 0.0;
    int             convergence_metric           = 0;
    int             convergence_rule             = 1;
    double          convergence_tol              = 0.001;
    int             convergence_iter             = -1;
    double          convergence_solver_objective = 0.0;
    int             convergence_minimized_metric = 0;
    double          best_error                   = std::numeric_limits<double>::infinity();
    int             best_iter                    = 0;
    double          metric_first_check           = std::numeric_limits<double>::infinity();
    double          metric_prev_check            = std::numeric_limits<double>::infinity();
    int             prev_check_iter              = -1;
    int             n_bounds_violated            = 0;
    int             n_bounds_clamped             = 0;
    char            solver_message[256]          = {};
    /* SUPERSET-ONLY: status 1, 4 or 6 before the returned-total check (auto_retry_newton_kl). */
    bool            auto_retry                   = false;
    /* SUPERSET-ONLY (no rk_result_t field, Task 1 inventory): newton_kl diagnostics. */
    double          lm_mu_final                  = 0.0;
    /* SUPERSET-ONLY: raking SRAA scheduler-demotion flag (ORIS has no SRAA path). */
    bool            sraa_demoted                 = false;
    /* ORIS/ORIS_SOFT-only diagnostics (plan 02-05). rk_result_t (leafblower.h)
     * already carries every one of these — pack_oris_result_c wrote them
     * directly from ORISResult before this migration. pack_dispatch_result_c
     * (c_api.cpp, shared by every OTHER migrated solver) deliberately does
     * NOT copy them, so a non-oris solver correctly leaves rk_result_init's
     * memset/1.0 defaults untouched; c_api.cpp's oris/oris_soft branches call
     * a dedicated pack_dispatch_oris_extras_c after pack_dispatch_result_c.
     * Defaults mirror r_bridge.cpp's res_* locals / ORISResult's own defaults. */
    int             n_xcur_writes_per_iter_last  = 0;
    double          min_alpha_seen               = 1.0;
    double          final_alpha                  = 1.0;
    int             homotopy_levels_used         = 0;
    double          homotopy_final_factor        = 1.0;
    int             greedy_sweeps_taken          = 0;
    double          eta_final                    = 0.0;
    double          sor_min_omega                = 1.0;
    int             sor_n_damped                 = 0;
    double          sor_omega_mean               = 1.0;
    int             sor_any_latched              = 0;
    int             sor_n_pinned_fb              = 0;
    int             sor_n_warmup_fb              = 0;
    int             sor_n_conv_fb                = 0;
    int             sor_n_resid_grew             = 0;
    int             sor_n_monotone_cd            = 0;
    /* ALM diagnostics (oris_soft only; zero elsewhere). */
    double          alm_capacity_mu_final        = 0.0;
    int             alm_n_growth_events          = 0;
    double          alm_max_dual_norm            = 0.0;
    double          alm_sum_drift                = 0.0;
    /* SUPERSET-ONLY: obs-level snapshot, distinct from rk_calibrate's in-place
     * `weights` output param. Heap-backed — callers holding a function-scope
     * DispatchResult across an Rf_error() call site must swap-release this
     * member alongside their other RAII locals (RESEARCH.md Pitfall 4). */
    std::vector<double> best_weights;
};

/// Prefixes of the messages that name their cause: chebyshev's and logit's numerical failure,
/// the validator's, and ORIS's log overflow. The R bridge surfaces a status-0
/// or status-1 message that starts with one of them, and harvest() (R and Python) turns a
/// status-1 one into the warning.
inline constexpr char kIpmFailTag[]          = "chebyshev: numerical failure";
inline constexpr char kLogitFailTag[]        = "logit: numerical failure";
inline constexpr char kNonFiniteWeightsTag[] = "non-finite weights:";
inline constexpr char kLogOverflowTag[]      = "log-factor overflow:";
inline bool names_noconv_cause(const char* msg) noexcept {
    return std::strncmp(msg, kIpmFailTag, sizeof(kIpmFailTag) - 1) == 0 ||
           std::strncmp(msg, kLogitFailTag, sizeof(kLogitFailTag) - 1) == 0 ||
           std::strncmp(msg, kNonFiniteWeightsTag, sizeof(kNonFiniteWeightsTag) - 1) == 0 ||
           std::strncmp(msg, kLogOverflowTag, sizeof(kLogOverflowTag) - 1) == 0;
}

struct BufScan { int nonfinite = 0; bool all_zero = true; double total = 0.0; };

inline BufScan scan_weights(const double* w, int n) noexcept {
    BufScan b;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(w[i])) ++b.nonfinite;
        if (w[i] != 0.0) b.all_zero = false;  // NaN != 0: a NaN buffer is not the sentinel
        b.total += w[i];
    }
    return b;
}

/// GH1-F6: the ONE check of the weights a run returns (owner decision 2026-12-21: non-finite
/// weights give status 1 and a message that names them). Every method returns st.weights. A
/// best_weights snapshot is published too, so it is scanned as well.
/// An all-zero snapshot is the "no best" sentinel. INFEAS and BADARG return no weights.
/// GH1-F20: a total that is not n (total_off_n; finite entries can still overflow it) gives
/// status 2 and a message with the total.
inline void check_returned_weights(const CalibState& st, DispatchResult& out) {
    if (out.status == RK_ERR_INFEAS || out.status == RK_ERR_BADARG) return;
    const bool have_snap = static_cast<int>(out.best_weights.size()) == st.n;
    const BufScan ret = scan_weights(st.weights, st.n);
    BufScan snap;
    if (have_snap) snap = scan_weights(out.best_weights.data(), st.n);
    const bool finite = ret.nonfinite == 0 && snap.nonfinite == 0;
    if (!finite) out.status = RK_ERR_NOCONV;
    out.auto_retry = out.status == RK_ERR_NOCONV || out.status == RK_ERR_BUDGET ||
                     out.status == RK_ERR_BEST_REACHED;
    if (finite) {
        const bool ret_off = total_off_n(ret.total, st.n);
        if (!ret_off && (snap.all_zero || !total_off_n(snap.total, st.n))) return;
        out.status = RK_ERR_INFEAS;
        out.convergence_iter = -1;
        std::snprintf(out.solver_message, sizeof(out.solver_message),
            "the %s weights sum to %.17g, not n = %d", ret_off ? "returned" : "best-iterate",
            ret_off ? ret.total : snap.total, st.n);
        return;
    }
    out.convergence_iter = -1;
    if (have_snap)
        std::snprintf(out.solver_message, sizeof(out.solver_message),
            "%s %d of %d returned weights and %d of %d best_weights are NaN or Inf; "
            "they are not valid calibration weights",
            kNonFiniteWeightsTag, ret.nonfinite, st.n, snap.nonfinite, st.n);
    else
        std::snprintf(out.solver_message, sizeof(out.solver_message),
            "%s %d of %d returned weights are NaN or Inf; they are not valid calibration weights",
            kNonFiniteWeightsTag, ret.nonfinite, st.n);
}

// Shared solver-selection + result-extraction table. Both c_api.cpp's
// rk_calibrate() and r_bridge.cpp's C_rk_calibrate() dispatch through this
// single function instead of maintaining two independent
// {enum/string -> solver -> result} chains (SC1, leafblower-rywn). Covers
// RK_ALG_SINKHORN (plan 02-01, the tracer slice), RK_ALG_GREG,
// RK_ALG_GREENKHORN, RK_ALG_LOGIT (plan 02-03), RK_ALG_CHEBYSHEV,
// RK_ALG_RAKING (plan 02-04), RK_ALG_ORIS, RK_ALG_ORIS_SOFT (plan 02-05), and
// RK_ALG_NEWTON_KL (plan 02-06) — every named method is now migrated; only
// RK_ALG_AUTO's routing logic (plan 07) still bypasses this table. Every
// other enum value leaves `out` untouched and returns without acting, so
// not-yet-migrated callers keep running their existing branch unchanged.
// Solver-by-solver migration (D-01, 02-CONTEXT.md) adds one case arm per plan.
inline void dispatch_solver(rk_algorithm_t alg, CalibState& st, DispatchResult& out) {
    normalize_to_sum_n(st.weights, st.n);   // GH1-F16: the solve is scale-free in d
    switch (alg) {
        case RK_ALG_SINKHORN: {
            auto res = lbw::sinkhorn_solve(st);
            out.status                       = res.base.status;
            out.iterations                   = res.base.iterations;
            out.max_error                    = res.base.max_error;
            out.mean_error                   = res.base.mean_error;
            out.kl                           = res.base.kl;
            out.marginal_kl                  = res.base.marginal_kl;
            out.chi2                         = res.base.chi2;
            out.l1_weight_change             = res.base.l1_weight_change;
            out.grake_norm                   = res.base.grake_norm;
            out.convergence_metric           = res.base.convergence_metric;
            out.convergence_rule             = res.base.convergence_rule;
            out.convergence_tol              = res.base.convergence_tol;
            out.convergence_iter             = res.base.convergence_iter;
            out.convergence_solver_objective = res.base.convergence_solver_objective;
            out.convergence_minimized_metric = res.base.convergence_minimized_metric;
            out.best_error                   = res.base.best_error;
            out.best_iter                    = res.base.best_iter;
            out.metric_first_check           = res.base.metric_first_check;
            out.metric_prev_check            = res.base.metric_prev_check;
            out.prev_check_iter              = res.base.prev_check_iter;
            out.n_bounds_violated            = res.n_bounds_violated;
            out.n_bounds_clamped             = res.n_bounds_clamped;
            std::snprintf(out.solver_message, sizeof(out.solver_message), "%s", res.message);
            out.alg_used                     = RK_ALG_SINKHORN;
            out.best_weights                 = std::move(res.base.best_weights);
            break;
        }
        case RK_ALG_GREG: {
            auto res = lbw::greg_solve(st);
            out.status                       = res.base.status;
            out.iterations                   = res.base.iterations;
            out.max_error                    = res.base.max_error;
            out.mean_error                   = res.base.mean_error;
            out.kl                           = res.base.kl;
            out.marginal_kl                  = res.base.marginal_kl;
            out.chi2                         = res.base.chi2;
            out.l1_weight_change             = res.base.l1_weight_change;
            out.grake_norm                   = res.base.grake_norm;
            out.convergence_metric           = res.base.convergence_metric;
            out.convergence_rule             = res.base.convergence_rule;
            out.convergence_tol              = res.base.convergence_tol;
            out.convergence_iter             = res.base.convergence_iter;
            out.convergence_solver_objective = res.base.convergence_solver_objective;
            out.convergence_minimized_metric = res.base.convergence_minimized_metric;
            out.best_error                   = res.base.best_error;
            out.best_iter                    = res.base.best_iter;
            out.metric_first_check           = res.base.metric_first_check;
            out.metric_prev_check            = res.base.metric_prev_check;
            out.prev_check_iter              = res.base.prev_check_iter;
            out.n_bounds_violated            = res.n_bounds_violated;
            out.n_bounds_clamped             = res.n_bounds_clamped;
            std::snprintf(out.solver_message, sizeof(out.solver_message), "%s", res.message);
            out.alg_used                     = RK_ALG_GREG;
            out.best_weights                 = std::move(res.base.best_weights);
            break;
        }
        case RK_ALG_GREENKHORN: {
            auto res = lbw::greenkhorn_solve(st);
            out.status                       = res.base.status;
            out.iterations                   = res.base.iterations;
            out.max_error                    = res.base.max_error;
            out.mean_error                   = res.base.mean_error;
            out.kl                           = res.base.kl;
            out.marginal_kl                  = res.base.marginal_kl;
            out.chi2                         = res.base.chi2;
            out.l1_weight_change             = res.base.l1_weight_change;
            out.grake_norm                   = res.base.grake_norm;
            out.convergence_metric           = res.base.convergence_metric;
            out.convergence_rule             = res.base.convergence_rule;
            out.convergence_tol              = res.base.convergence_tol;
            out.convergence_iter             = res.base.convergence_iter;
            out.convergence_solver_objective = res.base.convergence_solver_objective;
            out.convergence_minimized_metric = res.base.convergence_minimized_metric;
            out.best_error                   = res.base.best_error;
            out.best_iter                    = res.base.best_iter;
            out.metric_first_check           = res.base.metric_first_check;
            out.metric_prev_check            = res.base.metric_prev_check;
            out.prev_check_iter              = res.base.prev_check_iter;
            out.n_bounds_violated            = res.n_bounds_violated;
            out.n_bounds_clamped             = res.n_bounds_clamped;
            std::snprintf(out.solver_message, sizeof(out.solver_message), "%s", res.message);
            out.alg_used                     = RK_ALG_GREENKHORN;
            out.best_weights                 = std::move(res.base.best_weights);
            break;
        }
        case RK_ALG_LOGIT: {
            auto res = lbw::logit_calibrate(st);
            out.status                       = res.base.status;
            out.iterations                   = res.base.iterations;
            out.max_error                    = res.base.max_error;
            out.mean_error                   = res.base.mean_error;
            out.kl                           = res.base.kl;
            out.marginal_kl                  = res.base.marginal_kl;
            out.chi2                         = res.base.chi2;
            out.l1_weight_change             = res.base.l1_weight_change;
            out.grake_norm                   = res.base.grake_norm;
            out.convergence_metric           = res.base.convergence_metric;
            out.convergence_rule             = res.base.convergence_rule;
            out.convergence_tol              = res.base.convergence_tol;
            out.convergence_iter             = res.base.convergence_iter;
            out.convergence_solver_objective = res.base.convergence_solver_objective;
            out.convergence_minimized_metric = res.base.convergence_minimized_metric;
            out.best_error                   = res.base.best_error;
            out.best_iter                    = res.base.best_iter;
            out.metric_first_check           = res.base.metric_first_check;
            out.metric_prev_check            = res.base.metric_prev_check;
            out.prev_check_iter              = res.base.prev_check_iter;
            out.n_bounds_violated            = res.n_bounds_violated;
            out.n_bounds_clamped             = res.n_bounds_clamped;
            std::snprintf(out.solver_message, sizeof(out.solver_message), "%s", res.message);
            out.alg_used                     = RK_ALG_LOGIT;
            out.best_weights                 = std::move(res.base.best_weights);
            break;
        }
        case RK_ALG_CHEBYSHEV: {
            // Oris warm-start, moved here from both bridges (previously
            // hand-duplicated in r_bridge.cpp and c_api.cpp — xc1s.15/kxna.23)
            // so it runs exactly once per solve. Cold code (once-per-solve,
            // not per-iteration), so living in this header costs nothing.
            // GH1-F14: the sweeps count toward max_iterations. GH1-F23: their number does not grow
            // with max_iterations, so a larger budget only adds candidates. A budget of
            // kDefaultMaxIter / 10 or less ends inside the warm start.
            std::vector<double> w_warm_obs;
            int warm_sweeps = 0, warm_best_iter = 0;
            {
                // SAFETY: weights_copy protects st.weights from oris_solve
                // mutation. st_warm must NOT escape this block (dangling
                // pointer into weights_copy once it is destroyed).
                std::vector<double> weights_copy(st.weights, st.weights + st.n);
                lbw::CalibState st_warm = st;
                st_warm.weights = weights_copy.data();
                st_warm.inner_max_iter = std::min(kDefaultMaxIter / 10, st.inner_max_iter);
                auto oris_res = lbw::oris_solve(st_warm);
                warm_sweeps    = oris_res.base.iterations;
                warm_best_iter = oris_res.base.best_iter;
                if (!oris_res.base.best_weights.empty() &&
                    static_cast<int>(oris_res.base.best_weights.size()) == st.n &&
                    std::isfinite(oris_res.base.max_error)) {
                    w_warm_obs = std::move(oris_res.base.best_weights);
                }
            }
            auto res = lbw::chebyshev_ipm(st, w_warm_obs, warm_sweeps, warm_best_iter);
            out.status                       = res.base.status;
            out.iterations                   = res.base.iterations;
            out.max_error                    = res.base.max_error;
            out.mean_error                   = res.base.mean_error;
            out.kl                           = res.base.kl;
            out.marginal_kl                  = res.base.marginal_kl;
            out.chi2                         = res.base.chi2;
            out.l1_weight_change             = res.base.l1_weight_change;
            out.grake_norm                   = res.base.grake_norm;
            out.convergence_metric           = res.base.convergence_metric;
            out.convergence_rule             = res.base.convergence_rule;
            out.convergence_tol              = res.base.convergence_tol;
            out.convergence_iter             = res.base.convergence_iter;
            out.convergence_solver_objective = res.base.convergence_solver_objective;
            out.convergence_minimized_metric = res.base.convergence_minimized_metric;
            out.best_error                   = res.base.best_error;
            out.best_iter                    = res.base.best_iter;
            out.metric_first_check           = res.base.metric_first_check;
            out.metric_prev_check            = res.base.metric_prev_check;
            out.prev_check_iter              = res.base.prev_check_iter;
            out.n_bounds_violated            = res.n_bounds_violated;
            out.n_bounds_clamped             = res.n_bounds_clamped;
            std::snprintf(out.solver_message, sizeof(out.solver_message), "%s", res.message);
            out.alg_used                     = RK_ALG_CHEBYSHEV;
            // kxna.15/xl44: a solver_setup_ct failure leaves best_weights empty; fall back to
            // a zero-filled sentinel of length st.n — same fallback the R
            // bridge applied per-callsite before SC1.
            if (!res.base.best_weights.empty())
                out.best_weights = std::move(res.base.best_weights);
            else
                out.best_weights.assign(st.n, 0.0);
            break;
        }
        case RK_ALG_RAKING: {
            auto res = lbw::raking_solve(st);
            out.status                       = res.base.status;
            out.iterations                   = res.base.iterations;
            out.max_error                    = res.base.max_error;
            out.mean_error                   = res.base.mean_error;
            out.kl                           = res.base.kl;
            out.marginal_kl                  = res.base.marginal_kl;
            out.chi2                         = res.base.chi2;
            out.l1_weight_change             = res.base.l1_weight_change;
            out.grake_norm                   = res.base.grake_norm;
            out.convergence_metric           = res.base.convergence_metric;
            out.convergence_rule             = res.base.convergence_rule;
            out.convergence_tol              = res.base.convergence_tol;
            out.convergence_iter             = res.base.convergence_iter;
            out.convergence_solver_objective = res.base.convergence_solver_objective;
            out.convergence_minimized_metric = res.base.convergence_minimized_metric;
            out.best_error                   = res.base.best_error;
            out.best_iter                    = res.base.best_iter;
            out.metric_first_check           = res.base.metric_first_check;
            out.metric_prev_check            = res.base.metric_prev_check;
            out.prev_check_iter              = res.base.prev_check_iter;
            out.n_bounds_violated            = res.n_bounds_violated;
            out.n_bounds_clamped             = res.n_bounds_clamped;
            std::snprintf(out.solver_message, sizeof(out.solver_message), "%s", res.message);
            out.alg_used                     = RK_ALG_RAKING;
            // SUPERSET-ONLY: r_bridge's res_sraa_demoted local is R-only
            // (rk_result_t has no counterpart — see pack_dispatch_result_c).
            out.sraa_demoted                 = res.sraa_demoted;
            out.best_weights                 = std::move(res.base.best_weights);
            break;
        }
        case RK_ALG_ORIS: {
            // Plan 02-05 Task 1: absorbs what r_bridge.cpp's pack_oris_result
            // lambda + c_api.cpp's pack_oris_result_c did today (diffed
            // field-by-field; no divergence found — see 02-05-SUMMARY.md).
            // st.oris_auto_selected stays on the CALLER side (this arm takes
            // st as already-configured state; routing policy is not this
            // arm's job — keeps plan 07's AUTO consolidation a pure move).
            auto res = lbw::oris_solve(st);
            out.status                       = res.base.status;
            out.iterations                   = res.base.iterations;
            out.max_error                    = res.base.max_error;
            out.mean_error                   = res.base.mean_error;
            out.kl                           = res.base.kl;
            out.marginal_kl                  = res.base.marginal_kl;
            out.chi2                         = res.base.chi2;
            out.l1_weight_change             = res.base.l1_weight_change;
            out.grake_norm                   = res.base.grake_norm;
            out.convergence_metric           = res.base.convergence_metric;
            out.convergence_rule             = res.base.convergence_rule;
            out.convergence_tol              = res.base.convergence_tol;
            out.convergence_iter             = res.base.convergence_iter;
            out.convergence_solver_objective = res.base.convergence_solver_objective;
            out.convergence_minimized_metric = res.base.convergence_minimized_metric;
            out.best_error                   = res.base.best_error;
            out.best_iter                    = res.base.best_iter;
            out.metric_first_check           = res.base.metric_first_check;
            out.metric_prev_check            = res.base.metric_prev_check;
            out.prev_check_iter              = res.base.prev_check_iter;
            out.n_bounds_violated            = res.n_bounds_violated;
            out.n_bounds_clamped             = res.n_bounds_clamped;
            std::snprintf(out.solver_message, sizeof(out.solver_message), "%s", res.message);
            out.alg_used                     = RK_ALG_ORIS;
            out.n_xcur_writes_per_iter_last  = res.n_xcur_writes_per_iter_last;
            out.min_alpha_seen               = res.min_alpha_seen;
            out.final_alpha                  = res.final_alpha;
            out.homotopy_levels_used         = res.homotopy_levels_used;
            out.homotopy_final_factor        = res.homotopy_final_factor;
            out.greedy_sweeps_taken          = res.greedy_sweeps_taken;
            out.eta_final                    = res.eta_final;
            out.sor_min_omega                = res.sor_min_omega;
            out.sor_n_damped                 = res.sor_n_damped;
            out.sor_omega_mean               = res.sor_omega_mean;
            out.sor_any_latched              = res.sor_any_latched;
            out.sor_n_pinned_fb              = res.sor_n_pinned_fb;
            out.sor_n_warmup_fb              = res.sor_n_warmup_fb;
            out.sor_n_conv_fb                = res.sor_n_conv_fb;
            out.sor_n_resid_grew             = res.sor_n_resid_grew;
            out.sor_n_monotone_cd            = res.sor_n_monotone_cd;
            out.sraa_demoted                 = res.sraa_demoted;
            // ORIS never sets alm_* (ALM only runs under oris_soft's
            // use_admm_capacity); leave DispatchResult's 0.0/0 defaults.
            out.best_weights                 = std::move(res.base.best_weights);
            break;
        }
        case RK_ALG_ORIS_SOFT: {
            // Plan 02-05 Task 2: identical field set to RK_ALG_ORIS above
            // (oris_soft is oris_solve() run under ALM capacity penalty),
            // plus the four ALM diagnostics that only this path populates.
            // Plan 07 Task 3: st.use_admm_capacity moved here from both
            // bridges' call sites -- both set it to an unconditional `true`
            // for this arm with no caller context needed (unlike
            // oris_auto_selected below, which stays on the caller side: it
            // depends on whether THIS alg==RK_ALG_ORIS came from AUTO
            // routing or an explicit user request, information dispatch_solver's
            // (alg, st, out) signature has no way to see). capacity_penalty
            // auto-resolution stays on the caller side (it also feeds
            // non-oris_soft-adjacent state on some callers' paths).
            st.use_admm_capacity = true;
            auto res = lbw::oris_solve(st);
            out.status                       = res.base.status;
            out.iterations                   = res.base.iterations;
            out.max_error                    = res.base.max_error;
            out.mean_error                   = res.base.mean_error;
            out.kl                           = res.base.kl;
            out.marginal_kl                  = res.base.marginal_kl;
            out.chi2                         = res.base.chi2;
            out.l1_weight_change             = res.base.l1_weight_change;
            out.grake_norm                   = res.base.grake_norm;
            out.convergence_metric           = res.base.convergence_metric;
            out.convergence_rule             = res.base.convergence_rule;
            out.convergence_tol              = res.base.convergence_tol;
            out.convergence_iter             = res.base.convergence_iter;
            out.convergence_solver_objective = res.base.convergence_solver_objective;
            out.convergence_minimized_metric = res.base.convergence_minimized_metric;
            out.best_error                   = res.base.best_error;
            out.best_iter                    = res.base.best_iter;
            out.metric_first_check           = res.base.metric_first_check;
            out.metric_prev_check            = res.base.metric_prev_check;
            out.prev_check_iter              = res.base.prev_check_iter;
            out.n_bounds_violated            = res.n_bounds_violated;
            out.n_bounds_clamped             = res.n_bounds_clamped;
            std::snprintf(out.solver_message, sizeof(out.solver_message), "%s", res.message);
            out.alg_used                     = RK_ALG_ORIS_SOFT;
            out.n_xcur_writes_per_iter_last  = res.n_xcur_writes_per_iter_last;
            out.min_alpha_seen               = res.min_alpha_seen;
            out.final_alpha                  = res.final_alpha;
            out.homotopy_levels_used         = res.homotopy_levels_used;
            out.homotopy_final_factor        = res.homotopy_final_factor;
            out.greedy_sweeps_taken          = res.greedy_sweeps_taken;
            out.eta_final                    = res.eta_final;
            out.sor_min_omega                = res.sor_min_omega;
            out.sor_n_damped                 = res.sor_n_damped;
            out.sor_omega_mean               = res.sor_omega_mean;
            out.sor_any_latched              = res.sor_any_latched;
            out.sor_n_pinned_fb              = res.sor_n_pinned_fb;
            out.sor_n_warmup_fb              = res.sor_n_warmup_fb;
            out.sor_n_conv_fb                = res.sor_n_conv_fb;
            out.sor_n_resid_grew             = res.sor_n_resid_grew;
            out.sor_n_monotone_cd            = res.sor_n_monotone_cd;
            out.sraa_demoted                 = res.sraa_demoted;
            out.alm_capacity_mu_final        = res.alm_capacity_mu_final;
            out.alm_n_growth_events          = res.alm_n_growth_events;
            out.alm_max_dual_norm            = res.alm_max_dual_norm;
            out.alm_sum_drift                = res.alm_sum_drift;
            out.best_weights                 = std::move(res.base.best_weights);
            break;
        }
        case RK_ALG_NEWTON_KL: {
            auto res = lbw::newton_calibrate(st);
            out.status                       = res.base.status;
            out.iterations                   = res.base.iterations;
            out.max_error                    = res.base.max_error;
            out.mean_error                   = res.base.mean_error;
            out.kl                           = res.base.kl;
            out.marginal_kl                  = res.base.marginal_kl;
            out.chi2                         = res.base.chi2;
            out.l1_weight_change             = res.base.l1_weight_change;
            out.grake_norm                   = res.base.grake_norm;
            out.convergence_metric           = res.base.convergence_metric;
            out.convergence_rule             = res.base.convergence_rule;
            out.convergence_tol              = res.base.convergence_tol;
            out.convergence_iter             = res.base.convergence_iter;
            out.convergence_solver_objective = res.base.convergence_solver_objective;
            out.convergence_minimized_metric = res.base.convergence_minimized_metric;
            out.best_error                   = res.base.best_error;
            out.best_iter                    = res.base.best_iter;
            out.metric_first_check           = res.base.metric_first_check;
            out.metric_prev_check            = res.base.metric_prev_check;
            out.prev_check_iter              = res.base.prev_check_iter;
            out.n_bounds_violated            = res.n_bounds_violated;
            out.n_bounds_clamped             = res.n_bounds_clamped;
            std::snprintf(out.solver_message, sizeof(out.solver_message), "%s", res.message);
            out.alg_used                     = RK_ALG_NEWTON_KL;
            // SUPERSET-ONLY (no rk_result_t field): newton_kl's own diagnostics.
            out.lm_mu_final                  = res.lm_mu_final;
            out.best_weights                 = std::move(res.base.best_weights);
            // newton never sets ORIS-only diagnostics (n_xcur_writes_per_iter_last,
            // min_alpha_seen, ..., alm_sum_drift); DispatchResult's default-
            // constructed values for those members ARE the documented non-ORIS
            // defaults (1.0/0/1.0/... — see struct comment above), so this arm
            // leaves them untouched by design.
            break;
        }
        default:
            break;  // not yet migrated (D-01); caller's existing branch handles it
    }
    check_returned_weights(st, out);
}

// Lazily-cached lbw::estimate_M_cell (eb79.15). ANY caller that needs
// M_cell/n -- AUTO routing (route_auto below) or oris_soft's
// capacity_penalty auto-resolution (both bridges) -- goes through this, so
// the O(n*K) estimate runs at most once per rk_calibrate()/C_rk_calibrate()
// call regardless of how many of those callers a single call touches.
// m_cell_est_cache: in/out, -1 = uncomputed; whichever caller runs first
// computes and stores it, every later caller in the same call reuses it.
inline int resolve_m_cell_est(int n, int K,
                               const int32_t* const* group_ids,
                               const int* cat_counts,
                               int& m_cell_est_cache) {
    if (m_cell_est_cache < 0) {
        m_cell_est_cache = lbw::estimate_M_cell(n, K, group_ids, cat_counts);
    }
    return m_cell_est_cache;
}

// Result of the AUTO routing DECISION (never solves; see route_auto below).
struct AutoRouteResult {
    rk_algorithm_t algorithm       = RK_ALG_ORIS;
};

// AUTO routing (Epic-H WH-g): the single routing DECISION, shared by both
// c_api.cpp's rk_calibrate() and r_bridge.cpp's C_rk_calibrate() (SC1, plan
// 07 -- consolidates what was previously two independently-maintained
// inline copies, r_bridge.cpp:663-788 and c_api.cpp:292-397). This function
// only DECIDES which solver AUTO picks; it never solves. Keeping the
// decision separate from the solve is what lets the auto-fallback path be
// expressed as a second lbw::dispatch_solver() call by the caller, instead
// of nested routing logic.
//
// Thresholds preserved EXACTLY (this migration moves the logic, it does not
// retune it): the exact-integer form of the 0.9 compression comparison
// (M_cell_est*10 >= n*9, PAR.1's `>=` not `>`), K>=5, target_skew > 5.
//
// m_cell_est_cache: in/out, -1 = uncomputed; see resolve_m_cell_est above --
// a caller that already resolved M_cell/n for another purpose (e.g.
// oris_soft's capacity_penalty auto-resolution) passes its cached value in
// and this function reuses it instead of recomputing; a caller with nothing
// cached passes a fresh local initialized to -1.
//
// Takes raw (n, K, group_ids, cat_counts, targets) rather than a CalibState
// so it can be called from c_api.cpp's algorithm-resolution switch, which
// runs BEFORE that caller's CalibState is built (r_bridge.cpp's CalibState
// already exists by the time it calls this and simply passes st.n/st.K/
// st.group_ids/st.cat_counts/st.targets through).
inline AutoRouteResult route_auto(int n, int K,
                                   const int32_t* const* group_ids,
                                   const int* cat_counts,
                                   const double* const* targets,
                                   int& m_cell_est_cache) {
    const int M_cell_est = resolve_m_cell_est(n, K, group_ids, cat_counts, m_cell_est_cache);
    // Exact integer comparison: M_cell_est / n >= 0.9  <=>  M_cell_est*10 >= n*9
    const bool zero_compression =
        (static_cast<int64_t>(M_cell_est) * 10 >= static_cast<int64_t>(n) * 9);

    AutoRouteResult out;
    if (zero_compression && K >= 5) {
        double max_target = 0.0, min_target = 1.0;
        for (int k = 0; k < K; ++k) {
            for (int j = 0; j < cat_counts[k]; ++j) {
                const double t = targets[k][j];
                if (t > max_target) max_target = t;
                if (t > 1e-12 && t < min_target) min_target = t;
            }
        }
        const double target_skew = max_target / std::max(min_target, 1e-12);
        if (target_skew > 5.0) {
            // Epic-H WH-g: kk1204 K=20 evidence -- Newton-KL stalls at
            // gap~=6.24e-2 on severe-skew dual landscape; ORIS is tried first
            // (auto_retry_newton_kl may retry newton_kl).
            out.algorithm = RK_ALG_ORIS;
        } else {
            out.algorithm = RK_ALG_NEWTON_KL;  // moderate skew
        }
    } else if (zero_compression) {
        out.algorithm = RK_ALG_RAKING;  // K<5, zero-compression
    } else {
        out.algorithm = RK_ALG_ORIS;    // compressed regime, any K
    }
    return out;
}

/// True when w is a usable result: finite, total n, inside the bounds of st.bounds_mode
/// (relative slack 1e-9; unit: each row; cell: each cell mass).
inline bool weights_usable(const CalibState& st, const CellTable& ct, const double* w) {
    std::vector<double> X(ct.M_cell, 0.0);
    double total = 0.0;
    for (int i = 0; i < st.n; i++) {
        if (!std::isfinite(w[i])) return false;
        X[ct.cell_of[i]] += w[i];
        total += w[i];
    }
    if (total_off_n(total, st.n)) return false;
    constexpr double kSlack = 1e-9;
    auto inside = [](double v, double lo, double hi) {
        return v >= lo * (1.0 - kSlack) && v <= hi * (1.0 + kSlack);
    };
    if (st.bounds_mode == RK_BOUNDS_UNIT) {
        for (int i = 0; i < st.n; i++)
            if (!inside(w[i], st.min_weight, resolve_hi(st))) return false;
        return true;
    }
    std::vector<double> L, U;
    compute_cell_bounds(ct, st.min_weight, resolve_hi(st), st.bounds_mode, L, U);
    for (int c = 0; c < ct.M_cell; c++)
        if (!inside(X[c], L[c], U[c])) return false;
    return true;
}

/// GH #1 T4b: the ONE newton_kl retry of AUTO, for both bridges. st.weights holds the result of
/// `primary`, `design` the design weights. The retry runs when the primary ended with 1, 4 or 6
/// before the returned-total check (`eligible`, its DispatchResult::auto_retry), on the
/// primary's allowance. It is kept (returns true, st.weights and `out` hold it) only when it is
/// usable and the primary is not, or when its selected metric is strictly lower. l1_weight does not measure fit, so marginal_kl ranks those runs. Otherwise
/// st.weights is restored and `out` must be dropped.
inline bool auto_retry_newton_kl(CalibState& st, rk_algorithm_t primary, bool eligible,
                                 const std::vector<double>& design, DispatchResult& out) {
    if (primary == RK_ALG_NEWTON_KL || !eligible) return false;
    if (st.verbose >= 1) st.log("auto: primary did not meet its criterion; retrying with newton_kl");
    const std::vector<double> w_primary(st.weights, st.weights + st.n);
    std::copy(design.begin(), design.end(), st.weights);
    st.oris_auto_selected = false;
    dispatch_solver(RK_ALG_NEWTON_KL, st, out);

    CellTable ct;
    bool keep = (out.status == RK_OK || out.status == RK_ERR_BUDGET || out.status == RK_ERR_STALL) &&
                build_cell_table(st.n, st.K, st.group_ids, st.cat_counts, design.data(), ct) == 0 &&
                weights_usable(st, ct, st.weights);
    if (keep && weights_usable(st, ct, w_primary.data())) {
        CalibState rank = st;
        if (rank.convergence_cfg.metric == CalibMetric::L1_WEIGHT)
            rank.convergence_cfg.metric = CalibMetric::MARGINAL_KL;
        CalibResult unused;
        keep = report_returned_metrics(rank, ct, st.weights, unused) <
               report_returned_metrics(rank, ct, w_primary.data(), unused);
    }
    if (!keep) {
        std::copy(w_primary.begin(), w_primary.end(), st.weights);
        if (st.verbose >= 1)
            st.log("auto: newton_kl retry not kept (not usable, outside the bounds, or not better)");
    }
    return keep;
}

} // namespace lbw
