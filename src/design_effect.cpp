// Henry & Valliant (2015) calibration design effect + Kish (1965) weighting deff.
// Survey Methodology 41(2), 315-331 (Statistics Canada Catalogue No. 12-001-X).
// Eq 3.5 (zero-correlation approximation): deff_H ≈ deff_K · σ̂²_u / σ̂²_y.

#include "design_effect.hpp"
#include "calib_linalg.hpp"
#include "cell_table.hpp"
#include "lbw_math.hpp"

#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <exception>
#include <limits>
#include <new>
#include <vector>

namespace lbw {

namespace {

// Kish (1965) Eq 2.4: n * Σwᵢ² / [Σwᵢ]², on w * 2^-e with max(w) in [2^(e-1), 2^e).
double kish_deff(const double* w, int n, int e) noexcept {
    const double f1 = std::ldexp(1.0, -(e / 2)), f2 = std::ldexp(1.0, e / 2 - e);
    const auto x = [=](int i) { return w[i] * f1 * f2; };
    const double sum = neumaier_sum(n, x), sum2 = neumaier_sum(n, [=](int i) { return x(i) * x(i); });
    return static_cast<double>(n) * sum2 / (sum * sum);
}

// Row i has weight r[i]^2 and belongs to group id[i]. Sets root[g] to the root of the
// weight of group g and mean[g] to its weighted mean of y (both 0 without weight), and
// returns scale^2 * sum of r^2 * (y - mean)^2. No product leaves the double range: each
// group sums its weights relative to its largest one.
double split(const std::vector<double>& r, const std::vector<double>& y,
             const std::vector<int>& id, double scale,
             std::vector<double>& root, std::vector<double>& mean) {
    struct Group { double top = 0.0, inv = 0.0; NeumaierSum mass, moment; };
    std::vector<Group> group(root.size());
    const std::size_t n = r.size();
    for (std::size_t i = 0; i < n; ++i) {
        double& top = group[id[i]].top;
        if (r[i] > top) top = r[i];
    }
    for (Group& g : group) if (g.top > 0.0) g.inv = 1.0 / g.top;
    for (std::size_t i = 0; i < n; ++i) {
        Group& g = group[id[i]];
        const double q = r[i] * g.inv, u = q * q;
        g.mass.add(u);
        g.moment.add(u * y[i]);
    }
    for (std::size_t j = 0; j < group.size(); ++j) {
        const Group& g = group[j];
        if (g.top == 0.0) continue;
        root[j] = std::sqrt(g.mass.value()) * g.top;
        mean[j] = g.moment.value() / g.mass.value();
    }
    NeumaierSum ss;
    for (std::size_t i = 0; i < n; ++i) {
        const double t = r[i] * (y[i] - mean[id[i]]) * scale;
        ss.add(t * t);
    }
    return ss.value();
}

// Independence of 0/1 rows with one 1 per margin, in exact integers modulo 2^31 - 1.
// Independent modulo a prime implies independent. The converse holds with two margins
// (every minor is 0, 1 or -1) and, by Hadamard's bound K^(rank/2) < 2^31, up to rank 39
// for K = 3 and 26 for K = 5; beyond that a wrong rejection needs a minor that is a
// multiple of 2^31 - 1, and leaves deff_H too large but not above deff_K.
class RowSpace {
    static constexpr std::uint64_t P = 2147483647;
    std::size_t p;
    int K;
    std::vector<int> free;              // columns without a pivot
    std::vector<char> pivot;
    std::vector<std::uint32_t> E;       // row j: the reduced row with pivot j
    std::vector<std::uint64_t> v;
public:
    // The first level of a later margin is 1 minus its other levels: never a pivot.
    RowSpace(const std::vector<int>& counts, std::size_t p_)
        : p(p_), K(static_cast<int>(counts.size())), pivot(p), E(p * p), v(p) {
        for (int k = 0, j = 0; k < K; ++k)
            for (int c = 0; c < counts[k]; ++c, ++j)
                if (k == 0 || c > 0) free.push_back(j);
    }
    bool full() const { return free.empty(); }
    // Reduces the row with ones in the K columns col; true if it is independent of the rows added.
    bool independent(const int* col) {
        for (int j : free) v[j] = 0;
        for (int k = 0; k < K; ++k) {
            const int c = col[k];
            if (!pivot[c]) { v[c] += 1; continue; }
            const std::uint32_t* e = &E[c * p];
            for (int j : free) v[j] += P - e[j];
        }
        for (int j : free) v[j] %= P;
        return std::any_of(free.begin(), free.end(), [&](int j) { return v[j] != 0; });
    }
    // Adds the row that independent() has just accepted.
    void add() {
        const auto it = std::find_if(free.begin(), free.end(), [&](int j) { return v[j] != 0; });
        const int piv = *it;
        free.erase(it);
        std::uint64_t inv = 1;          // v^(P - 2)
        for (std::uint64_t b = v[piv], x = P - 2; x; x >>= 1, b = b * b % P)
            if (x & 1) inv = inv * b % P;
        for (int j : free) E[piv * p + j] = static_cast<std::uint32_t>(v[j] * inv % P);
        for (std::size_t i = 0; i < p; ++i) {
            const std::uint64_t f = pivot[i] ? E[i * p + piv] : 0;
            if (f == 0) continue;
            for (int j : free)
                E[i * p + j] = static_cast<std::uint32_t>((E[i * p + j] + (P - f) * E[piv * p + j]) % P);
        }
        pivot[piv] = 1;
    }
};

// Sum of squares that the margins leave in t (one entry per cell, weight included).
double unexplained(const int32_t* const* ids, const int* counts, int K, const std::vector<int>& first,
                   const std::vector<double>& root, const std::vector<double>& t) {
    // Basis: walk the cells from the heaviest and keep each one whose row is independent of
    // the rows kept before. order holds a heap of the cells left, then the cells taken, last
    // one first. After many misses take all dependent cells at once: they stay dependent.
    std::vector<int> order;
    for (std::size_t c = 0; c < root.size(); ++c) if (root[c] > 0.0) order.push_back(static_cast<int>(c));
    // code: the K columns of each cell. A level without weight gets no column: it adds nothing to the fit, and the
    // basis takes the square of the column count.
    std::size_t levels = 0;
    std::vector<int> used(K, 0), code(root.size() * K), column;
    for (int k = 0; k < K; ++k) {
        column.assign(counts[k], -1);
        for (std::size_t c = 0; c < order.size() && used[k] < counts[k]; ++c) {
            int& j = column[ids[k][first[order[c]]]];
            if (j < 0) { j = 0; ++used[k]; }
        }
        for (int& j : column) if (j == 0) j = static_cast<int>(levels++);
        for (int c : order) code[static_cast<std::size_t>(c) * K + k] = column[ids[k][first[c]]];
    }
    if (levels > INT_MAX) throw std::bad_alloc();
    const int p = static_cast<int>(levels);
    const auto columns = [&](int cell) { return &code[static_cast<std::size_t>(cell) * K]; };
    const auto lighter = [&](int a, int b) { return root[a] != root[b] ? root[a] < root[b] : a > b; };
    std::make_heap(order.begin(), order.end(), lighter);
    const std::size_t C = order.size();
    std::vector<std::size_t> at;        // how many cells were taken before each basis cell
    std::vector<double> Q;
    RowSpace space(used, p);
    for (std::size_t left = C, misses = 0; left > 0 && !space.full();) {
        if (misses > left / 16) {
            const auto end = std::partition(order.begin(), order.begin() + left,
                                            [&](int c) { return space.independent(columns(c)); });
            std::make_heap(order.begin(), end, lighter);
            left = end - order.begin();
            misses = 0;
            continue;
        }
        std::pop_heap(order.begin(), order.begin() + left, lighter);
        const int* col = columns(order[--left]);
        if (!space.independent(col)) { ++misses; continue; }
        space.add();
        at.push_back(C - 1 - left);
        Q.resize(Q.size() + p, 0.0);
        for (int k = 0; k < K; ++k) Q[Q.size() - p + col[k]] = 1.0;
    }
    std::reverse(order.begin(), order.end());
    const int r = static_cast<int>(at.size());
    qr_inplace(Q.data(), p, r, true);

    // Least squares on the weighted cells in the coordinates Q. Column l of Q is orthogonal
    // to every cell taken before basis cell l: write that 0, because the weight ratio would
    // magnify its rounding. All other weight ratios are at most 1, so the condition number
    // depends on the margins only. Each block is reduced below the R of the earlier ones.
    const int block = std::max(1024, 4 * (r + 1)), rows = block + r + 1;
    std::vector<double> A(static_cast<std::size_t>(rows) * (r + 1), 0.0);
    std::vector<int> cc(static_cast<std::size_t>(block) * K);
    for (std::size_t c0 = 0; c0 < C; c0 += block) {
        const int m = static_cast<int>(std::min<std::size_t>(block, C - c0));
        for (int i = 0; i < m; ++i) {
            const int* col = columns(order[c0 + i]);
            std::copy(col, col + K, cc.begin() + static_cast<std::size_t>(i) * K);
        }
        for (int l = 0; l <= r; ++l) {
            double* a = &A[static_cast<std::size_t>(l) * rows + r + 1];
            std::fill(a, a + block, 0.0);
            if (l == r) { for (int i = 0; i < m; ++i) a[i] = t[order[c0 + i]]; break; }
            const double* q = &Q[static_cast<std::size_t>(l) * p];
            const double inv = 1.0 / root[order[at[l]]];
            int i = static_cast<int>(std::min<std::size_t>(std::max(at[l], c0) - c0, m));
            for (const int* col = cc.data() + static_cast<std::size_t>(i) * K; i < m; ++i, col += K) {
                double s = 0.0;
                for (int k = 0; k < K; ++k) s += q[col[k]];
                a[i] = s * (root[order[c0 + i]] * inv);
            }
        }
        qr_inplace(A.data(), rows, r + 1, false);
    }
    const double last = A[static_cast<std::size_t>(r) * rows + r];
    return last * last;
}

}  // anonymous namespace

int design_effect_compute(
    const double* weights,
    const double* outcome,
    const int32_t* const* group_ids,
    const int*    cat_counts,
    int n, int K,
    rk_design_effect_result_t* out
) noexcept try {
    out->deff_K = std::numeric_limits<double>::quiet_NaN();
    out->deff_H = std::numeric_limits<double>::quiet_NaN();
    out->message[0] = '\0';

    // ---- Validation ----
    if (n < 1) {
        std::snprintf(out->message, sizeof(out->message), "n must be >= 1");
        return RK_ERR_BADARG;
    }
    double top_w = 0.0;
    int bad = 0;
#pragma omp simd reduction(max:top_w) reduction(|:bad)
    for (int i = 0; i < n; ++i) {
        top_w = std::max(top_w, weights[i]);
        bad |= !(weights[i] >= 0.0 && weights[i] <= DBL_MAX);
    }
    if (bad) for (int i = 0; i < n; ++i) {  // the first bad row names the error
        if (!std::isfinite(weights[i])) {
            std::snprintf(out->message, sizeof(out->message), "weights[%d] not finite", i);
            return RK_ERR_BADARG;
        }
        if (weights[i] < 0.0) {
            std::snprintf(out->message, sizeof(out->message),
                "weights[%d] = %.6g is negative; weights must be >= 0", i, weights[i]);
            return RK_ERR_BADARG;
        }
    }
    if (top_w == 0.0) {
        std::snprintf(out->message, sizeof(out->message), "sum(weights) must be positive (got 0)");
        return RK_ERR_BADARG;
    }

    // ---- Kish deff (always) ----
    int ew;
    (void)std::frexp(top_w, &ew);
    out->deff_K = kish_deff(weights, n, ew);

    // ---- 1-arg path: outcome NULL → Kish only ----
    if (outcome == nullptr) return RK_OK;

    // ---- Outcome validation ----
    double top = 0.0;                    // largest |outcome| on rows with weight
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(outcome[i])) {
            std::snprintf(out->message, sizeof(out->message), "outcome[%d] not finite", i);
            return RK_ERR_BADARG;
        }
        if (weights[i] > 0.0) top = std::max(top, std::abs(outcome[i]));
    }

    // ---- K=0 short-circuit → deff_H = deff_K ----
    if (K <= 0) { out->deff_H = out->deff_K; return RK_OK; }

    // ---- K-margin validation ----
    if (group_ids == nullptr || cat_counts == nullptr) {
        std::snprintf(out->message, sizeof(out->message),
            "K=%d requires non-null group_ids + cat_counts", K);
        return RK_ERR_BADARG;
    }
    for (int k = 0; k < K; ++k) {
        if (cat_counts[k] < 1) {
            std::snprintf(out->message, sizeof(out->message),
                "cat_counts[%d]=%d must be >= 1", k, cat_counts[k]);
            return RK_ERR_BADARG;
        }
        if (group_ids[k] == nullptr) {
            std::snprintf(out->message, sizeof(out->message), "group_ids[%d] is NULL", k);
            return RK_ERR_BADARG;
        }
        for (int i = 0; i < n; ++i) {
            const int g = group_ids[k][i];
            if (g >= 0 && g < cat_counts[k]) continue;
            std::snprintf(out->message, sizeof(out->message),
                "group_ids[%d][%d]=%d out of range [0,%d)", k, i, g, cat_counts[k]);
            return RK_ERR_BADARG;
        }
    }
    // Cells numbered in the order of their first rows: the loops over rows then walk the cells almost in order.
    std::vector<int> cell, first;
    std::vector<int> number(group_rows(n, K, group_ids, cat_counts, cell), -1);
    for (int i = 0; i < n; ++i) {
        int& c = number[cell[i]];
        if (c < 0) { c = static_cast<int>(first.size()); first.push_back(i); }
        cell[i] = c;
    }

    // ---- Root weights and outcome differences ----
    // The root of every positive double is a normal number. The factor 2 makes the exponent
    // of the largest weight even, so a power-of-two weight scale changes no bit. Outcomes
    // get one power of two (two factors, one can overflow) and lose the outcome of the
    // heaviest row: an exact shift vanishes, a constant outcome becomes exactly 0.
    int ey;
    (void)std::frexp(top, &ey);
    const double even = ew % 2 ? 2.0 : 1.0;
    const double f1 = std::ldexp(1.0, (480 - ey) / 2), f2 = std::ldexp(1.0, 480 - ey - (480 - ey) / 2);
    const double origin = outcome[std::find(weights, weights + n, top_w) - weights] * f1 * f2;
    std::vector<double> r(n), y(n);
    double peak = 0.0;
    for (int i = 0; i < n; ++i) {
        r[i] = std::sqrt(weights[i] * even);
        y[i] = weights[i] > 0.0 ? outcome[i] * f1 * f2 - origin : 0.0;
        peak = std::max(peak, r[i] * std::abs(y[i]));
    }
    if (peak == 0.0) { out->deff_H = out->deff_K; return RK_OK; }
    const double scale = 1.0 / peak;

    // ---- deff_K * (1 - R^2) of the weighted least-squares fit on all margin indicators ----
    std::vector<double> root(first.size(), 0.0), mean(first.size(), 0.0), all(1, 0.0), center(1, 0.0);
    const double within = split(r, y, cell, scale, root, mean);
    const double between = split(root, mean, std::vector<int>(root.size(), 0), scale, all, center);
    double left = 0.0;                   // one margin fits every cell mean
    if (K > 1) {
        for (std::size_t c = 0; c < mean.size(); ++c) mean[c] = root[c] * (mean[c] - center[0]) * scale;
        // The span contains the constant, so left <= between; min removes rounding only.
        left = std::min(between, unexplained(group_ids, cat_counts, K, first, root, mean));
    }
    out->deff_H = out->deff_K * ((within + left) / (within + between));
    return RK_OK;
} catch (const std::exception&) {
    std::snprintf(out->message, sizeof(out->message), "not enough memory for n=%d, K=%d", n, K);
    return RK_ERR_BADARG;
}

}  // namespace lbw
