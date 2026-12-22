// Henry & Valliant (2015) calibration design effect + Kish (1965) weighting deff.
// Survey Methodology 41(2), 315-331 (Statistics Canada Catalogue No. 12-001-X).
// Eq 3.5 (zero-correlation approximation): deff_H ≈ deff_K · σ̂²_u / σ̂²_y.

#include "design_effect.hpp"
#include "calib_linalg.hpp"
#include "lbw_math.hpp"

#include <algorithm>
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
    NeumaierSum sum, sum2;
    for (int i = 0; i < n; ++i) {
        const double x = w[i] * f1 * f2;
        sum.add(x);
        sum2.add(x * x);
    }
    return static_cast<double>(n) * sum2.value() / (sum.value() * sum.value());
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

// Gives rows with equal codes one id and sets first[id] to the first such row.
// Returns the index in codes of the first code out of range, or -1.
std::ptrdiff_t find_cells(const int* codes, const int* counts, int n, int K,
                          std::vector<int>& id, std::vector<int>& first) {
    std::vector<std::uint64_t> key(n, 0);
    std::uint64_t span = 1;                       // key < span
    for (int k0 = 0, k1; k0 < K; k0 = k1) {
        for (k1 = k0; k1 < K && span <= UINT64_MAX / counts[k1]; ++k1) span *= counts[k1];
        for (int i = 0; i < n; ++i) {
            const int* row = codes + static_cast<std::size_t>(i) * K;
            std::uint64_t x = key[i];
            for (int k = k0; k < k1; ++k) {
                if (row[k] < 0 || row[k] >= counts[k]) return row + k - codes;
                x = x * counts[k] + row[k];
            }
            key[i] = x;
        }
        // Hash the keys to ids, so that the next margins have room for theirs.
        int bits = 1;
        while ((std::uint64_t{1} << bits) < 2 * std::min<std::uint64_t>(span, n)) ++bits;
        std::vector<int> slot(std::size_t{1} << bits, -1);
        first.clear();
        for (int i = 0; i < n; ++i) {
            std::size_t h = (key[i] * 0x9E3779B97F4A7C15u) >> (64 - bits);
            while (slot[h] >= 0 && key[first[slot[h]]] != key[i]) h = (h + 1) & (slot.size() - 1);
            if (slot[h] < 0) { slot[h] = static_cast<int>(first.size()); first.push_back(i); }
            id[i] = slot[h];
        }
        std::copy(id.begin(), id.end(), key.begin());
        span = first.size();
    }
    return -1;
}

// Independence of 0/1 rows with one 1 per margin, in exact integers modulo 2^31 - 1.
// Independent modulo a prime implies independent. The converse holds with two margins
// (every minor is 0, 1 or -1) and, by Hadamard's bound K^(rank/2) < 2^31, up to rank 39
// for K = 3 and 26 for K = 5; beyond that a wrong rejection needs a minor that is a
// multiple of 2^31 - 1, and leaves deff_H too large but not above deff_K.
class RowSpace {
    static constexpr std::uint64_t P = 2147483647;
    std::size_t p;
    std::vector<int> free;              // columns without a pivot
    std::vector<char> pivot;
    std::vector<std::uint32_t> E;       // row j: the reduced row with pivot j
    std::vector<std::uint64_t> v;
public:
    // The first level of a later margin is 1 minus its other levels: never a pivot.
    RowSpace(const int* counts, int K, std::size_t p_) : p(p_), pivot(p), E(p * p), v(p) {
        for (int k = 0, j = 0; k < K; ++k)
            for (int c = 0; c < counts[k]; ++c, ++j)
                if (k == 0 || c > 0) free.push_back(j);
    }
    bool full() const { return free.empty(); }
    // Reduces the row with ones in the columns col; true if it is independent of the rows added.
    bool independent(const std::vector<int>& col) {
        for (int j : free) v[j] = 0;
        for (int c : col) {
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
double unexplained(const int* codes, const int* counts, int K, const std::vector<int>& first,
                   const std::vector<double>& root, const std::vector<double>& t) {
    std::size_t levels = 0;
    for (int k = 0; k < K; ++k) levels += counts[k];
    if (levels > INT_MAX) throw std::bad_alloc();
    const int p = static_cast<int>(levels);
    std::vector<int> off(K, 0);
    for (int k = 1; k < K; ++k) off[k] = off[k - 1] + counts[k - 1];
    std::vector<int> col(K);
    const auto columns = [&](int cell) -> const std::vector<int>& {
        const int* row = codes + static_cast<std::size_t>(first[cell]) * K;
        for (int k = 0; k < K; ++k) col[k] = off[k] + row[k];
        return col;
    };
    // Basis: walk the cells from the heaviest and keep each one whose row is independent of
    // the rows kept before. order holds a heap of the cells left, then the cells taken, last
    // one first. After many misses take all dependent cells at once: they stay dependent.
    std::vector<int> order;
    for (std::size_t c = 0; c < root.size(); ++c) if (root[c] > 0.0) order.push_back(static_cast<int>(c));
    const auto lighter = [&](int a, int b) { return root[a] != root[b] ? root[a] < root[b] : a > b; };
    std::make_heap(order.begin(), order.end(), lighter);
    const std::size_t C = order.size();
    std::vector<std::size_t> at;        // how many cells were taken before each basis cell
    std::vector<double> Q;
    RowSpace space(counts, K, p);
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
        if (!space.independent(columns(order[--left]))) { ++misses; continue; }
        space.add();
        at.push_back(C - 1 - left);
        Q.resize(Q.size() + p, 0.0);
        for (int j : col) Q[Q.size() - p + j] = 1.0;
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
            columns(order[c0 + i]);
            std::copy(col.begin(), col.end(), cc.begin() + static_cast<std::size_t>(i) * K);
        }
        for (int l = 0; l <= r; ++l) {
            double* a = &A[static_cast<std::size_t>(l) * rows + r + 1];
            std::fill(a, a + block, 0.0);
            if (l == r) { for (int i = 0; i < m; ++i) a[i] = t[order[c0 + i]]; break; }
            const double* q = &Q[static_cast<std::size_t>(l) * p];
            const double inv = 1.0 / root[order[at[l]]];
            for (int i = static_cast<int>(std::min<std::size_t>(std::max(at[l], c0) - c0, m)); i < m; ++i) {
                double s = 0.0;
                for (int k = 0; k < K; ++k) s += q[cc[static_cast<std::size_t>(i) * K + k]];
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
    const int*    data_codes,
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
    int heaviest = 0;
    for (int i = 0; i < n; ++i) {
        if (!std::isfinite(weights[i])) {
            std::snprintf(out->message, sizeof(out->message), "weights[%d] not finite", i);
            return RK_ERR_BADARG;
        }
        if (weights[i] < 0.0) {
            std::snprintf(out->message, sizeof(out->message),
                "weights[%d] = %.6g is negative; weights must be >= 0", i, weights[i]);
            return RK_ERR_BADARG;
        }
        if (weights[i] > weights[heaviest]) heaviest = i;
    }
    if (weights[heaviest] == 0.0) {
        std::snprintf(out->message, sizeof(out->message), "sum(weights) must be positive (got 0)");
        return RK_ERR_BADARG;
    }

    // ---- Kish deff (always) ----
    int ew;
    (void)std::frexp(weights[heaviest], &ew);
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
    if (data_codes == nullptr || cat_counts == nullptr) {
        std::snprintf(out->message, sizeof(out->message),
            "K=%d requires non-null data_codes + cat_counts", K);
        return RK_ERR_BADARG;
    }
    for (int k = 0; k < K; ++k) {
        if (cat_counts[k] < 2) {
            std::snprintf(out->message, sizeof(out->message),
                "cat_counts[%d]=%d must be >= 2", k, cat_counts[k]);
            return RK_ERR_BADARG;
        }
        // CR-D14: cap cat_counts at n (mirror validation.cpp:47).
        if (cat_counts[k] > n) {
            std::snprintf(out->message, sizeof(out->message),
                "cat_counts[%d]=%d > n=%d: more categories than observations", k, cat_counts[k], n);
            return RK_ERR_BADARG;
        }
    }
    // CR-D14 (j7x8.14): guard n*K (data_codes index) against size_t overflow before any
    // indexing, mirroring validation.cpp's overflow guard.
    if (static_cast<std::size_t>(n) > SIZE_MAX / static_cast<std::size_t>(K)) {
        std::snprintf(out->message, sizeof(out->message),
            "n=%d * K=%d overflows size_t: problem too large for platform", n, K);
        return RK_ERR_BADARG;
    }
    std::vector<int> cell(n), first;
    const std::ptrdiff_t bad = find_cells(data_codes, cat_counts, n, K, cell, first);
    if (bad >= 0) {
        std::snprintf(out->message, sizeof(out->message),
            "data_codes[%d,%d]=%d out of range [0,%d)", static_cast<int>(bad / K),
            static_cast<int>(bad % K), data_codes[bad], cat_counts[bad % K]);
        return RK_ERR_BADARG;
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
    const double origin = outcome[heaviest] * f1 * f2;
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
        left = std::min(between, unexplained(data_codes, cat_counts, K, first, root, mean));
    }
    out->deff_H = out->deff_K * ((within + left) / (within + between));
    return RK_OK;
} catch (const std::exception&) {
    std::snprintf(out->message, sizeof(out->message), "not enough memory for n=%d, K=%d", n, K);
    return RK_ERR_BADARG;
}

}  // namespace lbw
