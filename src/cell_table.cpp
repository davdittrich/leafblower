#include "cell_table.hpp"
#include "key_index.hpp"
#include <algorithm>
#include <cstring>
#include <new>
#include <numeric>

namespace lbw {

namespace {

// Stable counting passes from the first margin to the last, so cells are in order of the last margin
// first, then the one before it, and so on. After each pass cell_of holds the cells of the margins so
// far. Time O(n * K + sum of cat_counts), no comparison sort.
int sort_rows(int n, int K, const int32_t* const* group_ids, const int* cat_counts,
              std::vector<int>& cell_of) {
    // Small margins share a pass while their joint categories fit the buckets; a larger margin
    // gets its own pass. The upper limit keeps the buckets in the L2 cache.
    const int64_t max_buckets = std::clamp(n, 1024, 65536);
    std::vector<int> order(n), next(n), digit(n), start;
    std::iota(order.begin(), order.end(), 0);
    cell_of.assign(n, 0);
    int cells = 1;
    for (int k = 0; k < K;) {
        std::fill(digit.begin(), digit.end(), 0);
        int64_t buckets = 1;
        do {
            const int32_t* g = group_ids[k];
            const int na = cat_counts[k], stride = static_cast<int>(buckets);
            for (int i = 0; i < n; i++) digit[i] += stride * (g[i] < 0 ? na : g[i]);
            buckets *= int64_t{na} + 1;
            k++;
        } while (k < K && buckets * (int64_t{cat_counts[k]} + 1) <= max_buckets);

        start.assign(buckets + 1, 0);
        for (int d : digit) start[d + 1]++;
        std::partial_sum(start.begin(), start.end(), start.begin());
        for (int i : order) next[start[digit[i]]++] = i;
        order.swap(next);

        cells = 0;
        int prev_digit = -1, prev_cell = -1;
        for (int i : order) {
            if (digit[i] != prev_digit || cell_of[i] != prev_cell) {
                cells++;
                prev_digit = digit[i];
                prev_cell = cell_of[i];
            }
            cell_of[i] = cells - 1;
        }
    }
    return cells;
}

// The cells in the order of their first rows (first), from the joined category of each row: one lookup per row, no sort.
// False when the joined categories pass 63 bits, or for more cells than a table in the L2 cache holds.
bool hash_rows(int n, int K, const int32_t* const* group_ids, const int* cat_counts,
               std::vector<int>& cell_of, std::vector<int>& first) {
    constexpr int kBlock = 1024, kMaxCells = 65536;
    std::uint64_t stride[K_MAX], joint = 1;
    if (K > K_MAX) return false;
    for (int k = 0; k < K; k++) {
        const std::uint64_t size = std::uint64_t(cat_counts[k]) + 1;
        if (joint > (std::uint64_t{1} << 63) / size) return false;
        stride[k] = joint;
        joint *= size;
    }
    KeyIndex index;
    cell_of.resize(n);
    std::uint64_t key[kBlock];
    for (int b = 0; b < n; b += kBlock) {
        const int len = std::min(kBlock, n - b);
        std::fill_n(key, len, 0);
        for (int k = 0; k < K; k++) {
            const int32_t* g = group_ids[k] + b;
            for (int i = 0; i < len; i++) key[i] += stride[k] * static_cast<std::uint32_t>(g[i] + 1);  // NA: digit 0
        }
        for (int i = 0; i < len; i++) {
            const int c = cell_of[b + i] = index(key[i]);
            if (c == static_cast<int>(first.size())) first.push_back(b + i);
        }
        if (index.size() > kMaxCells) return false;
    }
    return true;
}

} // namespace

// The sort sees one row per cell where the hash finds the cells; its order does not depend on the way.
int group_rows(int n, int K, const int32_t* const* group_ids, const int* cat_counts,
               std::vector<int>& cell_of) {
    std::vector<int> first;
    if (!hash_rows(n, K, group_ids, cat_counts, cell_of, first)) return sort_rows(n, K, group_ids, cat_counts, cell_of);
    const int M = static_cast<int>(first.size());
    std::vector<int32_t> g(static_cast<std::size_t>(K) * M);
    std::vector<const int32_t*> rows(K);
    for (int k = 0; k < K; k++) {
        int32_t* gk = g.data() + static_cast<std::size_t>(k) * M;
        for (int c = 0; c < M; c++) gk[c] = group_ids[k][first[c]];
        rows[k] = gk;
    }
    std::vector<int> rank;
    sort_rows(M, K, rows.data(), cat_counts, rank);
    for (int& c : cell_of) c = rank[c];
    return M;
}

int build_cell_table(int n, int K,
                     const int32_t* const* group_ids,
                     const int* cat_counts,
                     const double* weights,
                     CellTable& out) {
    if (K > K_MAX) return -1;
    if (K <= 0 || n <= 0) return -1;

    out.M_cell = group_rows(n, K, group_ids, cat_counts, out.cell_of);
    out.n_per_cell.assign(out.M_cell, 0);
    std::vector<int> row_of(out.M_cell);  // one row of each cell
    for (int i = 0; i < n; i++) {
        out.n_per_cell[out.cell_of[i]]++;
        row_of[out.cell_of[i]] = i;
    }
    out.g_per_cell.assign(K, std::vector<int>(out.M_cell));
    for (int k = 0; k < K; k++)
        for (int c = 0; c < out.M_cell; c++) out.g_per_cell[k][c] = group_ids[k][row_of[c]];  // NA stays -1

    out.has_na.assign(K, 0);
    for (int k = 0; k < K; k++)
        for (int g : out.g_per_cell[k]) if (g < 0) { out.has_na[k] = 1; break; }
    out.W_input = 0.0;
    out.n_supported_per_cell.assign(out.M_cell, 0);
    out.mass.assign(out.M_cell, 0.0);
    for (int i = 0; i < n; i++) {
        const int c = out.cell_of[i];
        out.W_input += weights[i];
        out.mass[c] += weights[i];
        out.n_supported_per_cell[c] += row_has_support(weights[i]);
    }
    return 0;
}

template <class Key>
static int number_keys(const char* values, std::ptrdiff_t stride, int n, int base, int limit, int* code) {
    KeyIndex index;
    for (int i = 0; i < n; i++) {
        Key key;
        std::memcpy(&key, values + i * stride, sizeof key);
        code[i] = base + index(key);
        if (index.size() > limit) break;
    }
    return index.size();
}

int number_distinct(const void* values, int width, std::ptrdiff_t stride, int n, int base, int limit, int* code) noexcept {
    try {
        const char* v = static_cast<const char*>(values);
        return width == 4 ? number_keys<uint32_t>(v, stride, n, base, limit, code)
                          : number_keys<uint64_t>(v, stride, n, base, limit, code);
    } catch (const std::bad_alloc&) {
        return -1;
    }
}

std::vector<std::vector<std::vector<int>>>
build_cells_per_cat(const CellTable& ct, int K, const int* cat_counts)
{
    std::vector<std::vector<std::vector<int>>> cpc(K);
    for (int k = 0; k < K; k++) {
        cpc[k].assign(cat_counts[k], {});
        for (int c = 0; c < ct.M_cell; c++) {
            int g = ct.g_per_cell[k][c];
            if (g >= 0 && g < cat_counts[k]) cpc[k][g].push_back(c);
        }
    }
    return cpc;
}

} // namespace lbw
