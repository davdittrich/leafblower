#include "cell_table.hpp"
#include <algorithm>
#include <numeric>

namespace lbw {

/// The ONE grouping rule: rows with equal category tuples form a cell, and a missing category
/// (-1) sorts after the last one. Fills cell_of and returns the number of cells. Stable counting
/// passes from the first margin to the last, so cells are in order of the last margin first,
/// then the one before it, and so on. After each pass cell_of holds the cells of the margins so
/// far. Time O(n * K + sum of cat_counts), no comparison sort.
static int group_rows(int n, int K, const int32_t* const* group_ids, const int* cat_counts,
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
    for (int i = 0; i < n; i++) {
        out.W_input += weights[i];
        if (row_has_support(weights[i])) ++out.n_supported_per_cell[out.cell_of[i]];
    }
    return 0;
}

int estimate_M_cell(int n, int K,
                    const int32_t* const* group_ids,
                    const int* cat_counts) {
    if (K <= 0 || n <= 0) return 0;
    if (K > 8) {
        int64_t prod = 1;
        for (int k = 0; k < K; k++) {
            prod *= static_cast<int64_t>(cat_counts[k]);
            if (prod >= static_cast<int64_t>(n)) return n;
        }
        return static_cast<int>(prod);
    }
    std::vector<int> cell_of;
    return group_rows(n, K, group_ids, cat_counts, cell_of);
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
