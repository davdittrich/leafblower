#pragma once
#include "calib_validate.hpp"   // provides kNCatsTotalMax — DO NOT redefine
#include "cell_table.hpp"
#include <cstddef>
#include <vector>

namespace lbw {

/**
 * Products with A, the (n_cats x M_cell) incidence matrix of the categories: A x, A' a and A diag(D) A'.
 * Neighbouring margins share one joint index per cell (a group), so a pass over the cells handles a few groups
 * in place of K margins. The sums over the joint bins are then split into the margins, at a cost that does not
 * depend on the number of cells. A missing category (-1) has no row in A.
 * Keeps a pointer to ct. Not for use by two threads at the same time.
 */
class MarginGroups {
public:
    MarginGroups(const CellTable& ct, int K, const int* cat_counts);
    /// S = A x, the margins one after the other; na[k] = the sum of x over the cells without a category in margin k.
    void sums(const double* x, double* S, double* na);
    /// v = c0 + A' a
    void spread(double c0, const double* a, double* v);
    /// N = A diag(D) A', full, row-major with nn >= n_cats rows (the rest is 0). Cells with D <= 0 are left out.
    /// e [n_cats + K]: the diagonal of N, then the sum of D over the cells without a category in margin k.
    /// RK_ERR_BADARG if nn > kNCatsTotalMax + 1: the limit of the categories, and one row for the total.
    int normal_equations(const double* D, double* N, size_t nn, double* e);

private:
    struct Group {
        int first, last;        // its margins are first ... last - 1
        int bins, start;        // number of joint bins, and where they start in bins_
        std::vector<int> code;  // [M_cell] joint bin
        std::vector<int> row;   // [bins][last - first] row of A, or n_cats + k for "missing in margin k"
    };
    const CellTable* ct_;
    int K_, n_cats_, n_bins_ = 0;
    std::vector<int> off_;      // [K + 1] first row of each margin
    std::vector<Group> groups_;
    std::vector<int> use_;      // the cells with D > 0
    std::vector<double> bins_, table_;
};

/**
 * In-place Cholesky (LL^T) factorization of a symmetric positive semidefinite n×n matrix.
 * Before the factorization it adds sqrt(DBL_EPSILON) (gamma + beta2) to each diagonal entry (gamma the
 * largest |diagonal| entry, beta2 >= gamma the Gill-Murray-Wright bound).
 * Returns RK_OK, or RK_ERR_BADARG if n > kNCatsTotalMax + 1 or the factorization fails.
 */
int cholesky_factor_inplace(double* A, size_t n);

/**
 * Cholesky factor of a symmetric matrix from its row-major upper triangle, for cholesky_solve. When
 * rounding made A indefinite, factor A + shift diag(A) with the first shift of n eps, 10 n eps, ...
 * that works. The factor then solves this perturbed system, not A x = b. The lower triangle is
 * overwritten.
 * RK_ERR_BADARG: no shift below 1 works, so rounding is not the reason.
 */
int cholesky_factor_shifted(double* A, size_t n);

/**
 * Solve A×x = b using a previously Cholesky (LL^T)-factored matrix (in-place combined storage).
 * A is the factored matrix from one of the cholesky_factor functions above: lower triangle holds L.
 * Overwrites b with the solution.
 */
void cholesky_solve(const double* A, size_t n, double* b);

/**
 * In-place Householder QR of a column-major rows x cols matrix, rows >= cols.
 * form_q: A becomes the rows x cols factor Q; otherwise R, with zeros below its diagonal.
 */
void qr_inplace(double* A, int rows, int cols, bool form_q);

} // namespace lbw
