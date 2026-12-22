#pragma once
#include "calib_validate.hpp"   // provides kNCatsTotalMax — DO NOT redefine
#include "cell_table.hpp"
#include <cstddef>

namespace lbw {

/**
 * Compute N = A × diag(D) × Aᵀ where A is the (n_cats_total × M_cell)
 * marginal incidence matrix.
 * N is n_cats_total × n_cats_total, stored row-major.
 * K: number of margins (ct has no K field; caller must supply it).
 * Returns RK_OK or RK_ERR_BADARG (if n_cats_total > kNCatsTotalMax + 1: the limit of the
 * categories, and one row for the total).
 */
int compute_normal_equations(const CellTable& ct,
                              const double* D,
                              double* N,
                              const int* cat_offset,
                              int K,
                              size_t n_cats_total);

/**
 * In-place Cholesky (LL^T) factorization of a symmetric positive semidefinite n×n matrix.
 * eps_perturb: minimum diagonal value after factorization (Gill-Murray stability).
 * Returns RK_OK or RK_ERR_BADARG if n > kNCatsTotalMax + 1.
 */
int cholesky_factor_inplace(double* A, size_t n, double eps_perturb);

/**
 * Cholesky factor of a symmetric matrix from its row-major upper triangle, without a diagonal
 * shift. RK_ERR_BADARG when A is not positive definite at working precision. For cholesky_solve.
 */
int cholesky_factor_upper(double* A, size_t n);

/**
 * cholesky_factor_upper with a retry: when rounding made A indefinite, factor A + shift diag(A) with
 * the first shift of n eps, 10 n eps, ... that works. The factor then solves this perturbed system,
 * not A x = b. The lower triangle is overwritten.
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
