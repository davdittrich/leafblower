#include "calib_linalg.hpp"
#include "leafblower.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>

#ifndef LBW_NO_R
#  include <R_ext/Error.h>
#  include <R_ext/Lapack.h>
#  include <R_ext/RS.h>   // F77_CALL
#  ifndef FCONE
#    define FCONE
#  endif
#else
// System LAPACK declarations for Python build
extern "C" {
    void dpotrf_(char* uplo, int* n, double* A, int* lda, int* info);
    void dpotrs_(char* uplo, int* n, int* nrhs, double* A, int* lda,
                 double* B, int* ldb, int* info);
    void dgeqrf_(const int* m, const int* n, double* A, const int* lda, double* tau,
                 double* work, const int* lwork, int* info);
    void dorgqr_(const int* m, const int* n, const int* k, double* A, const int* lda,
                 const double* tau, double* work, const int* lwork, int* info);
}
#  define F77_CALL(x) x ## _
#  ifndef FCONE
#    define FCONE
#  endif
#endif

namespace lbw {

int compute_normal_equations(const CellTable& ct,
                              const double* D,
                              double* N,
                              const int* cat_offset,
                              int K,
                              size_t n_cats_total)
{
    if (n_cats_total > static_cast<size_t>(kNCatsTotalMax) + 1) return RK_ERR_BADARG;
    std::fill(N, N + n_cats_total * n_cats_total, 0.0);
    for (int c = 0; c < ct.M_cell; c++) {
        if (D[c] <= 0.0) continue;
        for (int k1 = 0; k1 < K; k1++) {
            int j1 = ct.g_per_cell[k1][c];
            if (j1 < 0) continue;
            size_t row = static_cast<size_t>(cat_offset[k1]) +
                         static_cast<size_t>(j1);
            // Full symmetric fill (X'DX). dpotrf/dpotrs read uplo='L' = column-major
            // lower = the row-major UPPER of this buffer, so a half (lower-only) fill
            // would zero the off-diagonals LAPACK actually reads and degenerate the
            // solve to diag(N)^-1 b (Jacobi). Symmetric ⇒ A_rowmajor == A_colmajor,
            // so the full fill is correct for either uplo. (Restores pre-61da14b.)
            for (int k2 = k1; k2 < K; k2++) {
                int j2 = ct.g_per_cell[k2][c];
                if (j2 < 0) continue;
                size_t col = static_cast<size_t>(cat_offset[k2]) +
                             static_cast<size_t>(j2);
                N[row * n_cats_total + col] += D[c];
            }
        }
    }
    // Every pair of categories was added one time, in the row-major upper triangle.
    for (size_t i = 0; i < n_cats_total; i++)
        for (size_t j = i + 1; j < n_cats_total; j++) N[j * n_cats_total + i] = N[i * n_cats_total + j];
    return RK_OK;
}

// ─────────────────────────────────────────────────────────────────────────────
// G1: LAPACK Cholesky factor + solve.
//
// Replaces the prior O(n^3) scalar LDLT with BLAS-3 dpotrf/dpotrs.
//
// Storage convention:
//   The matrix A is symmetric and is written full by compute_normal_equations.
//   The buffer is row-major in C++; LAPACK reads it as column-major. Because A
//   is symmetric, A_rowmajor == A_colmajor, so the factorization is correct
//   regardless. We use uplo='L' for both factor and solve so dpotrs reads the
//   same triangle dpotrf wrote. The factor (Cholesky L in column-major) lives
//   in the row-major upper triangle of the buffer — irrelevant to callers, who
//   only ever pass the buffer back into cholesky_solve.
//
// GMW dependency:
//   dpotrf requires positive-definite input. C1 introduced the Gill-Murray-
//   Wright column-norm bound; G1 preserves PD by perturbing the diagonal up-
//   front using a single bump derived from the same gamma/xi scale, plus the
//   caller-supplied eps_perturb floor. We do not retry dpotrf on info>0:
//   dpotrf overwrites the lower triangle in place, so a retry would need a
//   full copy. Instead we pre-bump aggressively (max(eps_perturb,
//   sqrt(eps_machine) * (gamma+beta2))) which is safe relative to numerical
//   noise yet small enough to preserve solution accuracy. Truly indefinite
//   inputs return RK_ERR_BADARG and the caller falls back to its error path.
// ─────────────────────────────────────────────────────────────────────────────
int cholesky_factor_inplace(double* A, size_t n, double eps_perturb)
{
    if (n > static_cast<size_t>(kNCatsTotalMax) + 1) return RK_ERR_BADARG;
    if (n == 0) return RK_OK;

    // Gill-Murray-Wright bound parameter (same definition as the C1 fix):
    //   beta^2 = max(gamma, xi / sqrt(n^2 - 1), DBL_EPSILON)
    // gamma = max |A_ii|, xi = max |A_ij| for i != j.
    double gamma = 0.0, xi = 0.0;
    for (size_t i = 0; i < n; ++i) {
        gamma = std::max(gamma, std::abs(A[i * n + i]));
        for (size_t j = 0; j < i; ++j)
            xi = std::max(xi, std::abs(A[i * n + j]));
    }
    const double n2m1 = static_cast<double>(n) * static_cast<double>(n) - 1.0;
    const double beta2 = std::max({
        gamma,
        xi / std::sqrt(std::max(1.0, n2m1)),
        std::numeric_limits<double>::epsilon()
    });

    // Up-front diagonal bump. We use sqrt(machine_eps) ~ 1.49e-8 as the relative
    // floor, scaled by (gamma + beta2) which captures the matrix's dominant
    // magnitude. This is large enough to absorb roundoff on PSD inputs that
    // sit at the edge of indefiniteness, but small enough not to perturb the
    // solution beyond solver tolerances (kEpsCholesky = 1e-10 is a typical caller
    // floor; we honor that as a lower bound).
    const double sqrt_eps = std::sqrt(std::numeric_limits<double>::epsilon());
    const double bump = std::max(eps_perturb, sqrt_eps * (gamma + beta2));
    for (size_t i = 0; i < n; ++i) A[i * n + i] += bump;

    char uplo = 'L';
    int n_int = static_cast<int>(n);
    int info = 0;

    F77_CALL(dpotrf)(&uplo, &n_int, A, &n_int, &info FCONE);

    if (info != 0) return RK_ERR_BADARG;
    return RK_OK;
}

static int cholesky_factor_upper(double* A, size_t n)
{
    char uplo = 'L';  // column-major lower is row-major upper
    int n_int = static_cast<int>(n), info = 0;
    F77_CALL(dpotrf)(&uplo, &n_int, A, &n_int, &info FCONE);
    return info == 0 ? RK_OK : RK_ERR_BADARG;
}

int cholesky_factor_shifted(double* A, size_t n)
{
    std::vector<double> diag(n);
    for (size_t i = 0; i < n; i++) {  // dpotrf leaves the other triangle alone: it keeps A for a retry
        diag[i] = A[i * n + i];
        for (size_t j = 0; j < i; j++) A[i * n + j] = A[j * n + i];
    }
    for (double shift = 0.0; cholesky_factor_upper(A, n) != RK_OK;) {
        shift = std::max(10.0 * shift, n * std::numeric_limits<double>::epsilon());
        if (!(shift < 1.0)) return RK_ERR_BADARG;
        for (size_t i = 0; i < n; i++) {
            A[i * n + i] = diag[i] * (1.0 + shift);
            for (size_t j = i + 1; j < n; j++) A[i * n + j] = A[j * n + i];
        }
    }
    return RK_OK;
}

void cholesky_solve(const double* A, size_t n, double* b)
{
    if (n == 0) return;
    char uplo = 'L';
    int n_int = static_cast<int>(n);
    int nrhs = 1, info = 0;

    // dpotrs requires a non-const pointer for A; the call does not modify A.
    double* A_mut = const_cast<double*>(A);
    F77_CALL(dpotrs)(&uplo, &n_int, &nrhs, A_mut, &n_int, b, &n_int, &info FCONE);
    if (info != 0) {
#ifndef LBW_NO_R
        Rf_error("leafblower: dpotrs failed with info=%d", info);
#else
        throw std::runtime_error("leafblower: dpotrs failed");
#endif
    }
}

void qr_inplace(double* A, int rows, int cols, bool form_q)
{
    std::vector<double> tau(cols), work(64 * static_cast<size_t>(cols));
    const int lwork = static_cast<int>(work.size());
    int info = 0;   // nonzero only for an invalid argument
    F77_CALL(dgeqrf)(&rows, &cols, A, &rows, tau.data(), work.data(), &lwork, &info);
    if (form_q)
        F77_CALL(dorgqr)(&rows, &cols, &cols, A, &rows, tau.data(), work.data(), &lwork, &info);
    else
        for (int j = 0; j < cols; ++j)
            std::fill(A + static_cast<size_t>(j) * rows + j + 1, A + static_cast<size_t>(j + 1) * rows, 0.0);
}

} // namespace lbw
