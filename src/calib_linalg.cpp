#include "calib_linalg.hpp"
#include "leafblower.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

#ifndef LBW_NO_R
#  include <R_ext/BLAS.h>
#  include <R_ext/Error.h>
#  include <R_ext/Lapack.h>
#  include <R_ext/RS.h>   // F77_CALL
#  ifndef FCONE
#    define FCONE
#  endif
#else
// System LAPACK declarations for Python build
extern "C" {
    void dsyrk_(const char* uplo, const char* trans, const int* n, const int* k, const double* alpha, const double* A,
                const int* lda, const double* beta, double* C, const int* ldc);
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

MarginGroups::MarginGroups(const CellTable& ct, int K, const int* cat_counts) : ct_(&ct), K_(K), off_(K + 1, 0)
{
    constexpr int kBin = 20;  // work per bin besides its row of table_, in entries of such a row (measured)
    const int M = ct.M_cell;
    // A margin joins the group while the work for the joint bins is small next to a pass over the cells.
    auto joins = [&](int k, int bins) {
        return k < K && int64_t{bins} * (cat_counts[k] + ct.has_na[k]) * (n_cats_ - off_[k + 1] + K - k + kBin) <= 2 * int64_t{M};
    };
    for (int k = 0; k < K; k++) off_[k + 1] = off_[k] + cat_counts[k];
    n_cats_ = off_[K];
    for (int k = 0; k < K;) {
        Group g{k, k, 1, n_bins_, std::vector<int>(M, 0), {}};
        do {
            const int na = ct.has_na[k], *cat = ct.g_per_cell[k].data();
            for (int c = 0; c < M; c++) g.code[c] += g.bins * (cat[c] + na);
            g.bins *= cat_counts[k] + na;
            k++;
        } while (joins(k, g.bins));
        g.last = k;
        for (int u = 0; u < g.bins; u++) for (int i = g.first, rest = u; i < g.last; i++) {
            const int na = ct.has_na[i], size = cat_counts[i] + na, j = rest % size - na;
            g.row.push_back(j < 0 ? n_cats_ + i : off_[i] + j);
            rest /= size;
        }
        n_bins_ += g.bins;
        groups_.push_back(std::move(g));
    }
}

void MarginGroups::sums(const double* x, double* S, double* na)
{
    constexpr int kLanes = 8;  // neighbour cells are often in the same bin: each addition would wait for the last one
    const int M = ct_->M_cell;
    bins_.assign(static_cast<size_t>(kLanes) * n_bins_, 0.0);
    std::fill(S, S + n_cats_, 0.0);
    std::fill(na, na + K_, 0.0);
    for (const Group& g : groups_) {
        double* b = bins_.data() + kLanes * static_cast<size_t>(g.start);
        const int* code = g.code.data();
        int c = 0;
        for (; c + kLanes <= M; c += kLanes) for (int l = 0; l < kLanes; l++) b[kLanes * code[c + l] + l] += x[c + l];
        for (; c < M; c++) b[kLanes * code[c]] += x[c];
        const int* row = g.row.data();
        for (int u = 0; u < g.bins; u++) {
            const double v = std::accumulate(b + kLanes * u, b + kLanes * (u + 1), 0.0);
            for (int i = g.first; i < g.last; i++, row++) *(*row < n_cats_ ? S + *row : na + (*row - n_cats_)) += v;
        }
    }
}

void MarginGroups::spread(double c0, const double* a, double* v)
{
    constexpr int kBlock = 1024;  // a block of v stays in the L1 cache
    const int M = ct_->M_cell;
    bins_.assign(n_bins_, 0.0);
    for (const Group& g : groups_) {
        const int* row = g.row.data();
        for (int u = 0; u < g.bins; u++)
            for (int i = g.first; i < g.last; i++, row++) bins_[g.start + u] += *row < n_cats_ ? a[*row] : 0.0;
    }
    std::fill(v, v + M, c0);
    for (int first = 0; first < M; first += kBlock) for (const Group& g : groups_) {
        const double* b = bins_.data() + g.start;
        const int* code = g.code.data();
        for (int c = first, end = std::min(M, first + kBlock); c < end; c++) v[c] += b[code[c]];
    }
}

int MarginGroups::normal_equations(const double* D, double* N, size_t nn, double* e)
{
    if (nn > static_cast<size_t>(kNCatsTotalMax) + 1) return RK_ERR_BADARG;
    std::fill(N, N + nn * nn, 0.0);
    std::fill(e, e + n_cats_ + K_, 0.0);
    use_.resize(ct_->M_cell);  // without a branch: which cells are left out is hard to predict
    int used = 0;
    for (int c = 0; c < ct_->M_cell; c++) { use_[used] = c; used += !(D[c] <= 0.0); }
    for (const Group& g : groups_) {
        // Row u of table_: the sums of D over the cells of bin u in each category of each later margin, after a place
        // for its missing rows (category -1). The last group has only the sum over the bin.
        const int later = K_ - g.last, width = std::max(1, n_cats_ - off_[g.last] + later);
        table_.assign(static_cast<size_t>(g.bins) * width, 0.0);
        const int *use = use_.data(), *code = g.code.data();
        auto place = [&](int k) { return 1 + off_[k] - off_[g.last] + k - g.last; };
        for (int k0 = g.last; k0 < K_; k0 += kPass) {
            const int m = std::min(kPass, K_ - k0);
            const int* cat[kPass];
            double* t[kPass];
            for (int i = 0; i < m; i++) { cat[i] = ct_->g_per_cell[k0 + i].data(); t[i] = table_.data() + place(k0 + i); }
            with_width(m, [&](auto n) {
                for (int z = 0; z < used; z++) {
                    const int c = use[z];
                    const double d = D[c];
                    const ptrdiff_t u = static_cast<ptrdiff_t>(code[c]) * width;  // signed: a missing category is -1
                    for (int i = 0; i < n; i++) t[i][u + cat[i][c]] += d;
                }
            });
        }
        if (later == 0) for (int z = 0; z < used; z++) table_[code[use[z]]] += D[use[z]];
        const int size = g.last - g.first, first = later ? off_[g.last + 1] - off_[g.last] + 1 : 1;
        for (int u = 0; u < g.bins; u++) {
            const double* t = table_.data() + static_cast<size_t>(u) * width;
            const int* row = g.row.data() + static_cast<size_t>(u) * size;
            const double all = std::accumulate(t, t + first, 0.0);
            for (int i = 0; i < size; i++) {
                e[row[i]] += all;
                if (row[i] >= n_cats_) continue;
                double* Ni = N + row[i] * nn;
                for (int j = i; j < size; j++) if (row[j] < n_cats_) Ni[row[j]] += all;
                for (int k = g.last; k < K_; k++) {
                    const int to = place(k) - off_[k];
                    for (int b = off_[k]; b < off_[k + 1]; b++) Ni[b] += t[to + b];
                }
            }
        }
    }
    // Every pair of categories was added one time, in the row-major upper triangle. dpotrf and dpotrs read one
    // triangle, so callers may use either.
    for (size_t i = 0; i < nn; i++)
        for (size_t j = i + 1; j < nn; j++) N[j * nn + i] = N[i * nn + j];
    return RK_OK;
}

// ─────────────────────────────────────────────────────────────────────────────
// G1: LAPACK Cholesky factor + solve.
//
// Replaces the prior O(n^3) scalar LDLT with BLAS-3 dpotrf/dpotrs.
//
// Storage convention:
//   The matrix A is symmetric and is written full by MarginGroups::normal_equations.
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
//   front using a single bump derived from the same gamma/xi scale. We do not
//   retry dpotrf on info>0: dpotrf overwrites the lower triangle in place, so a
//   retry would need a full copy. Instead we pre-bump aggressively
//   (sqrt(eps_machine) * (gamma+beta2)) which is safe relative to numerical
//   noise yet small enough to preserve solution accuracy. Truly indefinite
//   inputs return RK_ERR_BADARG and the caller falls back to its error path.
// ─────────────────────────────────────────────────────────────────────────────
int cholesky_factor_inplace(double* A, size_t n)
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
    // solution beyond solver tolerances.
    const double sqrt_eps = std::sqrt(std::numeric_limits<double>::epsilon());
    const double bump = sqrt_eps * (gamma + beta2);
    for (size_t i = 0; i < n; ++i) A[i * n + i] += bump;

    char uplo = 'L';
    int n_int = static_cast<int>(n);
    int info = 0;

    F77_CALL(dpotrf)(&uplo, &n_int, A, &n_int, &info FCONE);

    if (info != 0) return RK_ERR_BADARG;
    return RK_OK;
}

// The first p rows and columns are a diagonal matrix: their part of the factor is a division, without cubic work.
static int cholesky_factor_upper(double* A, size_t n, size_t p)
{
    for (size_t i = 0; i < p; i++) {
        double* Ai = A + i * n;
        if (!(Ai[i] > 0.0)) return RK_ERR_BADARG;
        const double root = std::sqrt(Ai[i]);
        Ai[i] = root;
        for (size_t j = p; j < n; j++) Ai[j] /= root;
    }
    if (p == n) return RK_OK;
    char uplo = 'L', trans = 'N';  // column-major lower is row-major upper
    int lda = static_cast<int>(n), done = static_cast<int>(p), rest = lda - done, info = 0;
    const double minus = -1.0, one = 1.0;
    double* R = A + p * n + p;
    F77_CALL(dsyrk)(&uplo, &trans, &rest, &done, &minus, A + p, &lda, &one, R, &lda FCONE FCONE);
    F77_CALL(dpotrf)(&uplo, &rest, R, &lda, &info FCONE);
    return info == 0 ? RK_OK : RK_ERR_BADARG;
}

int cholesky_factor_shifted(double* A, size_t n)
{
    std::vector<double> diag(n);
    for (size_t i = 0; i < n; i++) {  // dpotrf leaves the other triangle alone: it keeps A for a retry
        diag[i] = A[i * n + i];
        for (size_t j = 0; j < i; j++) A[i * n + j] = A[j * n + i];
    }
    // The categories of one margin exclude each other, so the block of the first margin is often diagonal.
    size_t p = 0;
    while (p < n && std::all_of(A + p * n, A + p * n + p, [](double x) { return x == 0.0; })) p++;
    if (p < 64) p = 0;  // dpotrf is as fast then
    for (double shift = 0.0; cholesky_factor_upper(A, n, p) != RK_OK;) {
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
