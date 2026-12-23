#pragma once
#include "lbw_config.h"
#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>

#if LBW_HAS_GLIBC_MVEC
#  include <immintrin.h>
extern "C" __m256d _ZGVdN4v_exp(__m256d) __attribute__((target("avx2")));
extern "C" __m256d _ZGVdN4v_log(__m256d) __attribute__((target("avx2")));
#endif

namespace lbw {

// Compute out[i] = exp(scale * u[i]) for i in [0, n).
// With glibc libmvec: 4 doubles/cycle via AVX2 _ZGVdN4v_exp.
// Otherwise: scalar std::exp.
inline void bulk_scaled_exp(double scale,
                             const double* __restrict__ u,
                             double*       __restrict__ out,
                             int n) {
#if LBW_HAS_GLIBC_MVEC
    const __m256d vs = _mm256_set1_pd(scale);
    int i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256d vu = _mm256_loadu_pd(u + i);
        __m256d res = _ZGVdN4v_exp(_mm256_mul_pd(vs, vu));
        _mm256_storeu_pd(out + i, res);
    }
    for (; i < n; ++i) out[i] = std::exp(scale * u[i]);
#else
    for (int i = 0; i < n; ++i) out[i] = std::exp(scale * u[i]);
#endif
}

// bulk_log: out[i] = log(in[i]) for i in [0, n). in[i] must be > 0.
// Guard: non-positive values are clamped to 1e-300 floor (log(1e-300) ≈ -690,
// finite) to prevent NaN/-Inf from propagating into convergence logic.
// CR-D3 (j7x8.3): NOT __restrict__ — compute_weight_kl (calib_dispatch.hpp) calls
// this in-place as bulk_log(ratio_buf, ratio_buf, n). The map is per-element
// (out[i] = log(clamp(in[i])), same index, idempotent clamp) so aliasing is
// functionally safe, but __restrict__ made it formal UB. Removing it is free: the
// SIMD log dominates and the distinct-buffer oris callsites are unaffected.
inline void bulk_log(const double* in,
                     double*       out,
                     int n) {
#if LBW_HAS_GLIBC_MVEC
    // MVEC path: pre-scan scalar to clamp non-positives before SIMD log.
    // Avoid a separate clamped copy — write clamped values into out[], then
    // log in-place via the scalar tail. For the SIMD body, any non-positive
    // input would produce -Inf from _ZGVdN4v_log; scalar pre-scan avoids it.
    for (int i = 0; i < n; ++i) {
        out[i] = (in[i] > 0.0) ? in[i] : 1e-300;
    }
    int i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256d v = _mm256_loadu_pd(out + i);
        _mm256_storeu_pd(out + i, _ZGVdN4v_log(v));
    }
    for (; i < n; ++i) out[i] = std::log(in[i] > 0.0 ? in[i] : 1e-300);
#else
    for (int i = 0; i < n; ++i) out[i] = std::log(in[i] > 0.0 ? in[i] : 1e-300);
#endif
}

// bulk_exp_clipped: out[i] = exp(min(in[i], clip)) for i in [0, n), clip <= 700 (exp(700) < DBL_MAX).
// Low values: a clip below 700 is also a floor, exp(-clip). Clip 700 has no floor: every value
// down to the smallest double is exact, and -Inf gives 0. Then in and out must not overlap.
inline void bulk_exp_clipped(const double* __restrict__ in,
                              double*       __restrict__ out,
                              int n, double clip) {
#if LBW_HAS_GLIBC_MVEC
    const __m256d vclip  = _mm256_set1_pd(clip);
    const __m256d vnclip = _mm256_set1_pd(-clip);
    int i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256d v = _mm256_loadu_pd(in + i);
        v = _mm256_min_pd(_mm256_max_pd(v, vnclip), vclip);
        _mm256_storeu_pd(out + i, _ZGVdN4v_exp(v));
    }
    for (; i < n; ++i) out[i] = std::exp(std::clamp(in[i], -clip, clip));
#else
    for (int i = 0; i < n; ++i) out[i] = std::exp(std::clamp(in[i], -clip, clip));
#endif
    if (clip < 700.0) return;
    // The clamp above keeps -Inf (FE_INVALID) and the slow range from the vector exp, so it gives
    // exp(-700) for lower values. The scalar exp corrects these: it is accurate for subnormal
    // results and takes -Inf without a flag. Do not vectorize the second loop.
    bool low = false;
#pragma omp simd reduction(||:low)
    for (int i = 0; i < n; ++i) low = low || in[i] < -700.0;
    if (!low) return;
    for (int i = 0; i < n; ++i)
        if (in[i] < -700.0) out[i] = std::exp(in[i]);
}

/// log(T / S) without cancellation near 1 and without overflow.
inline double log_ratio(double T, double S) noexcept {
    const double r = T / S;
    return std::fabs(r - 1.0) < 0.5 ? std::log1p((T - S) / S)
         : r > 0.0 && r <= DBL_MAX  ? std::log(r) : std::log(T) - std::log(S);
}

/// (exp(v) - 1 - v) / v^2 by its series, for |v| < 0.5, where the subtractions cancel.
inline double exp_series2(double v) noexcept {
    double q = 0.0;
    for (int i = 15; i >= 2; i--) q = (1.0 + q * v) / i;
    return q;
}

// Compensated sum; the error of each addition is exact for terms of any sign or size.
struct NeumaierSum {
    double s = 0.0, c = 0.0;
    void add(double x) noexcept {
        const double t = s + x, z = t - s;
        c += (s - (t - z)) + (x - z);
        s = t;
    }
    double value() const noexcept { return s + c; }
};

// Scale w (finite, >= 0, at least one > 0; validation owns that) in place to
// sum n. Scale-free: the result for c*w equals the result for w bit for bit
// when c*w is exact (c a power of two). Exact power-of-two prescale, Neumaier
// sum of exact terms; row i is one rounding of w_i times the computed factor
// f = r * 2^E; a positive w_i stays positive (GH1-F16).
inline void normalize_to_sum_n(double* w, int n) noexcept {
    double m = 0.0;
    for (int i = 0; i < n; ++i) m = std::max(m, w[i]);
    if (!(m > 0.0)) return;
    int e;
    (void)std::frexp(m, &e);                    // m = f * 2^e, f in [0.5, 1)
    NeumaierSum sum;                            // of w_i * 2^-e
    for (int i = 0; i < n; ++i) sum.add(std::ldexp(w[i], -e));
    const double s = sum.value();               // s in [0.5, n]: n / s cannot overflow
    int k;
    double r = std::frexp(static_cast<double>(n) / s, &k);   // n / s = r * 2^k
    // Snap a factor within 4 eps of a power of two to it, so input already on
    // the n scale (up to a power of two) keeps its bits.
    if (r - 0.5 <= 2.0 * DBL_EPSILON) r = 0.5;
    else if (1.0 - r <= 4.0 * DBL_EPSILON) r = 1.0;
    const int E = k - e;
    if ((r == 0.5 && E == 1) || (r == 1.0 && E == 0)) return;
    // R = r * 2^b is normal and finite; a row shifts by E - b only when m >= 2^1022 or
    // m < 2^(k - 1024), and that shift is exact for every row that can round above 0.
    const int b = std::min(std::max(E, -1021), 1023);
    const double R = std::ldexp(r, b);
    const int sh = E - b;
    for (int i = 0; i < n; ++i) {
        const double v = (sh == 0 ? w[i] : std::ldexp(w[i], sh)) * R;
        w[i] = (v == 0.0 && w[i] > 0.0) ? std::numeric_limits<double>::denorm_min() : v;
    }
}

} // namespace lbw
