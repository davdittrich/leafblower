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

// bulk_log: out[i] = log(in[i]) for i in [0, n). in[i] must be > 0.
// Guard: non-positive values are clamped to 1e-300 floor (log(1e-300) ≈ -690,
// finite) to prevent NaN/-Inf from propagating into convergence logic.
// in and out may be the same buffer.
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

/// Compensated sum of term(0), ..., term(n - 1): a NeumaierSum for each of 8 lanes, which the CPU adds at the same time.
template <class F>
inline double neumaier_sum(int n, F term) noexcept {
    constexpr int kLanes = 8;
    double s[kLanes] = {}, c[kLanes] = {};
    int i = 0;
    for (; i + kLanes <= n; i += kLanes) {
#pragma omp simd
        for (int l = 0; l < kLanes; ++l) {
            const double x = term(i + l), t = s[l] + x, z = t - s[l];
            c[l] += (s[l] - (t - z)) + (x - z);
            s[l] = t;
        }
    }
    NeumaierSum sum;
    for (int l = 0; l < kLanes; ++l) { sum.add(s[l]); sum.add(c[l]); }
    for (; i < n; ++i) sum.add(term(i));
    return sum.value();
}

// Scale w (finite, >= 0, at least one > 0; validation owns that) in place to
// sum n. Scale-free: the result for c*w equals the result for w bit for bit
// when c*w is exact (c a power of two). Exact power-of-two prescale, Neumaier
// sum of exact terms; row i is one rounding of w_i times the computed factor
// f = r * 2^E; a positive w_i stays positive (GH1-F16).
inline void normalize_to_sum_n(double* w, int n) noexcept {
    double m = 0.0;
#pragma omp simd reduction(max:m)
    for (int i = 0; i < n; ++i) m = std::max(m, w[i]);
    if (!(m > 0.0)) return;
    int e;
    (void)std::frexp(m, &e);                    // m = f * 2^e, f in [0.5, 1)
    const double f1 = std::ldexp(1.0, -(e / 2)), f2 = std::ldexp(1.0, e / 2 - e);  // 2^-e can overflow
    const double s = neumaier_sum(n, [=](int i) { return w[i] * f1 * f2; });  // in [0.5, n]: n / s cannot overflow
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
    const auto scaled = [R](double from, double x) {
        const double v = x * R;
        return (v == 0.0 && from > 0.0) ? std::numeric_limits<double>::denorm_min() : v;
    };
    if (sh != 0) {
        for (int i = 0; i < n; ++i) w[i] = scaled(w[i], std::ldexp(w[i], sh));
        return;
    }
#pragma omp simd
    for (int i = 0; i < n; ++i) w[i] = scaled(w[i], w[i]);
}

} // namespace lbw
