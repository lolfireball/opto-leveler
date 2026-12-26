// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

// Two doubles (left, right) processed as one SSE2 register on x64, one NEON register on 64-bit ARM
// (added for lolfireball), as two scalars elsewhere.
// Every operation is the IEEE operation the scalar code uses (add, mul, div, sqrt are correctly
// rounded in both forms), so each lane is bit-identical to the scalar expression written in the
// same order. Never let the compiler contract a * b + c into FMA here (no /fp:fast, -ffast-math).

#if defined(_M_X64) || defined(__x86_64__)
#include <emmintrin.h>
#define ANALOG_DOUBLE_PAIR_SSE2 1
#elif defined(__aarch64__)
#include <arm_neon.h>
#define ANALOG_DOUBLE_PAIR_NEON 1
#endif

namespace analog::math {

#if defined(ANALOG_DOUBLE_PAIR_SSE2)

struct DoublePair {
    __m128d v;
};

inline DoublePair pairOf(double left, double right) noexcept { return {_mm_set_pd(right, left)}; }
inline DoublePair splat(double value) noexcept { return {_mm_set1_pd(value)}; }
inline double leftOf(DoublePair a) noexcept { return _mm_cvtsd_f64(a.v); }
inline double rightOf(DoublePair a) noexcept { return _mm_cvtsd_f64(_mm_unpackhi_pd(a.v, a.v)); }

inline DoublePair operator+(DoublePair a, DoublePair b) noexcept { return {_mm_add_pd(a.v, b.v)}; }
inline DoublePair operator-(DoublePair a, DoublePair b) noexcept { return {_mm_sub_pd(a.v, b.v)}; }
inline DoublePair operator*(DoublePair a, DoublePair b) noexcept { return {_mm_mul_pd(a.v, b.v)}; }
inline DoublePair operator/(DoublePair a, DoublePair b) noexcept { return {_mm_div_pd(a.v, b.v)}; }
inline DoublePair sqrt(DoublePair a) noexcept { return {_mm_sqrt_pd(a.v)}; }
inline DoublePair abs(DoublePair a) noexcept { return {_mm_andnot_pd(_mm_set1_pd(-0.0), a.v)}; }

// Lane masks: all bits set where true.
struct PairMask {
    __m128d v;
};
inline PairMask operator<(DoublePair a, DoublePair b) noexcept { return {_mm_cmplt_pd(a.v, b.v)}; }
inline PairMask operator>(DoublePair a, DoublePair b) noexcept { return {_mm_cmpgt_pd(a.v, b.v)}; }
inline PairMask operator<=(DoublePair a, DoublePair b) noexcept { return {_mm_cmple_pd(a.v, b.v)}; }
inline PairMask operator&(PairMask a, PairMask b) noexcept { return {_mm_and_pd(a.v, b.v)}; }
inline PairMask operator|(PairMask a, PairMask b) noexcept { return {_mm_or_pd(a.v, b.v)}; }
inline PairMask operator~(PairMask a) noexcept {
    return {_mm_xor_pd(a.v, _mm_castsi128_pd(_mm_set1_epi32(-1)))};
}
// Bit 0 = left lane, bit 1 = right lane.
inline int bitsOf(PairMask m) noexcept { return _mm_movemask_pd(m.v); }
inline PairMask maskOf(int bits) noexcept {
    return {_mm_castsi128_pd(_mm_set_epi64x((bits & 2) ? -1 : 0, (bits & 1) ? -1 : 0))};
}
// m ? a : b per lane.
inline DoublePair select(PairMask m, DoublePair a, DoublePair b) noexcept {
    return {_mm_or_pd(_mm_and_pd(m.v, a.v), _mm_andnot_pd(m.v, b.v))};
}

#elif defined(ANALOG_DOUBLE_PAIR_NEON) // lolfireball: one NEON register on 64-bit ARM

struct DoublePair {
    float64x2_t v;
};

inline DoublePair pairOf(double left, double right) noexcept {
    return {vcombine_f64(vdup_n_f64(left), vdup_n_f64(right))};
}
inline DoublePair splat(double value) noexcept { return {vdupq_n_f64(value)}; }
inline double leftOf(DoublePair a) noexcept { return vgetq_lane_f64(a.v, 0); }
inline double rightOf(DoublePair a) noexcept { return vgetq_lane_f64(a.v, 1); }

inline DoublePair operator+(DoublePair a, DoublePair b) noexcept { return {vaddq_f64(a.v, b.v)}; }
inline DoublePair operator-(DoublePair a, DoublePair b) noexcept { return {vsubq_f64(a.v, b.v)}; }
inline DoublePair operator*(DoublePair a, DoublePair b) noexcept { return {vmulq_f64(a.v, b.v)}; }
inline DoublePair operator/(DoublePair a, DoublePair b) noexcept { return {vdivq_f64(a.v, b.v)}; }
inline DoublePair sqrt(DoublePair a) noexcept { return {vsqrtq_f64(a.v)}; }
inline DoublePair abs(DoublePair a) noexcept { return {vabsq_f64(a.v)}; }

// Lane masks: all bits set where true.
struct PairMask {
    uint64x2_t v;
};
inline PairMask operator<(DoublePair a, DoublePair b) noexcept { return {vcltq_f64(a.v, b.v)}; }
inline PairMask operator>(DoublePair a, DoublePair b) noexcept { return {vcgtq_f64(a.v, b.v)}; }
inline PairMask operator<=(DoublePair a, DoublePair b) noexcept { return {vcleq_f64(a.v, b.v)}; }
inline PairMask operator&(PairMask a, PairMask b) noexcept { return {vandq_u64(a.v, b.v)}; }
inline PairMask operator|(PairMask a, PairMask b) noexcept { return {vorrq_u64(a.v, b.v)}; }
inline PairMask operator~(PairMask a) noexcept {
    return {vreinterpretq_u64_u32(vmvnq_u32(vreinterpretq_u32_u64(a.v)))};
}
// Bit 0 = left lane, bit 1 = right lane.
inline int bitsOf(PairMask m) noexcept {
    const std::uint64_t lanes = vget_lane_u64(vreinterpret_u64_u32(vmovn_u64(m.v)), 0);
    return static_cast<int>((lanes & 1) | ((lanes >> 62) & 2));
}
inline PairMask maskOf(int bits) noexcept {
    return {vcombine_u64(vdup_n_u64((bits & 1) ? ~std::uint64_t{0} : 0),
                         vdup_n_u64((bits & 2) ? ~std::uint64_t{0} : 0))};
}
// m ? a : b per lane.
inline DoublePair select(PairMask m, DoublePair a, DoublePair b) noexcept {
    return {vbslq_f64(m.v, a.v, b.v)};
}

#else

struct DoublePair {
    double l;
    double r;
};

inline DoublePair pairOf(double left, double right) noexcept { return {left, right}; }
inline DoublePair splat(double value) noexcept { return {value, value}; }
inline double leftOf(DoublePair a) noexcept { return a.l; }
inline double rightOf(DoublePair a) noexcept { return a.r; }

inline DoublePair operator+(DoublePair a, DoublePair b) noexcept { return {a.l + b.l, a.r + b.r}; }
inline DoublePair operator-(DoublePair a, DoublePair b) noexcept { return {a.l - b.l, a.r - b.r}; }
inline DoublePair operator*(DoublePair a, DoublePair b) noexcept { return {a.l * b.l, a.r * b.r}; }
inline DoublePair operator/(DoublePair a, DoublePair b) noexcept { return {a.l / b.l, a.r / b.r}; }
inline DoublePair sqrt(DoublePair a) noexcept { return {std::sqrt(a.l), std::sqrt(a.r)}; }
inline DoublePair abs(DoublePair a) noexcept { return {std::abs(a.l), std::abs(a.r)}; }

struct PairMask {
    bool l;
    bool r;
};
inline PairMask operator<(DoublePair a, DoublePair b) noexcept { return {a.l < b.l, a.r < b.r}; }
inline PairMask operator>(DoublePair a, DoublePair b) noexcept { return {a.l > b.l, a.r > b.r}; }
inline PairMask operator<=(DoublePair a, DoublePair b) noexcept { return {a.l <= b.l, a.r <= b.r}; }
inline PairMask operator&(PairMask a, PairMask b) noexcept { return {a.l && b.l, a.r && b.r}; }
inline PairMask operator|(PairMask a, PairMask b) noexcept { return {a.l || b.l, a.r || b.r}; }
inline PairMask operator~(PairMask a) noexcept { return {!a.l, !a.r}; }
inline int bitsOf(PairMask m) noexcept { return (m.l ? 1 : 0) | (m.r ? 2 : 0); }
inline PairMask maskOf(int bits) noexcept { return {(bits & 1) != 0, (bits & 2) != 0}; }
inline DoublePair select(PairMask m, DoublePair a, DoublePair b) noexcept {
    return {m.l ? a.l : b.l, m.r ? a.r : b.r};
}

#endif

// std::clamp(v, lo, hi) exactly: v < lo ? lo : (hi < v ? hi : v).
inline DoublePair clampPair(DoublePair v, DoublePair lo, DoublePair hi) noexcept {
    return select(v < lo, lo, select(hi < v, hi, v));
}
// std::max(a, b) exactly: a < b ? b : a.
inline DoublePair maxPair(DoublePair a, DoublePair b) noexcept { return select(a < b, b, a); }
// std::min(a, b) exactly: b < a ? b : a.
inline DoublePair minPair(DoublePair a, DoublePair b) noexcept { return select(b < a, b, a); }

// lolfireball: both lanes equal.
inline bool operator==(DoublePair a, DoublePair b) noexcept {
    return leftOf(a) == leftOf(b) && rightOf(a) == rightOf(b);
}

// lolfireball: v held within +-limit, for limit >= 0.
inline DoublePair within(DoublePair v, DoublePair limit) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vmaxnmq_f64(vminnmq_f64(v.v, limit.v), vnegq_f64(limit.v))};
#else
    return clampPair(v, splat(0.0) - limit, limit);
#endif
}

// lolfireball: the larger value per lane, a NaN if there is one.
inline DoublePair largerOf(DoublePair a, DoublePair b) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vmaxq_f64(a.v, b.v)};
#else
    return select(a <= b, b, a + (b - b)); // b - b is 0, or a NaN if b is one
#endif
}

// lolfireball: the larger magnitude of the two lanes, or of all lanes.
inline double loudestOf(DoublePair v) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return vmaxnmvq_f64(vabsq_f64(v.v));
#else
    const DoublePair size = abs(v);
    return leftOf(size) < rightOf(size) ? rightOf(size) : leftOf(size);
#endif
}
template <typename... Pairs>
inline double loudestOfAll(DoublePair first, Pairs... others) noexcept {
    DoublePair loudest = abs(first);
    ((loudest = largerOf(loudest, abs(others))), ...);
    return loudestOf(loudest);
}

// lolfireball: two doubles from memory, and the left or the right lanes of two pairs.
inline DoublePair loadPair(const double *from) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vld1q_f64(from)};
#else
    return pairOf(from[0], from[1]);
#endif
}
inline DoublePair leftsOf(DoublePair a, DoublePair b) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vzip1q_f64(a.v, b.v)};
#else
    return pairOf(leftOf(a), leftOf(b));
#endif
}
inline DoublePair rightsOf(DoublePair a, DoublePair b) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vzip2q_f64(a.v, b.v)};
#else
    return pairOf(rightOf(a), rightOf(b));
#endif
}

// lolfireball: a times one lane of b. Two constants in one register save a read each.
inline DoublePair byLeft(DoublePair a, DoublePair b) noexcept { return a * splat(leftOf(b)); }
inline DoublePair byRight(DoublePair a, DoublePair b) noexcept { return a * splat(rightOf(b)); }

// lolfireball: one Newton step from an estimate towards 1 / a. The relative error is squared.
inline DoublePair closerInverse(DoublePair a, DoublePair estimate) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vmulq_f64(estimate.v, vrecpsq_f64(a.v, estimate.v))};
#else
    return estimate * (splat(2.0) - a * estimate);
#endif
}

// lolfireball: the whole number at or below a, for a >= 0; last if that is more, any index if a is no
// number.
template <std::uint32_t last> inline std::uint32_t wholeUpTo(double a) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    const std::uint64_t whole = vcvtd_u64_f64(a); // huge values stay huge
    return static_cast<std::uint32_t>(whole < last ? whole : last);
#else
    return a < static_cast<double>(last) ? static_cast<std::uint32_t>(a) : last;
#endif
}

// lolfireball: one frame of samples: left, right.
inline DoublePair loadFrame(const float *frame) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vcvt_f64_f32(vld1_f32(frame))};
#else
    return pairOf(static_cast<double>(frame[0]), static_cast<double>(frame[1]));
#endif
}
inline void storeFrame(float *frame, DoublePair value) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    vst1_f32(frame, vcvt_f32_f64(value.v));
#else
    frame[0] = static_cast<float>(leftOf(value));
    frame[1] = static_cast<float>(rightOf(value));
#endif
}

} // namespace analog::math
