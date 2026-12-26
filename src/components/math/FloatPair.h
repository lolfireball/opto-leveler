#pragma once

// lolfireball: two floats (left, right) in half a NEON register on 64-bit ARM, as two scalars
// elsewhere. For numbers that need not be exact, like a solver's first guess: a small core does twice
// as many of these at a time as of DoublePair.

#include "components/math/DoublePair.h"

#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace analog::math {

#if defined(ANALOG_DOUBLE_PAIR_NEON)

struct FloatPair {
    float32x2_t v;
};
struct IntPair {
    int32x2_t v;
};

inline FloatPair splat(float value) noexcept { return {vdup_n_f32(value)}; }
inline FloatPair operator+(FloatPair a, FloatPair b) noexcept { return {vadd_f32(a.v, b.v)}; }
inline FloatPair operator-(FloatPair a, FloatPair b) noexcept { return {vsub_f32(a.v, b.v)}; }
inline FloatPair operator*(FloatPair a, FloatPair b) noexcept { return {vmul_f32(a.v, b.v)}; }

// The nearest floats, and back without loss.
inline FloatPair narrow(DoublePair a) noexcept { return {vcvt_f32_f64(a.v)}; }
inline DoublePair widen(FloatPair a) noexcept { return {vcvt_f64_f32(a.v)}; }

// Two neighbours in memory for each lane: all first ones, all second ones.
struct FloatColumns {
    FloatPair first, second;
};
inline FloatColumns loadColumns(const float *left, const float *right) noexcept {
    const float32x2_t l = vld1_f32(left);
    const float32x2_t r = vld1_f32(right);
    return {{vzip1_f32(l, r)}, {vzip2_f32(l, r)}};
}
inline FloatPair loadLanes(const float *left, const float *right) noexcept {
    return {vld1_lane_f32(right, vld1_dup_f32(left), 1)};
}

#else

struct FloatPair {
    float l;
    float r;
};
struct IntPair {
    std::int32_t l;
    std::int32_t r;
};

inline FloatPair splat(float value) noexcept { return {value, value}; }
inline FloatPair operator+(FloatPair a, FloatPair b) noexcept { return {a.l + b.l, a.r + b.r}; }
inline FloatPair operator-(FloatPair a, FloatPair b) noexcept { return {a.l - b.l, a.r - b.r}; }
inline FloatPair operator*(FloatPair a, FloatPair b) noexcept { return {a.l * b.l, a.r * b.r}; }

inline FloatPair narrow(DoublePair a) noexcept {
    return {static_cast<float>(leftOf(a)), static_cast<float>(rightOf(a))};
}
inline DoublePair widen(FloatPair a) noexcept {
    return pairOf(static_cast<double>(a.l), static_cast<double>(a.r));
}

struct FloatColumns {
    FloatPair first, second;
};
inline FloatColumns loadColumns(const float *left, const float *right) noexcept {
    return {{left[0], right[0]}, {left[1], right[1]}};
}
inline FloatPair loadLanes(const float *left, const float *right) noexcept {
    return {*left, *right};
}

#endif

// The whole number at or below each lane. Beyond +-1e9 and for a NaN it is anything.
inline IntPair wholeOf(FloatPair a) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vcvtm_s32_f32(a.v)};
#else
    const auto whole = [](float x) {
        return x > -1.0e9f && x < 1.0e9f ? static_cast<std::int32_t>(std::floor(x)) : 0;
    };
    return {whole(a.l), whole(a.r)};
#endif
}

// The place of an entry in a table, in bytes, per lane.
struct PairOffset {
    std::size_t left;
    std::size_t right;
};
template <typename T> inline const T *entryAt(const T *table, std::size_t offset) noexcept {
    return reinterpret_cast<const T *>(reinterpret_cast<const char *>(table) + offset);
}

// For a table with an entry of entryBytes for each whole number, at the number wrapped into
// 0..2^bits - 1. So any number gives a valid place: -1 has the last entry.
template <int bits, std::size_t entryBytes> inline PairOffset wrapped(IntPair whole) noexcept {
    constexpr std::size_t mask = (std::size_t{1} << bits) - 1;
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    const std::uint64_t both = vget_lane_u64(vreinterpret_u64_s32(whole.v), 0);
    return {(both & mask) * entryBytes, ((both >> 32) & mask) * entryBytes};
#else
    return {(static_cast<std::size_t>(whole.l) & mask) * entryBytes,
            (static_cast<std::size_t>(whole.r) & mask) * entryBytes};
#endif
}
// The same for two such tables, one behind the other: the second one where the lane of sign is
// negative. -0 counts as negative.
template <int bits, std::size_t entryBytes>
inline PairOffset wrappedBySign(IntPair whole, FloatPair sign) noexcept {
    static_assert(std::has_single_bit(entryBytes));
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    // Per lane from the top: the sign, the wrapped number, zeros. The zeros count bytes.
    constexpr int entryShift = std::countr_zero(entryBytes);
    constexpr int unused = 31 - bits;
    static_assert(unused >= entryShift);
    const int32x2_t place =
        vsri_n_s32(vreinterpret_s32_f32(sign.v), vshl_n_s32(whole.v, unused + 1), 1);
    const std::uint64_t both = vget_lane_u64(vreinterpret_u64_s32(place), 0);
    return {static_cast<std::uint32_t>(both) >> (unused - entryShift),
            both >> (32 + unused - entryShift)};
#else
    const PairOffset first = wrapped<bits, entryBytes>(whole);
    constexpr std::size_t second = entryBytes << bits;
    return {first.left + (std::signbit(sign.l) ? second : 0),
            first.right + (std::signbit(sign.r) ? second : 0)};
#endif
}

} // namespace analog::math
