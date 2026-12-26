#pragma once

#include "components/math/DoublePair.h"

#include <bit>
#include <cstdint>

namespace analog::math {

// 2^n for the whole number n that is in shifted = n + 1.5 * 2^52, -1000 <= n <= 1000. A NaN gives
// any number.
inline DoublePair powerOfTwo(DoublePair shifted) noexcept {
#if defined(ANALOG_DOUBLE_PAIR_NEON)
    return {vreinterpretq_f64_s64(
        vshlq_n_s64(vaddq_s64(vreinterpretq_s64_f64(shifted.v), vdupq_n_s64(1023)), 52))};
#else
    const auto power = [](double x) {
        return std::bit_cast<double>((std::bit_cast<std::uint64_t>(x) + 1023) << 52);
    };
    return pairOf(power(leftOf(shifted)), power(rightOf(shifted)));
#endif
}

// lolfireball: exp(-a) for a >= 0, two at once and as exact as the library's: within 4e-16 of it,
// relatively, and exactly 1 for 0. Beyond 700 it stays at exp(-700). A NaN stays a NaN.
inline DoublePair fadeOf(DoublePair a) noexcept {
    constexpr double perLog2 = 1.4426950408889634;
    // log(2) in two parts; the first one times a small whole number is exact.
    constexpr double log2High = 6.93147180369123816490e-01;
    constexpr double log2Low = 1.90821492927058770002e-10;
    constexpr double shift = 6755399441055744.0; // 1.5 * 2^52: leaves no bits for a fraction

    // exp(-a) = 2^n exp(x) with x within +-log(2) / 2.
    const DoublePair held = minPair(a, splat(700.0));
    const DoublePair shifted = splat(shift) - held * splat(perLog2);
    const DoublePair n = shifted - splat(shift);
    const DoublePair x = (splat(0.0) - held) - n * splat(log2High) - n * splat(log2Low);

    // The series up to x^13; what is left is below 1e-17.
    const DoublePair x2 = x * x;
    const DoublePair x4 = x2 * x2;
    const auto line = [&x](double constant, double slope) {
        return splat(constant) + splat(slope) * x;
    };
    const DoublePair from0 = line(1.0, 1.0) + x2 * line(1.0 / 2.0, 1.0 / 6.0);
    const DoublePair from4 = line(1.0 / 24.0, 1.0 / 120.0) + x2 * line(1.0 / 720.0, 1.0 / 5040.0);
    const DoublePair from8 =
        line(1.0 / 40320.0, 1.0 / 362880.0) + x2 * line(1.0 / 3628800.0, 1.0 / 39916800.0);
    const DoublePair from12 = line(1.0 / 479001600.0, 1.0 / 6227020800.0);
    return (from0 + x4 * (from4 + x4 * (from8 + x4 * from12))) * powerOfTwo(shifted);
}

} // namespace analog::math
