// SPDX-License-Identifier: AGPL-3.0-only
//
// Quick checks on a block of samples. The idea and the limits are from ClouDSP's OversampledDevice
// (ASP 1976).
#pragma once

#include <cmath>

#if defined(__aarch64__)
#include <arm_neon.h>
#endif

// The sum of all squares in two blocks. 0 is a sign of silence, but very quiet sound gives it, too; a
// block with a NaN or with something enormous gives no finite number.
inline float powerOf(const float* x, const float* y, int count) noexcept
{
    int i = 0;
    float power = 0.0f;
#if defined(__aarch64__)
    float32x4_t sums[4] = {};
    for (; i + 8 <= count; i += 8)
    {
        const float32x4_t samples[4] = {vld1q_f32(x + i), vld1q_f32(x + i + 4), vld1q_f32(y + i), vld1q_f32(y + i + 4)};
        for (int k = 0; k < 4; ++k) sums[k] = vfmaq_f32(sums[k], samples[k], samples[k]);
    }
    power = vaddvq_f32(vaddq_f32(vaddq_f32(sums[0], sums[1]), vaddq_f32(sums[2], sums[3])));
#endif
    for (; i < count; ++i) power += x[i] * x[i] + y[i] * y[i];
    return power;
}

inline bool isSilent(const float* x, int count) noexcept
{
    for (int i = 0; i < count; ++i)
        if (x[i] != 0.0f) return false;   // NaN too
    return true;
}

// Far above any real audio (+600 dBFS), far below what overflows the oversampling filters.
inline void zeroBrokenSamples(float* x, int count) noexcept
{
    constexpr float limit = 1.0e30f;
    for (int i = 0; i < count; ++i)
        if (!(std::abs(x[i]) <= limit)) x[i] = 0.0f;   // NaN too
}
