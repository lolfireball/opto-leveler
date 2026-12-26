// SPDX-License-Identifier: AGPL-3.0-only
//
// The movement of a VU meter: a sudden 0 VU reads 99 % after 300 ms and swings 1.3 % past it (IEC
// 60268-17). Deflection is linear in level like the scale on the panel: 0 is the left stop, 1 is 0 VU,
// 1.4125 is +3 VU at the right end. The movement is from ClouDSP's VuMeter (ASP LA-AA, ASP 1976).
#pragma once

#include <algorithm>
#include <cmath>

class VuNeedle
{
public:
    static constexpr double kFullDeflection = 1.4125375446227544;   // +3 VU
    static constexpr int kFrames = 64;                              // pictures in vu_needle.png
    static constexpr float kZeroVu = 45.0f / (kFrames - 1);         // the picture of 0 VU

    void prepare(double sampleRate) { sampleSeconds_ = 1.0 / sampleRate; }

    // The needle rests at 0 VU and moves left by the reduction.
    static double forGainReduction(double reductionDb) { return std::pow(10.0, -reductionDb / 20.0); }

    // Output level of the louder side, averaged over 20 ms; 0 dBFS (sine) is +16 dBu in the model.
    // The needle reads 3.5 dB more, as on ASP LA-AA: 0 VU is a sine at -15.5 dBFS (+4) or -9.5 dBFS (+10).
    double forOutput(const float* left, const float* right, int count, double zeroVuDbu)
    {
        if (count < 1) return level_ * scale(zeroVuDbu);
        float sumLeft = 0.0f, sumRight = 0.0f;
        for (int i = 0; i < count; ++i) { sumLeft += std::abs(left[i]); sumRight += std::abs(right[i]); }
        const double now = std::max(sumLeft, sumRight) / count * 1.5707963267948966;   // a sine's average to its peak
        if (std::isfinite(now)) level_ += (1.0 - std::exp(-count * sampleSeconds_ / 0.02)) * (now - level_);
        return level_ * scale(zeroVuDbu);
    }

    // Lets the needle move toward the target for this many samples. Returns the value (0 to 1) of the
    // picture that shows it.
    float follow(double target, int samples)
    {
        target = std::clamp(target, 0.0, 4.0);
        if (std::abs(target - position_) < 1.0e-4 && std::abs(velocity_) < 1.0e-4)
        {
            position_ = target;
            velocity_ = 0.0;
        }
        else
        {
            const double seconds = std::min(samples * sampleSeconds_, 0.25);
            const int steps = std::max(1, (int)std::ceil(seconds / 0.002));
            const double step = seconds / steps;
            for (int i = 0; i < steps; ++i)
            {
                velocity_ += step * kFrequency * (kFrequency * (target - position_) - 2.0 * kDamping * velocity_);
                position_ += step * velocity_;
                if (position_ < 0.0) { position_ = 0.0; velocity_ = 0.0; }
            }
        }
        const double shown = std::min(position_ / kFullDeflection, 1.0);
        return (float)std::lround(shown * (kFrames - 1)) / (float)(kFrames - 1);
    }

private:
    static constexpr double kDamping = 0.81;
    static constexpr double kFrequency = 13.42;   // radians per second

    static double scale(double zeroVuDbu) { return std::pow(10.0, (16.0 + 3.5 - zeroVuDbu) / 20.0); }

    double sampleSeconds_ = 1.0 / 48000.0;
    double position_ = 1.0;
    double velocity_ = 0.0;
    double level_ = 0.0;
};
