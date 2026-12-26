// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
#pragma once

#include <array>
#include <cstddef>

// Spec §3 "Parameter IDs". OPTO LEVELER: without ClouDSP's HF side-chain control, which stays flat.
namespace analog::la_aa {

enum Parameter : std::size_t { peakReduction, gain, mode, parameterCount };

struct ParameterInfo {
    double minimum;
    double maximum;
    double defaultValue;
};

// Peak reduction and gain as dial positions 0..100, mode 0 (Compress) or 1 (Limit). The initial
// values give no reduction and a gain of 4.6 dB at 1 kHz; unity gain is near GAIN 20.
inline constexpr std::array<ParameterInfo, parameterCount> parameterInfo{{
    {0.0, 100.0, 0.0},
    {0.0, 100.0, 28.0},
    {0.0, 1.0, 0.0},
}};

} // namespace analog::la_aa
