// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
#pragma once

#include "components/math/DoublePair.h"
#include "devices/la-aa/LevelingAmpValues.h"

#include <array>
#include <cstddef>

namespace analog::la_aa {

// Spec §4 P1 and S2: the light panel and the cell it shines on.
//   panel volts -> light above a soft threshold -> carriers and two traps
// Both half-cycles light the panel, so the light has a ripple at twice the signal frequency; the
// carriers are slow enough to smooth most of it. They make the conductance, and fill the traps,
// which hand them back: the cell's memory.
//
// lolfireball: the traps are kept as room, the empty share of each, the middle one on the left and
// the slow one on the right. LevelingLoop runs the cell with the constants from here.
class OptoCell {
  public:
    struct State {
        [[nodiscard]] bool operator==(const State &) const = default;

        double carrierSiemens = 0.0;
        analog::math::DoublePair trapRoom = analog::math::splat(1.0);
        // 1 / the divisor of the traps' implicit step, from the last sample.
        analog::math::DoublePair trapScale = analog::math::splat(1.0);
    };

    // sampleRate in [44100, 12288000].
    void prepare(double sampleRate) noexcept;

    // The light law from 0 V to past V0 + 16 s in steps of s / 8, where s is lightKneeVolts, and a
    // straight line behind it. One cubic in the position, which is the panel voltage in steps; its
    // result is what the light adds to the carriers in one sample.
    struct LightCubic {
        double c0, c2, c1, c3; // even and odd powers in one register each
    };
    static constexpr std::size_t lightIntervals = 204;
    static constexpr double stepsPerVolt = 8.0 / values::lightKneeVolts;
    [[nodiscard]] const LightCubic *lightCubics() const noexcept { return light_.data(); }

    // Per sample:
    //   load  = empty + fill carriers
    //   scale = 1 / (1 + load)                                the implicit step's divisor
    //   taken = (room load - empty) scale
    //   room' = room - taken
    //   carriers' = carrierPole (carriers - sum of store taken) + light
    // The divisor grows by less than 1e-5 of itself per sample, so one Newton step from the last
    // scale leaves 1e-10 of what is taken, which is itself below 1e-4.
    struct Rates {
        analog::math::DoublePair empty = analog::math::splat(0.0);
        analog::math::DoublePair fill = analog::math::splat(0.0);
        analog::math::DoublePair store = analog::math::splat(0.0);
        double carrierPole = 0.0;
    };
    [[nodiscard]] const Rates &rates() const noexcept { return rates_; }

    // Conductance for the InputAttenuator; the dark value for a State{}.
    [[nodiscard]] static double siemens(const State &state) noexcept {
        return values::darkSiemens + state.carrierSiemens;
    }

  private:
    void prepareLight(double carriersPerVolt) noexcept;

    std::array<LightCubic, lightIntervals + 1> light_{};
    Rates rates_{};
};

} // namespace analog::la_aa
