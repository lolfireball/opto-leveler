// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
#pragma once

#include "components/math/LinearSystem.h"

namespace analog::la_aa {

// Spec §4 P1: from the PEAK REDUCTION wiper to the light panel.
//   V3 with R31, C8 and R33 -> C9 -> R37 with C12 across it -> node S (R3, C6 + R30)
//   -> V4, a straight line with a stop at each end -> C11 -> panel (R8, panel capacitance)
// The swing limit of V4's plate sets the ceiling on gain reduction. Voltages are deviations from
// idle, so silence gives exactly 0. Not modeled: V4's bias shift, screen sag and grid current.
//
// lolfireball: the HF side-chain control (R37) stays at its flat end, so both sides of the stop are
// constant. Each is one recursion, which LevelingLoop runs.
class SideChainDrive {
  public:
    // sampleRate in [44100, 12288000].
    void prepare(double sampleRate) noexcept;

    // PEAK REDUCTION wiper to V4's plate, without the stop.
    [[nodiscard]] const analog::math::Recursion<4> &plate() const noexcept { return plate_; }
    // V4's plate to the panel.
    [[nodiscard]] const analog::math::Recursion<2> &panel() const noexcept { return panel_; }

  private:
    void preparePlate(double samplePeriod) noexcept;
    void preparePanel(double samplePeriod) noexcept;

    analog::math::Recursion<4> plate_{};
    analog::math::Recursion<2> panel_{};
};

} // namespace analog::la_aa
