// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
#pragma once

#include "devices/la-aa/LevelingAmpValues.h"

namespace analog::la_aa {

// Spec §4 S1 and S2 as one network, because the cell loads the transformer:
//   generator, T1, R5 -> node A -> R6 -> node B (R2) -> R7 -> node C (R1, cell)
// Solved once per sample without delay. The conductance of the cell is the caller's.
//
// lolfireball: the inductance and the winding capacitance need one memory each, as volts at node A,
// and every node is node A's open voltage times a straight line in nodeOhms:
//   open      = inputGain line + magnetizing + winding
//   nodeOhms  = 1 / (nodeSiemens + cellSiemens)
//   secondary = open (secondaryFixed + secondaryPerOhm nodeOhms), the same for tap and cell
//   magnetizing' = magnetizing - magnetizingStep secondary
//   winding'     = windingStep secondary - winding
// These are the trapezoidal rules of ClouDSP's version with the redundant half of their states
// taken out. LevelingLoop runs them, with the sum and the difference of the memories.
class InputAttenuator {
  public:
    // What the circuit behind node A does to its open voltage, for one R7.
    struct Ladder {
        double nodeSiemens; // node C without the cell
        double secondaryFixed, secondaryPerOhm;
        double tapFixed, tapPerOhm;
        double cellPerOhm;
    };

    // generatorOhms in [0, 100000], sampleRate in [44100, 12288000].
    void prepare(double generatorOhms, double sampleRate) noexcept;

    // r7Ohms is 0 in COMPRESS, values::r7Ohms in LIMIT.
    [[nodiscard]] Ladder ladderFor(double r7Ohms) const noexcept {
        const double feedSiemens = 1.0 / (tapOhms_ + r7Ohms);
        const double tapPerFeed = tapShare_ * feedSiemens; // open tap volts to amps through R7
        const double feedLoss = 1.0 - tapOhms_ * feedSiemens;
        return {feedSiemens + 1.0 / values::r1Ohms,
                1.0 - secondaryOhms_ * (tapPerFeed + tapShare_ * feedLoss / values::r2Ohms),
                secondaryOhms_ * tapPerFeed * feedSiemens * (1.0 - tapOhms_ / values::r2Ohms),
                tapShare_ * feedLoss,
                tapOhms_ * tapPerFeed * feedSiemens,
                tapPerFeed};
    }

    // From the voltage at the input terminals with the cell dark; the generator EMF is in it.
    [[nodiscard]] double inputGain() const noexcept { return inputGain_; }
    [[nodiscard]] double magnetizingStep() const noexcept { return magnetizingStep_; }
    [[nodiscard]] double windingStep() const noexcept { return windingStep_; }

  private:
    double inputGain_ = 0.0;
    double magnetizingStep_ = 0.0;
    double windingStep_ = 0.0;
    double secondaryOhms_ = 0.0; // Thevenin resistance at node A
    double tapShare_ = 0.0;      // open node B over open node A
    double tapOhms_ = 0.0;       // Thevenin resistance at node B
};

} // namespace analog::la_aa
