// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
// spec §4 P1 (panel light) and S2 (cell conductance).
#include "devices/la-aa/OptoCell.h"

#include "devices/la-aa/LevelingAmpValues.h"

#include <cmath>

namespace analog::la_aa {

void OptoCell::prepare(double sampleRate) noexcept {
    using analog::math::pairOf;
    constexpr values::TrapValues middle = values::middleTrap;
    constexpr values::TrapValues slow = values::slowTrap;
    const double cellStep = values::cellRate / sampleRate;
    rates_.empty = pairOf(middle.emptyRate / sampleRate, slow.emptyRate / sampleRate);
    rates_.fill = rates_.empty / pairOf(middle.halfSiemens, slow.halfSiemens);
    rates_.store = pairOf(middle.storeSiemens, slow.storeSiemens);
    rates_.carrierPole = 1.0 / (1.0 + cellStep);
    prepareLight(cellStep * values::lightSiemens * rates_.carrierPole);
}

// Cubic Hermite interpolation of s ln(1 + exp(x / s)), within 1 part in 10^6 of it. Past the
// table it is x, at most 1e-7 V too low.
void OptoCell::prepareLight(double carriersPerVolt) noexcept {
    constexpr double knee = values::lightKneeVolts;
    constexpr double threshold = values::lightThresholdVolts;
    struct Point {
        double overVolts;
        double rise; // slope times one step
    };
    const auto pointAt = [](double position) -> Point {
        const double foot = std::exp((position / stepsPerVolt - threshold) / knee);
        return {knee * std::log1p(foot), foot / (1.0 + foot) / stepsPerVolt};
    };
    for (std::size_t i = 0; i < lightIntervals; ++i) {
        const double start = static_cast<double>(i);
        const Point from = pointAt(start);
        const Point to = pointAt(start + 1.0);
        const double step = to.overVolts - from.overVolts;
        const double bendFrom = from.rise - step;
        const double bendTo = step - to.rise;
        // In t = position - start:
        const double t1 = step + bendFrom;
        const double t2 = bendTo - 2.0 * bendFrom;
        const double t3 = bendFrom - bendTo;
        // The same cubic around position 0, so that the fraction need not be found.
        light_[i] = {carriersPerVolt *
                         (from.overVolts + start * (-t1 + start * (t2 - start * t3))),
                     carriersPerVolt * (t2 - 3.0 * start * t3),
                     carriersPerVolt * (t1 + start * (-2.0 * t2 + 3.0 * start * t3)),
                     carriersPerVolt * t3};
    }
    light_[lightIntervals] = {-carriersPerVolt * threshold, 0.0, carriersPerVolt / stepsPerVolt, 0.0};
}

} // namespace analog::la_aa
