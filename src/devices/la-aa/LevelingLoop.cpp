// spec §4 S1, S2, P1: the loop from the line input through the side-chain and the cell and back.
#include "devices/la-aa/LevelingLoop.h"

#include "devices/la-aa/LevelingAmpValues.h"

#include <cmath>

namespace analog::la_aa {

namespace {

using analog::math::pairOf;
using analog::math::splat;

} // namespace

void LevelingLoop::prepare(double generatorOhms, double fullScaleVolts,
                           double sampleRate) noexcept {
    attenuator_.prepare(generatorOhms, sampleRate);
    inputVolts_ = attenuator_.inputGain() * fullScaleVolts;
    sideChain_.prepare(sampleRate);
    cell_.prepare(sampleRate);

    const auto &plate = sideChain_.plate();
    const auto &panel = sideChain_.panel();
    const double stepsPerPlateVolt = panel.b[0] * OptoCell::stepsPerVolt;
    tapScale_ = plate.b[0] * stepsPerPlateVolt;
    const auto plateSums = analog::math::runningSumsOf(plate);
    for (std::size_t k = 0; k < plateSums_.size(); ++k)
        plateSums_[k] = pairOf(plateSums.byIn[k] + plateSums.byOut[k], -plateSums.byIn[k]);
    plateLast_ = plateSums.byOut[3];
    const auto panelSums = analog::math::runningSumsOf(panel);
    panelFirst_ = pairOf(panelSums.byIn[0], panelSums.byOut[0]);
    panelLast_ = panelSums.byOut[1];

    swing_ = std::abs(stepsPerPlateVolt) * values::v4SwingVolts;
    swingPerRoom_ = swing_ * values::v4OnsetReserve;
}

} // namespace analog::la_aa
