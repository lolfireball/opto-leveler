// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
// spec §4 P1: side-chain amplifier V3, HF control, bass lift, panel driver V4.
#include "devices/la-aa/SideChainDrive.h"

#include "components/math/SquareMatrix.h"
#include "components/network/SeriesRlcBranch.h"
#include "devices/la-aa/LevelingAmpValues.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace analog::la_aa {

namespace {

constexpr double v4SourceOhms =
    values::r34Ohms * values::v4PlateOhms / (values::r34Ohms + values::v4PlateOhms);

} // namespace

void SideChainDrive::prepare(double sampleRate) noexcept {
    preparePlate(1.0 / sampleRate);
    preparePanel(1.0 / sampleRate);
}

// Nodal equations of the V3 stage with every triode current written as
// (mu (grid - cathode) + plate - cathode) / rp, and one trapezoidal companion per capacitor.
// The memory of a companion is its history voltage: it moves by 2 step conductance (volts - history).
void SideChainDrive::preparePlate(double samplePeriod) noexcept {
    enum Node : std::size_t { cathode, plate, afterC9, nodeS, nodeCount };
    enum Branch : std::size_t { c8, c9, c12, bassLift, branchCount };
    const auto branch = [samplePeriod](double ohms, double farads) {
        return analog::network::makeCompanion({ohms, 0.0, farads}, samplePeriod);
    };
    const std::array<analog::network::SeriesRlcCompanion, branchCount> branches{
        branch(0.0, values::c8Farads), branch(0.0, values::c9Farads),
        branch(0.0, values::c12Farads), branch(values::r30Ohms, values::c6Farads)};
    // The branch voltage is this mix of the node voltages.
    constexpr double across[branchCount][nodeCount] = {
        {1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, -1.0, 0.0}, {0.0, 0.0, 1.0, -1.0}, {0.0, 0.0, 0.0, 1.0}};

    constexpr double triodeSiemens = 1.0 / values::v3PlateOhms;
    constexpr double gridSiemens = values::v3AmplificationFactor / values::v3PlateOhms;
    constexpr double r37Siemens = 1.0 / values::r37MinimumOhms;
    analog::math::SquareMatrix<nodeCount> siemens{};
    siemens[cathode] = {1.0 / values::r31Ohms + triodeSiemens + gridSiemens, -triodeSiemens, 0.0,
                        0.0};
    siemens[plate] = {-triodeSiemens - gridSiemens, 1.0 / values::r33Ohms + triodeSiemens, 0.0, 0.0};
    siemens[afterC9] = {0.0, 0.0, r37Siemens, -r37Siemens};
    siemens[nodeS] = {0.0, 0.0, -r37Siemens, r37Siemens + 1.0 / values::r3Ohms};
    for (std::size_t i = 0; i < nodeCount; ++i)
        for (std::size_t j = 0; j < nodeCount; ++j)
            for (std::size_t k = 0; k < branchCount; ++k)
                siemens[i][j] += across[k][i] * branches[k].conductance * across[k][j];
    // Never singular: every node has a resistive path to ground and the triode's feedback through
    // its cathode is negative.
    analog::math::SquareMatrix<nodeCount> ohms{};
    [[maybe_unused]] const bool inverted = analog::math::invert(siemens, ohms);

    // Node voltages for one volt at the grid, and for one volt of history in each branch.
    const auto nodeVolts = [&ohms](std::size_t node, const std::array<double, nodeCount> &amps) {
        double volts = 0.0;
        for (std::size_t i = 0; i < nodeCount; ++i)
            volts += ohms[node][i] * amps[i];
        return volts;
    };
    const std::array<double, nodeCount> gridAmps{gridSiemens, -gridSiemens, 0.0, 0.0};
    std::array<std::array<double, nodeCount>, branchCount> historyAmps{};
    for (std::size_t k = 0; k < branchCount; ++k)
        for (std::size_t i = 0; i < nodeCount; ++i)
            historyAmps[k][i] = across[k][i] * branches[k].conductance;

    constexpr double plateGain = values::v4Gain * values::r3Share;
    analog::math::LinearSystem<branchCount> system;
    for (std::size_t k = 0; k < branchCount; ++k) {
        const double step = 2.0 * branches[k].capacitorStep * branches[k].conductance;
        const auto branchVolts = [&](const std::array<double, nodeCount> &amps) {
            double volts = 0.0;
            for (std::size_t i = 0; i < nodeCount; ++i)
                volts += across[k][i] * nodeVolts(i, amps);
            return volts;
        };
        system.b[k] = step * branchVolts(gridAmps);
        for (std::size_t j = 0; j < branchCount; ++j)
            system.a[k][j] = step * branchVolts(historyAmps[j]) + (k == j ? 1.0 - step : 0.0);
        system.c[k] = plateGain * nodeVolts(nodeS, historyAmps[k]);
    }
    system.d = plateGain * nodeVolts(nodeS, gridAmps);
    plate_ = analog::math::recursionOf(system);
}

// C11 feeds the panel capacitance, with R8 across it. V4's source resistance and R8 are far apart,
// so the circuit splits into a low pass near 9 kHz and a high pass near 29 Hz. The low pass has the
// circuit's gain at 0 Hz and at half the sample rate; the trapezoidal rule would give 0 there and
// take light away from the treble.
void SideChainDrive::preparePanel(double samplePeriod) noexcept {
    constexpr double bothFarads = values::c11Farads + values::panelFarads;
    constexpr double dividerGain = values::c11Farads / bothFarads;
    constexpr double cornerRate =
        bothFarads / (v4SourceOhms * values::c11Farads * values::panelFarads);
    const double lowPassPole = std::exp(-cornerRate * samplePeriod);
    const double corner = cornerRate * samplePeriod / std::numbers::pi; // re half the sample rate
    const double topGain = (1.0 + lowPassPole) * corner / std::sqrt(1.0 + corner * corner);
    const double lowPassNew = 0.5 * dividerGain * (1.0 - lowPassPole + topGain);
    const double lowPassOld = 0.5 * dividerGain * (1.0 - lowPassPole - topGain);
    const double highPassStep = std::tan(0.5 * samplePeriod / (values::r8Ohms * bothFarads));
    const double highPassShare = highPassStep / (1.0 + highPassStep);

    // (new + old / z) / (1 - lowPassPole / z) and (1 - share) (1 - 1 / z) / (1 - highPassPole / z)
    const double highPassPole = 1.0 - 2.0 * highPassShare;
    const double gain = 1.0 - highPassShare;
    panel_.b = {gain * lowPassNew, gain * (lowPassOld - lowPassNew), -gain * lowPassOld};
    panel_.a = {1.0, -(lowPassPole + highPassPole), lowPassPole * highPassPole};
}

} // namespace analog::la_aa
