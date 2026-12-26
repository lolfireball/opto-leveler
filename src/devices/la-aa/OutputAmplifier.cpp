// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
// spec §4 S3 to S5: feedback loop of the line amplifier, C5 and the output transformer T2.
#include "devices/la-aa/OutputAmplifier.h"

#include "devices/la-aa/AmplifierValues.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <numbers>

namespace analog::la_aa {

namespace {

namespace parts = amplifier_values;
using analog::math::leftOf;
using analog::math::pairOf;
using analog::math::rightOf;
using analog::math::splat;

constexpr double spotsPerVolt = curve_grid::centreStepsPerVolt;

constexpr double parallel(double firstOhms, double secondOhms) noexcept {
    return firstOhms * secondOhms / (firstOhms + secondOhms);
}

} // namespace

bool OutputAmplifier::prepare(double fullScaleVolts, double sampleRate) noexcept {
    constexpr double lowestSampleRate = 44100.0;
    constexpr double highestSampleRate = 12288000.0; // 16x oversampling at a 768 kHz host
    if (!(sampleRate >= lowestSampleRate && sampleRate <= highestSampleRate) ||
        !curve_.prepare(parts::r22Ohms, parts::loadOhms))
        return false;

    constexpr double anywhereBeyondVolts = 1.0e3;
    lowestCurveVolts_ = curve_.at(-anywhereBeyondVolts).volts;
    highestCurveVolts_ = curve_.at(anywhereBeyondVolts).volts;
    for (std::size_t i = 0; i < AmplifierCurve::c2ShiftCount; ++i) {
        const double shift = AmplifierCurve::lowestC2ShiftVolts +
                             static_cast<double>(i) * AmplifierCurve::c2ShiftStepVolts;
        lowestCurveVolts_ =
            std::min(lowestCurveVolts_, curve_.at(-anywhereBeyondVolts, shift).output.volts);
        highestCurveVolts_ =
            std::max(highestCurveVolts_, curve_.at(anywhereBeyondVolts, shift).output.volts);
    }
    const double idleSlope = curve_.at(0.0).slope;

    const AmplifierSmallSignal &small = curve_.smallSignal();
    const double halfPeriod = 0.5 / sampleRate;

    // spec S4: output node -> R21 -> node N (R22) -> R11 -> first cathode (R10).
    const double feedbackNodeOhms = parallel(parts::r22Ohms, parts::r11Ohms + parts::r10Ohms);
    const double feedbackShare = feedbackNodeOhms / (feedbackNodeOhms + parts::r21Ohms) *
                                 parts::r10Ohms / (parts::r10Ohms + parts::r11Ohms);
    const double gridVoltsPerOutputVolt = small.feedbackWeight * feedbackShare;
    const double loopGain = idleSlope * gridVoltsPerOutputVolt;

    // spec S3: C1 between the first plate and R12, as a high-pass with unit gain at mid-band.
    // C1's voltage change reaches the grid only in part within one sample.
    const double c1Rate = 1.0 / (parts::c1Farads * (small.firstStageOhms + parts::r12Ohms));
    const double c1Share = 1.0 / (1.0 + c1Rate * halfPeriod);
    const double feedbackVolts = gridVoltsPerOutputVolt * c1Share;

    // spec S5: C5, primary resistance, then the inductance across the reflected load.
    const double midBandOhms = parts::midBandLoadOhms(parts::loadOhms);
    const double reflectedLoadOhms = midBandOhms - parts::outputPrimaryOhms;
    const double c5Ohms = halfPeriod / parts::c5Farads;
    const double inductorSiemens = halfPeriod / parts::outputPrimaryHenries;
    // T2 inductance and the load in parallel; C5, T2 and the load, seen from the output node.
    const double windingOhms = 1.0 / (inductorSiemens + 1.0 / reflectedLoadOhms);
    const double branchSiemens = 1.0 / (c5Ohms + parts::outputPrimaryOhms + windingOhms);
    // The curve already carries the mid-band load, so only the difference loads the node.
    const double nodeLoad = 1.0 + small.outputOhms * (branchSiemens - 1.0 / midBandOhms);

    // ClouDSP's step for the output node is 1e-5 of the curve's range; here for the curve's input.
    constexpr double relativeStep = 1.0e-5;
    lastStep_ = relativeStep * (highestCurveVolts_ - lowestCurveVolts_) * feedbackVolts *
                spotsPerVolt;

    // The amplifier's node e and the loop, before the change to one equation:
    //   e nodeLoad = curve(x) - source,  x = grid - feedbackVolts e
    //   source = -outputOhms branchSiemens (c5Volts - windingOhms inductorAmps)
    //   branchAmps = branchSiemens (e - c5Volts + windingOhms inductorAmps)
    //   windingVolts = windingOhms (branchAmps - inductorAmps)
    // State::c5 is the voltage in the brackets of the second line, as drive that it takes away.
    // State::winding is windingOhms inductorAmps, on the scale where windingVolts, too, is what a
    // curve voltage would be on the equation's right side.
    const double voltsPerCurveVolt = windingOhms * branchSiemens / nodeLoad;
    const double samplesPerDriveVolt = voltsPerCurveVolt * nodeLoad / feedbackVolts *
                                       parts::loadOhms /
                                       (parts::loadOhms + parts::outputSecondaryOhms) /
                                       parts::outputTurnsRatio / parts::amplifierDrive /
                                       fullScaleVolts;
    outputGain_ = std::exp2(std::round(std::log2(2.0 * samplesPerDriveVolt / spotsPerVolt)));
    rowsPerVolt_ = samplesPerDriveVolt / outputGain_;
    rowsPerSpot_ = rowsPerVolt_ / spotsPerVolt;
    feedback_ = rowsPerVolt_ * feedbackVolts / nodeLoad;
    const double sourceShare = small.outputOhms * branchSiemens;
    c5Share_ = (nodeLoad - sourceShare) / sourceShare;
    c5Step_ = sourceShare * 2.0 * c5Ohms * branchSiemens / nodeLoad;
    windingStep_ = windingOhms * 2.0 * inductorSiemens;
    c5WindingStep_ = sourceShare * windingStep_ * voltsPerCurveVolt;
    c1Step_ = rowsPerSpot_ * c1Share * 2.0 * c1Rate * halfPeriod;
    c2Step_ = 1.0 / (parts::c2Farads * sampleRate) / AmplifierCurve::c2ShiftStepVolts;

    try {
        terms_.resize(12 * period);
        guesses_.resize(period);
        skews_.resize(period);
    } catch (const std::bad_alloc &) {
        return false;
    }
    prepareColumns();
    const AmplifierCurve::IntervalTerms idle = curve_.stepTerms(0, 0);
    parallelShift_ = feedback_ * (curve_.stepTerms(0, 1).volts - idle.volts);
    forecast_ = c1Step_ - c5WindingStep_ * feedback_ * idle.leftRise +
                0.5 * parallelShift_ * c2Step_ * idle.c2AmpsRise;
    prepareGuesses();

    prepareTreble(loopGain, sampleRate);
    const double driveGain = rowsPerVolt_ * c1Share * parts::amplifierDrive;
    trebleB0_ *= driveGain;
    trebleB1_ *= driveGain;
    return true;
}

// The closed-loop effect of C4 and of the second stage's grid-plate capacitance, as a filter in
// front of the loop: inside it, the trapezoidal rule would pull their poles near 97 kHz into the
// audio band at 44.1 and 48 kHz. Poles mapped by z = exp(s T); the zero makes the gain exact at
// 0 Hz and at matchHz.
void OutputAmplifier::prepareTreble(double loopGain, double sampleRate) noexcept {
    constexpr double matchHz = 18000.0;
    const AmplifierSmallSignal &small = curve_.smallSignal();
    const double c4Seconds =
        parts::c4Farads *
        parallel(parts::r21Ohms, parallel(parts::r22Ohms, parts::r11Ohms + parts::r10Ohms));
    const double millerSeconds = parts::gridPlateFarads * (1.0 + small.secondStageGain) *
                                 parallel(small.firstStageOhms, parts::r12Ohms);
    // S(s) = (1 + s c4Seconds) / (1 + s damping + s^2 inertia)
    const double damping = (c4Seconds + millerSeconds) / (1.0 + loopGain);
    const double inertia = c4Seconds * millerSeconds / (1.0 + loopGain);

    // A complex pole pair: the two corners lie within a factor of 9 and the loop gain is above 3.
    const double decay = 0.5 * damping / inertia;
    const double ring = std::sqrt(1.0 / inertia - decay * decay);
    const double radius = std::exp(-decay / sampleRate);
    trebleA1_ = -2.0 * radius * std::cos(ring / sampleRate);
    trebleA2_ = radius * radius;

    const double omega = 2.0 * std::numbers::pi * matchHz;
    const double analogReal = 1.0 - omega * omega * inertia;
    const double analogPower = (1.0 + omega * omega * c4Seconds * c4Seconds) /
                               (analogReal * analogReal + omega * omega * damping * damping);
    const double angle = omega / sampleRate;
    const double digitalReal =
        1.0 + trebleA1_ * std::cos(angle) + trebleA2_ * std::cos(2.0 * angle);
    const double digitalImaginary = trebleA1_ * std::sin(angle) + trebleA2_ * std::sin(2.0 * angle);
    const double digitalPower = digitalReal * digitalReal + digitalImaginary * digitalImaginary;
    const double sum = 1.0 + trebleA1_ + trebleA2_;
    const double lift = (analogPower * digitalPower / (sum * sum) - 1.0) / (1.0 - std::cos(angle));
    trebleB0_ = 0.5 * sum * (1.0 + std::sqrt(1.0 + 2.0 * lift));
    trebleB1_ = sum - trebleB0_;
}

void OutputAmplifier::prepareColumns() noexcept {
    const auto coefficients = [this](int spot, std::ptrdiff_t shift) {
        const AmplifierCurve::IntervalTerms at = curve_.stepTerms(spot, shift);
        const double start = static_cast<double>(spot);
        const double volts = at.volts + start * (-at.leftRise + start * (at.square - start * at.cube));
        const double rise = at.leftRise + start * (-2.0 * at.square + 3.0 * start * at.cube);
        return std::array<Two, 3>{
            {{feedback_ * volts, rowsPerSpot_ + feedback_ * rise},
             {feedback_ * (at.square - 3.0 * start * at.cube), feedback_ * at.cube},
             {c2Step_ * (at.c2Amps - start * at.c2AmpsRise), c2Step_ * at.c2AmpsRise}}};
    };
    for (std::size_t j = 0; j < 3; ++j) {
        Two *const atIdle = terms_.data() + 4 * j * period;
        Two *const perStep = atIdle + 2 * period;
        for (int spot = -reach; spot < reach; ++spot) {
            const std::size_t entry = entryOf(spot);
            const Two below = coefficients(spot, -1)[j];
            const Two idle = coefficients(spot, 0)[j];
            const Two above = coefficients(spot, 1)[j];
            atIdle[entry] = atIdle[entry + period] = idle;
            perStep[entry] = {above.low - idle.low, above.high - idle.high};
            perStep[entry + period] = {idle.low - below.low, idle.high - below.high};
        }
        columns_.atIdle[j] = atIdle;
        columns_.perStep[j] = perStep;
    }
}

// The solutions to the outermost right sides lie outside the table. A guess is held inside, with room
// for the skew, and then the solver finds that it is wrong.
void OutputAmplifier::prepareGuesses() noexcept {
    const auto spotAt = [this](double rightSide, double charge) {
        constexpr double room = 64.0;
        const double start = rightSide / rowsPerVolt_;
        const CarefulPoint point =
            solveLane(start, charge * AmplifierCurve::c2ShiftStepVolts, start);
        return std::clamp(spotsPerVolt * point.gridVolts, room - reach, reach - room);
    };
    double spot = spotAt(-reach, 0.0);
    for (int i = -reach; i < reach; ++i) {
        const double row = static_cast<double>(i);
        const double next = spotAt(row + 1.0, 0.0);
        // Seen from a usual charge after loud sound, in the middle of the row.
        constexpr double charge = 0.1;
        const double middle = row + 0.5;
        const double skew =
            (spotAt(middle + parallelShift_ * charge, charge) - spotAt(middle, 0.0)) / charge;
        const double rise = next - spot;
        guesses_[entryOf(i)] = {static_cast<float>(spot - row * rise), static_cast<float>(rise)};
        skews_[entryOf(i)] = static_cast<float>(skew);
        spot = next;
    }
}

// Newton inside a bracket. The curve never falls, so there is one root and it lies where the
// curve's two ends put it. The last evaluation lies up to one stop step from the root. It is moved
// there along its own slopes, which leaves an error of the order of the step squared.
OutputAmplifier::CarefulPoint OutputAmplifier::solveLane(double rightSideVolts, double c2ShiftVolts,
                                                         double startVolts) const noexcept {
    constexpr int maxIterations = 16;
    const double feedback = feedback_ / rowsPerVolt_;
    const AmplifierCurve::Slice slice = curve_.sliceAt(c2ShiftVolts);
    double low = rightSideVolts - feedback * highestCurveVolts_;
    double high = rightSideVolts - feedback * lowestCurveVolts_;
    double grid = std::clamp(startVolts, low, high);
    double lastError = std::numeric_limits<double>::infinity();
    CarefulPoint point{};
    for (int i = 0; i < maxIterations; ++i) {
        const AmplifierCurve::GridSpot spot = AmplifierCurve::spotOf(grid);
        const ShiftedCurvePoint at = curve_.at(slice, spot);
        const double error = grid + feedback * at.output.volts - rightSideVolts;
        (error > 0.0 ? high : low) = grid;
        double next = grid - error / (1.0 + feedback * at.output.slope);
        // Newton alone can bounce between a flat end and the knee and stop far from the root, so it
        // bisects also when the error has not halved.
        const bool slow = std::abs(error) > 0.5 * lastError;
        lastError = std::abs(error);
        if (slow || !(next >= low && next <= high))
            next = 0.5 * (low + high);
        const double step = next - grid;
        grid = next;
        point = {grid, at.c2Amps + curve_.ratesAt(slice, spot).c2Amps * step};
        if (std::abs(step) * spotsPerVolt <= lastStep_)
            break;
    }
    return point;
}

OutputAmplifier::Point OutputAmplifier::solveCarefully(Frame rightSide, Frame c2,
                                                       Frame startSpot) const noexcept {
    const auto lane = [this](double side, double shift, double start) {
        return solveLane(side / rowsPerVolt_, shift * AmplifierCurve::c2ShiftStepVolts,
                         start / spotsPerVolt);
    };
    const CarefulPoint left = lane(leftOf(rightSide), leftOf(c2), leftOf(startSpot));
    const CarefulPoint right = lane(rightOf(rightSide), rightOf(c2), rightOf(startSpot));
    return {splat(spotsPerVolt) * pairOf(left.gridVolts, right.gridVolts),
            splat(c2Step_) * pairOf(left.c2Amps, right.c2Amps)};
}

// Newton without a bracket, each step from load() at the last one's result.
inline OutputAmplifier::Point OutputAmplifier::solve(const Lookup &lookup, Frame rightSide,
                                                     Frame c2) const noexcept {
    const Lookup::Coarse charge = analog::math::narrow(c2);
    Lookup::Guess guess = lookup.guess(rightSide, charge);
    // The curve's tables cover C2 charges within one step of idle; a guess is useful beyond, too.
    if (bitsOf(abs(c2) <= splat(1.0)) != 3)
        return solveCarefully(rightSide, c2, guess.spot);
    constexpr int mostSteps = 4;
    for (int i = 0; i < mostSteps; ++i) {
        if (bitsOf(abs(guess.spot) < splat(static_cast<double>(reach))) != 3)
            break;
        const Lookup::Found found = lookup.evaluate(guess, c2, charge);
        const Frame step = (rightSide - found.load) / found.steepness;
        const Frame spot = found.spot + step;
        if (bitsOf(abs(step) <= splat(lastStep_)) == 3)
            return {spot, found.c2Move + found.c2MovePerSpot * spot};
        guess = Lookup::guessAt(analog::math::narrow(spot),
                                analog::math::narrow(found.perSteepness));
    }
    return solveCarefully(rightSide, c2, guess.spot);
}

void OutputAmplifier::runCarefully(Frame *frames, int count, State &state) const noexcept {
    const Lookup lookup(*this);
    Frame c1 = state.c1;
    Frame c5 = state.c5;
    Frame winding = state.winding;
    Frame c2 = state.c2;
    // C2 stays within the solved curves.
    constexpr double lowestShift =
        AmplifierCurve::lowestC2ShiftVolts / AmplifierCurve::c2ShiftStepVolts;
    constexpr double highestShift =
        lowestShift + static_cast<double>(AmplifierCurve::c2ShiftCount - 1);
    for (int i = 0; i < count; ++i) {
        const Frame rightSide = frames[i] - c1 - c5;
        const Point point = solve(lookup, rightSide, c2);
        // As in Quick::turn().
        c1 = c1 + splat(c1Step_) * point.spot;
        c2 = clampPair(c2 + point.c2Move, splat(lowestShift), splat(highestShift));
        const Frame branch = rightSide - splat(rowsPerSpot_) * point.spot - splat(c5Share_) * c5;
        const Frame across = branch - winding;
        c5 = c5 + splat(c5Step_) * branch - splat(c5WindingStep_) * across;
        winding = winding + splat(windingStep_) * across;
        frames[i] = across;
    }
    state.c1 = c1;
    state.c5 = c5;
    state.winding = winding;
    state.c2 = c2;
}

void OutputAmplifier::run(Frame *frames, int count, bool limits, State &state) const noexcept {
    Treble treble(*this, state, 1.0);
    if (limits) {
        for (int i = 0; i < count; ++i)
            frames[i] = treble.step(limited(frames[i]));
    } else {
        for (int i = 0; i < count; ++i)
            frames[i] = treble.step(frames[i]);
    }
    treble.keep(state);
    if (canRunQuickly(state)) {
        Frame out[longestRun];
        Quick<true> quick(*this, state, frames[0], frames[count > 1 ? 1 : 0]);
        for (int i = 0; i < count; ++i)
            out[i] = quick.turn(frames[i], frames[i + 2 < count ? i + 2 : i]);
        if (quick.fine(*this)) {
            quick.keep(state);
            std::copy_n(out, count, frames);
            return;
        }
    }
    runCarefully(frames, count, state);
}

} // namespace analog::la_aa
