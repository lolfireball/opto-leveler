// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
// spec §2 signal flow, §3 controls, §4 S1 to S5, P1 and P5.
#include "devices/la-aa/LevelingAmp.h"

#include "devices/la-aa/AmplifierValues.h"
#include "devices/la-aa/LevelingAmpValues.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>

namespace analog::la_aa {

namespace {

constexpr double smoothingSeconds = 0.010;

// FITTED with the load to the bass loss of two real units [DATA-1, DATA-2]; what drove them is not
// known.
constexpr double generatorOhms = 285.0;
// A sample value of 1.0, in and out. A full-scale sine is +16 dBu, ASSUMED: the most that the
// interface behind the second recorded unit [DATA-2] gives.
constexpr double fullScaleVolts = 6.91;

// Node B seen from R7 at mid-band, spec §4 S1 and S2: generator and T1, R5, R6, R2.
constexpr double midBandTapOhms() noexcept {
    constexpr auto parallel = [](double a, double b) { return a * b / (a + b); };
    constexpr double sourceOhms = (generatorOhms + values::inputPrimaryOhms) *
                                  values::inputTurnsRatio * values::inputTurnsRatio;
    return parallel(parallel(sourceOhms, values::r5Ohms) + values::r6Ohms, values::r2Ohms);
}

// spec §3 tapers: share of the track below the wiper.
double wiperShare(std::span<const values::TaperPoint> points, double dial) noexcept {
    std::size_t upper = 1;
    while (upper + 1 < points.size() && dial > points[upper].dial)
        ++upper;
    const values::TaperPoint &from = points[upper - 1];
    const values::TaperPoint &to = points[upper];
    return from.wiper + (dial - from.dial) / (to.dial - from.dial) * (to.wiper - from.wiper);
}

// A glide lands once it is within -200 dB of its target.
void land(double &value, double target) noexcept {
    if (std::abs(target - value) <= 1.0e-10 * std::abs(target) + 1.0e-12)
        value = target;
}

} // namespace

void LevelingAmp::prepare(double sampleRate) {
    if (!amplifier_.prepare(fullScaleVolts, sampleRate))
        throw std::runtime_error("LevelingAmp: the amplifier could not be prepared");
    smoothingStep_ = 1.0 - std::exp(-1.0 / (smoothingSeconds * sampleRate));
    loop_.prepare(generatorOhms, fullScaleVolts, sampleRate);
    reset();
}

void LevelingAmp::reset() noexcept {
    loopState_ = {};
    amplifierState_ = {};
    readTargets();
    controls_ = controlTargets_;
    settled_ = true;
    cellRests_ = false;
    needsLimiter_ = false; // the two ways round differently, and a restart has to sound like a new start
}

void LevelingAmp::setParameter(Parameter parameter, double value) noexcept {
    const ParameterInfo &info = parameterInfo[parameter];
    if (std::isfinite(value))
        targets_[parameter].store(std::clamp(value, info.minimum, info.maximum));
}

void LevelingAmp::readTargets() noexcept {
    Dials dials{};
    for (std::size_t i = 0; i < parameterCount; ++i)
        dials[i] = targets_[i].load();
    if (dials == dials_)
        return;
    dials_ = dials;
    controlTargets_ = controlsFor(dials);
    settled_ = controls_ == controlTargets_;
}

// spec §3: dial positions to circuit values. COMPRESS shorts R7 (§4 S2, SW3).
LevelingAmp::Controls LevelingAmp::controlsFor(const Dials &dials) noexcept {
    return {wiperShare(values::peakReductionTaper, dials[peakReduction]),
            wiperShare(amplifier_values::gainTaper, dials[gain]),
            dials[mode] >= 0.5 ? values::r7Ohms : 0.0};
}

void LevelingAmp::process(float *frames, int count) noexcept {
    readTargets();
    cellRests_ = false;
    for (int i = 0; i < count; i += longestRun) {
        const int now = std::min(longestRun, count - i);
        if (settled_)
            run<false>(frames + 2 * i, now);
        else
            run<true>(frames + 2 * i, now);
    }
}

// The loop and the controls within a run, frame by frame.
template <bool gliding> class LevelingAmp::Loop {
  public:
    [[gnu::always_inline]] explicit Loop(const LevelingAmp &amp) noexcept
        : loop_(amp.loop_), step_(amp.smoothingStep_), target_(amp.controlTargets_),
          controls_(amp.controls_), ladder_(loop_.ladderFor(controls_.r7Ohms)),
          gains_(loop_.gainsFor(ladder_, controls_)), runner_(loop_, amp.loopState_, ladder_) {}

    // Volts at the GAIN wiper, over unit().
    [[nodiscard, gnu::always_inline]] Frame step(Frame line) noexcept {
        if constexpr (!gliding)
            return runner_.step(line, gains_);
        move(controls_.peakReductionWiper, target_.peakReductionWiper);
        move(controls_.gainWiper, target_.gainWiper);
        if (controls_.r7Ohms != target_.r7Ohms) {
            const LevelingLoop::Ladder before = ladder_;
            move(controls_.r7Ohms, target_.r7Ohms);
            ladder_ = loop_.ladderFor(controls_.r7Ohms);
            runner_.move(before, ladder_);
        }
        gains_ = loop_.gainsFor(ladder_, controls_);
        const Frame volts = runner_.step(line, gains_) * analog::math::splat(gains_.wiperVolts);
        loudestVolts_ = analog::math::largerOf(loudestVolts_, abs(volts));
        return volts;
    }
    [[nodiscard]] double unit() const noexcept { return gliding ? 1.0 : gains_.wiperVolts; }
    // Never below the loudest result so far, in volts.
    [[nodiscard]] double loudestVolts() const noexcept {
        return gliding ? analog::math::loudestOf(loudestVolts_) : unit() * runner_.loudest();
    }
    // At the end of the run.
    [[gnu::always_inline]] void keep(LevelingAmp &amp) noexcept {
        amp.loopState_ = runner_.state(ladder_);
        if constexpr (gliding) {
            land(controls_.peakReductionWiper, target_.peakReductionWiper);
            land(controls_.gainWiper, target_.gainWiper);
            land(controls_.r7Ohms, target_.r7Ohms);
            amp.controls_ = controls_;
            amp.settled_ = controls_ == target_;
        }
    }

  private:
    void move(double &value, double target) const noexcept { value += step_ * (target - value); }

    const LevelingLoop &loop_;
    double step_;
    Controls target_;
    Controls controls_;
    LevelingLoop::Ladder ladder_;
    LevelingLoop::Gains gains_;
    LevelingLoop::Runner runner_;
    Frame loudestVolts_ = analog::math::splat(0.0);
};

template <bool gliding>
void LevelingAmp::run(float *frames, int count) noexcept {
    // runTogether() takes two frames at a time, the quick way through the amplifier. With 2x
    // oversampling, only the shortest blocks do not suit it, and heavily clipped treble.
    if (count < 2 * framesAhead || count % 2 != 0 ||
        !OutputAmplifier::canRunQuickly(amplifierState_))
        runApart<gliding>(frames, count);
    else if (needsLimiter_) // What comes after loud sound is loud again, nearly always.
        runTogether<gliding, true>(frames, count);
    else
        runTogether<gliding, false>(frames, count);
}

// In silence every filter fades away, but the cell remembers the sound before for a long time, and
// how much it still turns down decides how the next sound starts. So the cell goes on with every
// sample, until it does not change any more.
bool LevelingAmp::passSilence(int count) noexcept {
    // In every filter's own unit this is less than 1e-15 at the output, -300 dB.
    constexpr double nothing = 1.0e-10;
    readTargets();
    if (!(settled_ && loopState_.loudest() <= nothing && amplifierState_.loudest() <= nothing))
        return false;
    const OptoCell::State before = loopState_.cell;
    loopState_ = {};
    loopState_.cell = before;
    amplifierState_ = {};
    if (cellRests_)
        return true;
    const LevelingLoop::Ladder ladder = loop_.ladderFor(controls_.r7Ohms);
    LevelingLoop::Runner loop(loop_, loopState_, ladder);
    for (int i = 0; i < count; ++i)
        loop.shine(0.0, ladder);
    loopState_ = loop.state(ladder);
    cellRests_ = loopState_.cell == before;
    return true;
}

// The loop and the amplifier behind it wait for different things most of the time, so they run
// together, a frame of one and a frame of the other in turn: each works while the other's results are
// on the way. The loop is a few frames ahead.
//
// limits: with the limiter. Without it, a run that turns out to need it starts over from the limiter;
// with it, a run that does not need it is still right.
template <bool gliding, bool limits>
ANALOG_SINGLE_LOADS void LevelingAmp::runTogether(float *frames, int count) noexcept {
    static_assert(framesAhead >= 4); // the amplifier sees two frames more
    Loop<gliding> loop(*this);
    OutputAmplifier::Treble treble(amplifier_, amplifierState_, limits ? 1.0 : loop.unit());
    const Frame unit = analog::math::splat(loop.unit());
    Frame wipers[longestRun];
    Frame drives[longestRun];
    const auto advance = [&](int i) __attribute__((always_inline)) {
        wipers[i] = loop.step(analog::math::loadFrame(frames + 2 * i));
        drives[i] =
            treble.step(limits ? OutputAmplifier::limited(wipers[i] * unit) : wipers[i]);
    };
    for (int i = 0; i < framesAhead; ++i)
        advance(i);
    OutputAmplifier::Quick<limits> amplifier(amplifier_, amplifierState_, drives[0], drives[1]);
    const auto follow = [&](int i, int ahead) __attribute__((always_inline)) {
        analog::math::storeFrame(frames + 2 * i, amplifier.turn(drives[i], drives[ahead]));
    };
    // Two frames per turn, because one would end with every state in another register than it began.
    for (int i = framesAhead; i < count; i += 2) {
        advance(i);
        follow(i - framesAhead, i - framesAhead + 2);
        advance(i + 1);
        follow(i - framesAhead + 1, i - framesAhead + 3);
    }
    for (int i = count - framesAhead; i < count; ++i)
        follow(i, std::min(i + 2, count - 1));
    loop.keep(*this);

    needsLimiter_ = loop.loudestVolts() > OutputAmplifier::limiterStart;
    if (needsLimiter_ && !limits) { // The amplifier starts over from the wiper.
        for (int i = 0; i < count; ++i)
            wipers[i] = wipers[i] * unit;
        amplifier_.run(wipers, count, needsLimiter_, amplifierState_);
        finish(wipers, frames, count);
        return;
    }
    treble.keep(amplifierState_);
    if (amplifier.fine(amplifier_)) {
        amplifier.keep(amplifierState_);
        return;
    }
    amplifier_.runCarefully(drives, count, amplifierState_);
    finish(drives, frames, count);
}

// One after the other, for any count.
template <bool gliding>
void LevelingAmp::runApart(float *frames, int count) noexcept {
    Loop<gliding> loop(*this);
    const Frame unit = analog::math::splat(loop.unit());
    Frame results[longestRun];
    for (int i = 0; i < count; ++i)
        results[i] = loop.step(analog::math::loadFrame(frames + 2 * i)) * unit;
    loop.keep(*this);
    needsLimiter_ = loop.loudestVolts() > OutputAmplifier::limiterStart;
    amplifier_.run(results, count, needsLimiter_, amplifierState_);
    finish(results, frames, count);
}

// Every number that is not finite ends up here: the quick way through the amplifier refuses it.
void LevelingAmp::finish(const Frame *results, float *frames, int count) noexcept {
    const Frame largest = analog::math::splat(std::numeric_limits<double>::max());
    analog::math::PairMask fine = analog::math::maskOf(3);
    for (int i = 0; i < count; ++i) {
        fine = fine & (abs(results[i]) <= largest);
        analog::math::storeFrame(frames + 2 * i, results[i]);
    }
    if (bitsOf(fine) == 3)
        return;
    loopState_ = {};
    amplifierState_ = {};
    std::fill_n(frames, 2 * count, 0.0f);
}

// spec §4 S2: node C against the same divider with a dark cell.
double LevelingAmp::getGainReductionDb() const noexcept {
    const double dividerSiemens =
        1.0 / (midBandTapOhms() + controls_.r7Ohms) + 1.0 / values::r1Ohms;
    const double ratio = (dividerSiemens + OptoCell::siemens(loopState_.cell)) /
                         (dividerSiemens + OptoCell::siemens({}));
    return std::max(0.0, 20.0 * std::log10(ratio));
}

} // namespace analog::la_aa
