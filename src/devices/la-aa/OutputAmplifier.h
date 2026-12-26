// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
#pragma once

#include "components/math/DoublePair.h"
#include "components/math/Fade.h"
#include "components/math/FloatPair.h"
#include "devices/la-aa/AmplifierCurve.h"
#include "devices/la-aa/AmplifierValues.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace analog::la_aa {

// Spec §4 S3 to S5: from the GAIN wiper to the load.
//   a limiter, not in the circuit -> treble section (C4 and the grid-plate capacitance of the
//   second stage)
//   -> the amplifier's curve and C1, inside the feedback loop -> C5 -> T2 -> load
// Voltages are deviations from idle, so silence gives exactly 0. Grid current charges C2
// during loud signals, which shifts the bias for some tens of milliseconds. Not modeled: the same
// at C1 and C3, the saturation of T2 and its treble loss.
//
// lolfireball: ClouDSP's equations with the output node's voltage taken out, two channels at once:
//   load(spot) = drive - c1 - c5,  load(spot) = rowsPerSpot spot + feedback curve(spot)
// spot is the curve's input, counted in intervals of its table from idle. load() has a table of its
// own, so its slope is Newton's divisor, and what is left of the right side after the spot's part is
// the solved output voltage, times feedback. The unit of the right side is about half an interval,
// so that the result is in samples but for a power of two (outputGain()); it is also one row of the
// table of first guesses. These are so close that nearly every sample needs load() once: that
// evaluation is the test and Newton's correction in one, with ClouDSP's tolerance. What does not
// settle goes to ClouDSP's bracketed solver, which cannot fail.
class OutputAmplifier {
  public:
    // Left and right channel in the two lanes.
    using Frame = analog::math::DoublePair;

    struct State {
        Frame treble1 = analog::math::splat(0.0);
        Frame treble2 = analog::math::splat(0.0);
        // In the unit of the equation's right side:
        Frame c1 = analog::math::splat(0.0);
        Frame c5 = analog::math::splat(0.0);      // C5, less what T2's inductance carries
        Frame winding = analog::math::splat(0.0); // the inductance's current
        // C2's charge beyond idle, in steps between the solved curves.
        Frame c2 = analog::math::splat(0.0);

        // The largest value. All of it fades within seconds of silence.
        [[nodiscard]] double loudest() const noexcept {
            return analog::math::loudestOfAll(treble1, treble2, c1, c5, winding, c2);
        }
    };

    // fullScaleVolts: at the load, for a sample value of 1.0. sampleRate in [44100, 12288000]. Not
    // for the audio thread: allocates. False if the rate is outside its range, the memory is missing
    // or the circuit could not be solved.
    [[nodiscard]] bool prepare(double fullScaleVolts, double sampleRate) noexcept;

    static constexpr int longestRun = 128;
    // The limiter leaves everything up to this as it is.
    static constexpr double limiterStart = std::min(amplifier_values::limiterAboveZero.startVolts,
                                                    amplifier_values::limiterBelowZero.startVolts);
    // count frames in place, 1 to longestRun: volts at the GAIN wiper to samples over outputGain().
    // limits: false if no frame is louder than limiterStart.
    void run(Frame *frames, int count, bool limits, State &state) const noexcept;
    // A power of two, so that whoever turns the result into floats can still apply it without loss.
    [[nodiscard]] double outputGain() const noexcept { return outputGain_; }

    // The parts of run(), for a caller that has other work to do between their steps.
    // 1. The limiter.
    [[nodiscard, gnu::always_inline]] static Frame limited(Frame volts) noexcept;
    // 2. The treble section, to what the amplifier's equation has on its right side.
    class Treble;
    // 3. The rest, the straight way: nearly always right, and it knows when it is not. Only worth a
    // try if canRunQuickly(): C2's charge has to stay within the reach of the tables, one step, and
    // a run can add a quarter of it.
    template <bool loud> class Quick;
    [[nodiscard]] static bool canRunQuickly(const State &state) noexcept {
        return bitsOf(abs(state.c2) <= analog::math::splat(0.75)) == 3;
    }
    // 3 again from the start, if it was not: always right.
    void runCarefully(Frame *frames, int count, State &state) const noexcept;

  private:
    class Lookup;

    // All tables have an entry for each whole number n from -reach to reach - 1, at n wrapped into
    // 0..period - 1. So any number has a valid place, and a wrong one gives a wrong guess, which the
    // solver finds out. Clipped treble at 96 kHz goes to about 1800; music stays far below 100.
    static constexpr int periodBits = 12;
    static constexpr std::size_t period = std::size_t{1} << periodBits;
    static constexpr int reach = static_cast<int>(period / 2);
    [[nodiscard]] static std::size_t entryOf(int whole) noexcept {
        return static_cast<std::size_t>(whole) & (period - 1);
    }

    struct Two {
        double low, high;
    };
    // The curve for a C2 charge within one step of idle, linear in the charge. Coefficient k of the
    // interval that starts at spot n is atIdle[k / 2] + charge perStep[k / 2], at entryOf(n), or
    // period further on for a charge below 0. Coefficients 0 to 3 are the cubic of load(), 4 and 5
    // the line of what the current into C2 adds to its charge. All count from spot 0, not from the
    // interval's start, so nobody needs the place within the interval.
    struct Columns {
        std::array<const Two *, 3> atIdle{};
        std::array<const Two *, 3> perStep{};
    };
    // The solution with C2 at idle for right sides from a whole number to the next, as a line from 0.
    struct Start {
        float spot, rise;
    };

    // A solved sample.
    struct Point {
        Frame spot;
        Frame c2Move; // what it adds to C2's charge
    };

    void prepareTreble(double loopGain, double sampleRate) noexcept;
    void prepareColumns() noexcept;
    void prepareGuesses() noexcept;

    [[nodiscard]] Point solve(const Lookup &lookup, Frame rightSide, Frame c2) const noexcept;
    // The start may be anywhere, but a close one saves steps.
    [[nodiscard]] Point solveCarefully(Frame rightSide, Frame c2, Frame startSpot) const noexcept;
    // One channel in volts, C2's charge too.
    struct CarefulPoint {
        double gridVolts, c2Amps;
    };
    [[nodiscard]] CarefulPoint solveLane(double rightSideVolts, double c2ShiftVolts,
                                         double startVolts) const noexcept;

    AmplifierCurve curve_;
    std::vector<Two> terms_; // what columns_ points into
    Columns columns_;
    std::vector<Start> guesses_;
    // A charge of C2 moves load() nearly in parallel, by parallelShift_. An entry of skews_ is what
    // it moves the solution beyond that.
    std::vector<float> skews_;
    double lowestCurveVolts_ = 0.0;
    double highestCurveVolts_ = 0.0;
    double lastStep_ = 0.0; // of the solver, in spots

    double trebleB0_ = 0.0;
    double trebleB1_ = 0.0;
    double trebleA1_ = 0.0;
    double trebleA2_ = 0.0;

    double rowsPerVolt_ = 0.0; // the right side's unit
    double rowsPerSpot_ = 0.0;
    double feedback_ = 0.0; // right side per curve volt, the load on the node taken in
    double parallelShift_ = 0.0;
    double forecast_ = 0.0;      // what the charges take after one more sample, per spot
    double c1Step_ = 0.0;        // per spot
    double c2Step_ = 0.0;        // per amp
    double c5Share_ = 0.0;       // what c5 takes from the current into C5
    double c5Step_ = 0.0;        // what that current adds to c5
    double c5WindingStep_ = 0.0; // and the winding's voltage takes from it
    double windingStep_ = 0.0;
    double outputGain_ = 1.0;
};

// Keeps the amplifier out of the uneven clipping that moves its bias: volts stays as it is up to
// startVolts and then goes on as startVolts + roomVolts tanh(overVolts / roomVolts), so the slope
// has no step at the start.
inline OutputAmplifier::Frame OutputAmplifier::limited(Frame volts) noexcept {
    using namespace analog::math;
    constexpr amplifier_values::LimiterSide above = amplifier_values::limiterAboveZero;
    constexpr amplifier_values::LimiterSide below = amplifier_values::limiterBelowZero;
    constexpr double aboveRoom = above.topVolts - above.startVolts;
    constexpr double belowRoom = below.topVolts - below.startVolts;
    const PairMask isAbove = volts > splat(0.0);
    const Frame start = select(isAbove, splat(above.startVolts), splat(below.startVolts));
    const Frame room = select(isAbove, splat(aboveRoom), splat(belowRoom));
    const Frame twicePerRoom = select(isAbove, splat(2.0 / aboveRoom), splat(2.0 / belowRoom));

    const Frame size = abs(volts);
    const Frame over = largerOf(size - start, splat(0.0));
    // tanh(x) = (1 - exp(-2 x)) / (1 + exp(-2 x))
    const Frame rest = fadeOf(over * twicePerRoom);
    const Frame held = minPair(size, start) +
                       room * (splat(1.0) - rest) / (splat(1.0) + rest);
    return select(isAbove, held, splat(0.0) - held);
}

class OutputAmplifier::Treble {
  public:
    // inputVolts: at the GAIN wiper, for an input of 1.
    [[gnu::always_inline]] Treble(const OutputAmplifier &amplifier, const State &state,
                                  double inputVolts) noexcept
        : b_(analog::math::pairOf(amplifier.trebleB0_, amplifier.trebleB1_) *
             analog::math::splat(inputVolts)),
          a_(analog::math::pairOf(amplifier.trebleA1_, -amplifier.trebleA2_)),
          memory1_(state.treble1), memory2_(state.treble2) {}

    [[nodiscard, gnu::always_inline]] Frame step(Frame in) noexcept {
        const Frame out = memory1_ + byLeft(in, b_);
        memory1_ = memory2_ + byRight(in, b_) - byLeft(out, a_);
        memory2_ = byRight(out, a_);
        return out;
    }
    [[gnu::always_inline]] void keep(State &state) const noexcept {
        state.treble1 = memory1_;
        state.treble2 = memory2_;
    }

  private:
    Frame b_; // b0, b1
    Frame a_; // a1, -a2
    Frame memory1_;
    Frame memory2_;
};

// The tables, for two channels at once.
class OutputAmplifier::Lookup {
  public:
    using Coarse = analog::math::FloatPair;

    [[gnu::always_inline]] explicit Lookup(const OutputAmplifier &amplifier) noexcept
        : columns_(amplifier.columns_), guesses_(amplifier.guesses_.data()),
          skews_(amplifier.skews_.data()),
          parallelShift_(analog::math::splat(static_cast<float>(amplifier.parallelShift_))) {}

    // A spot to evaluate load() at.
    struct Guess {
        Frame spot;
        Frame perSteepness; // about 1 over what evaluate() finds there
        analog::math::IntPair whole;
    };
    // load() at a guess and all that Newton's step needs.
    struct Found {
        Frame spot, load, steepness;
        Frame perSteepness; // 1 / steepness, as close as the guess's one squared
        Frame c2Move, c2MovePerSpot;
    };

    // A first guess. It need not be exact, so floats will do.
    [[nodiscard, gnu::always_inline]] Guess guess(Frame rightSide, Coarse charge) const noexcept {
        using namespace analog::math;
        const Coarse row = narrow(rightSide) - charge * parallelShift_;
        const PairOffset at = wrapped<periodBits, sizeof(Start)>(wholeOf(row));
        const FloatColumns start = loadColumns(&entryAt(guesses_, at.left)->spot,
                                               &entryAt(guesses_, at.right)->spot);
        const Coarse skew = loadLanes(entryAt(skews_, at.left / 2), entryAt(skews_, at.right / 2));
        return guessAt(start.first + start.second * row + skew * charge, start.second);
    }
    [[nodiscard, gnu::always_inline]] static Guess guessAt(Coarse spot,
                                                           Coarse perSteepness) noexcept {
        using namespace analog::math;
        return {widen(spot), widen(perSteepness), wholeOf(spot)};
    }

    // The coarse charge is the narrowed one.
    [[nodiscard, gnu::always_inline]] Found evaluate(const Guess &at, Frame charge,
                                                     Coarse coarseCharge) const noexcept {
        using namespace analog::math;
        const PairOffset entry =
            wrappedBySign<periodBits, sizeof(Two)>(at.whole, coarseCharge);
        const auto left = [&](std::size_t j) {
            return loadPair(&entryAt(columns_.atIdle[j], entry.left)->low) +
                   byLeft(loadPair(&entryAt(columns_.perStep[j], entry.left)->low), charge);
        };
        const auto right = [&](std::size_t j) {
            return loadPair(&entryAt(columns_.atIdle[j], entry.right)->low) +
                   byRight(loadPair(&entryAt(columns_.perStep[j], entry.right)->low), charge);
        };
        const Frame left01 = left(0), right01 = right(0);
        const Frame left23 = left(1), right23 = right(1);
        const Frame left45 = left(2), right45 = right(2);
        // The cubic and its slope.
        const Frame cube = rightsOf(left23, right23);
        const Frame bend = leftsOf(left23, right23) + cube * at.spot;
        const Frame halfSlope = bend + cube * at.spot;
        const Frame chord = rightsOf(left01, right01) + bend * at.spot;
        const Frame steepness = chord + halfSlope * at.spot;
        return {at.spot,
                leftsOf(left01, right01) + chord * at.spot,
                steepness,
                closerInverse(steepness, at.perSteepness),
                leftsOf(left45, right45),
                rightsOf(left45, right45)};
    }

  private:
    Columns columns_;
    const Start *guesses_;
    const float *skews_;
    Coarse parallelShift_;
};

// The charges move so slowly that the next frames' guesses do not have to wait for this one's
// solution. So three frames are in work at once, and only the last of three stages waits for itself:
//   frame i + 2: the first guess of the spot, from a forecast of the charges
//   frame i + 1: load() and its slope at the guess
//   frame i:     Newton's step from the exact charges, and what the solved point does to them
//
// loud: for sound that needs the limiter. Its grid current makes the guesses worse, so the test must
// not be stricter than necessary, which costs one operation more: see steps_.
template <bool loud> class OutputAmplifier::Quick {
  public:
    // From the first two frames of the run; the second may be anything if there is only one.
    [[gnu::always_inline]] Quick(const OutputAmplifier &amplifier, const State &state, Frame first,
                                 Frame second) noexcept
        : lookup_(amplifier),
          c1Step_rowsPerSpot_(analog::math::pairOf(amplifier.c1Step_, amplifier.rowsPerSpot_)),
          c5Share_c5Step_(analog::math::pairOf(amplifier.c5Share_, amplifier.c5Step_)),
          c5WindingStep_windingStep_(
              analog::math::pairOf(amplifier.c5WindingStep_, amplifier.windingStep_)),
          forecast_(analog::math::splat(amplifier.forecast_)), c1_(state.c1), c5_(state.c5),
          winding_(state.winding), c2_(state.c2), held_(c1_ + c5_) {
        charge_ = analog::math::narrow(c2_);
        soon_ = lookup_.guess(first - held_, charge_);
        now_ = lookup_.evaluate(soon_, c2_, charge_);
        soon_ = lookup_.guess(second - held_ - forecast_ * now_.spot, charge_);
    }

    // Frame i, given its drive and that of frame i + 2, or anything where the run ends before.
    [[nodiscard, gnu::always_inline]] Frame turn(Frame drive, Frame driveAhead) noexcept {
        using namespace analog::math;
        // The charges have two more samples to go until then. What they take hardly depends on more
        // than the spots.
        const Lookup::Guess later = lookup_.guess(
            driveAhead - held_ - forecast_ * (now_.spot + soon_.spot), charge_);

        const Frame rightSide = drive - held_;
        const Frame step = (rightSide - now_.load) * now_.perSteepness;
        const Frame square = step * step;
        steps_ = loud ? largerOf(steps_, square) : steps_ + square;
        const Frame spot = now_.spot + step;
        // The second stage's grid current would charge C1 too. Left out, FITTED to the software
        // model: its slow swing after loud sound is smaller than the circuit's.
        c1_ = c1_ + byLeft(spot, c1Step_rowsPerSpot_);
        c2_ = c2_ + now_.c2Move + now_.c2MovePerSpot * spot;
        const Frame branch =
            rightSide - byRight(spot, c1Step_rowsPerSpot_) - byLeft(c5_, c5Share_c5Step_);
        const Frame across = branch - winding_;
        c5_ = c5_ + byRight(branch, c5Share_c5Step_) - byLeft(across, c5WindingStep_windingStep_);
        winding_ = winding_ + byRight(across, c5WindingStep_windingStep_);
        held_ = c1_ + c5_;

        charge_ = narrow(c2_);
        now_ = lookup_.evaluate(soon_, c2_, charge_);
        soon_ = later;
        return across;
    }

    // Every frame so far was solved within the tolerance and within the reach of the tables: a run is
    // too short for C2's charge to leave that and come back. If not, all of them are worthless.
    [[nodiscard, gnu::always_inline]] bool fine(const OutputAmplifier &amplifier) const noexcept {
        return bitsOf(steps_ <= analog::math::splat(amplifier.lastStep_ * amplifier.lastStep_)) == 3 &&
               bitsOf(abs(c2_) <= analog::math::splat(1.0)) == 3;
    }
    [[gnu::always_inline]] void keep(State &state) const noexcept {
        state.c1 = c1_;
        state.c5 = c5_;
        state.winding = winding_;
        state.c2 = c2_;
    }

  private:
    Lookup lookup_;
    Frame c1Step_rowsPerSpot_;
    Frame c5Share_c5Step_;
    Frame c5WindingStep_windingStep_;
    Frame forecast_;

    Frame c1_;
    Frame c5_;
    Frame winding_;
    Frame c2_;
    Lookup::Coarse charge_; // c2_, narrowed
    Frame held_; // what the charges take from the drive
    Lookup::Guess soon_;
    Lookup::Found now_;
    // The square of the largest step, or the sum of all squares. That is no less strict and costs less,
    // but only fits steps that are far below the limit.
    Frame steps_ = analog::math::splat(0.0);
};

} // namespace analog::la_aa
