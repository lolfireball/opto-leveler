#pragma once

#include "components/math/DoublePair.h"
#include "devices/la-aa/InputAttenuator.h"
#include "devices/la-aa/LevelingAmpValues.h"
#include "devices/la-aa/OptoCell.h"
#include "devices/la-aa/SideChainDrive.h"

#include <array>
#include <cstdint>

namespace analog::la_aa {

// lolfireball: the part of the unit that feeds back, for two channels that share one cell.
//   line -> S1, S2 (InputAttenuator) -> PEAK REDUCTION -> P1 (SideChainDrive) -> cell (OptoCell)
//             ^------------------------- the cell's conductance ----------------------'
// The louder panel drives the cell, so both sides are turned down equally. Every step needs the
// conductance that the step before left behind, so this loop runs sample by sample. What follows the
// GAIN wiper does not feed back (OutputAmplifier).
//
// The circuits come from the three classes; here all constant gains between them are multiplied
// together once. The side-chain counts in steps of the light table, so the panel voltage is the
// position in that table.
class LevelingLoop {
  public:
    // Left and right channel in the two lanes.
    using Frame = analog::math::DoublePair;

    struct Controls {
        bool operator==(const Controls &) const = default;

        double peakReductionWiper = 0.0;
        double gainWiper = 0.0;
        double r7Ohms = 0.0;
    };

    struct State {
        // Of the InputAttenuator: magnetizing plus and minus winding, over inputGain.
        Frame memories = analog::math::splat(0.0);
        Frame nextMemories = analog::math::splat(0.0);
        // Of the SideChainDrive, as RunningSums.
        std::array<Frame, 4> plate{analog::math::splat(0.0), analog::math::splat(0.0),
                                   analog::math::splat(0.0), analog::math::splat(0.0)};
        std::array<Frame, 2> panel{analog::math::splat(0.0), analog::math::splat(0.0)};
        OptoCell::State cell;

        // The largest value outside the cell. All of it fades within seconds of silence.
        [[nodiscard]] double loudest() const noexcept {
            return analog::math::loudestOfAll(memories, nextMemories, plate[0], plate[1], plate[2],
                                              plate[3], panel[0], panel[1]);
        }
    };

    // sampleRate in [44100, 12288000]. fullScaleVolts is the line voltage of a sample value of 1.0.
    void prepare(double generatorOhms, double fullScaleVolts, double sampleRate) noexcept;

    // What the attenuator does for one R7, as straight lines in nodeOhms.
    struct Ladder {
        double nodeSiemens;    // with the dark cell
        Frame memoriesFixed;   // from the open voltage into memories and nextMemories
        Frame memoriesPerOhm;
        Frame tapFixed_bend;   // PEAK REDUCTION fully up, and the cell's even-order bend
        Frame tapPerOhm_bendPerOhm;
        double wiperPerOhm;    // GAIN fully up
        double darkKept;       // of the cell: see Runner::shine()
        Frame darkLoad;
    };
    // It costs a division, and only the mode switch moves R7.
    [[nodiscard, gnu::always_inline]] Ladder ladderFor(double r7Ohms) const noexcept;

    // The same with the two wipers in it.
    struct Gains {
        Ladder ladder;
        double wiperVolts; // at the GAIN wiper, for what a step returns
    };
    [[nodiscard]] static Gains gainsFor(const Ladder &ladder, const Controls &controls) noexcept {
        Gains gains{ladder, ladder.wiperPerOhm * controls.gainWiper};
        const Frame tapOnly = analog::math::pairOf(controls.peakReductionWiper, 1.0);
        gains.ladder.tapFixed_bend = ladder.tapFixed_bend * tapOnly;
        gains.ladder.tapPerOhm_bendPerOhm = ladder.tapPerOhm_bendPerOhm * tapOnly;
        return gains;
    }

    // The loop with its state in local variables, one frame per step.
    class Runner;

  private:
    InputAttenuator attenuator_;
    SideChainDrive sideChain_;
    OptoCell cell_;

    double inputVolts_ = 0.0; // at node A, open, for a sample value of 1.0
    double tapScale_ = 0.0;   // the side-chain's first gains
    // The RunningSums of SideChainDrive. In front of the plate, the input is the output less the
    // first sum. Left: per output, right: per first sum.
    std::array<Frame, 3> plateSums_{};
    double plateLast_ = 0.0;
    // Of the panel: the first sum per input and per output; the last one per output.
    Frame panelFirst_ = analog::math::splat(0.0);
    double panelLast_ = 0.0;
    // V4's swing with a full slow trap, and how much more it is while that has room, so that an
    // onset is not starved of light.
    double swing_ = 0.0;
    double swingPerRoom_ = 0.0;
};

inline LevelingLoop::Ladder LevelingLoop::ladderFor(double r7Ohms) const noexcept {
    using analog::math::pairOf;
    using analog::math::splat;
    const InputAttenuator::Ladder ladder = attenuator_.ladderFor(r7Ohms);
    const double nodeSiemens = ladder.nodeSiemens + values::darkSiemens;
    const Frame steps = pairOf(attenuator_.windingStep() - attenuator_.magnetizingStep(),
                               -attenuator_.windingStep() - attenuator_.magnetizingStep());
    const double tapGain = inputVolts_ * tapScale_;
    const OptoCell::Rates &rates = cell_.rates();
    return {nodeSiemens,
            splat(ladder.secondaryFixed) * steps,
            splat(ladder.secondaryPerOhm) * steps,
            // The bend is cellEven times the cell's share of node C's conductance.
            pairOf(tapGain * ladder.tapFixed, values::cellEven),
            pairOf(tapGain * ladder.tapPerOhm, -values::cellEven * ladder.nodeSiemens),
            inputVolts_ * ladder.cellPerOhm,
            (1.0 - rates.carrierPole) * nodeSiemens,
            rates.empty - rates.fill * splat(nodeSiemens)};
}

class LevelingLoop::Runner {
  public:
    [[gnu::always_inline]] Runner(const LevelingLoop &loop, const State &state,
                                  const Ladder &ladder) noexcept
        : light_(loop.cell_.lightCubics()), plateSums_(loop.plateSums_),
          lasts_(analog::math::pairOf(loop.plateLast_, loop.panelLast_)),
          panelFirst_(loop.panelFirst_), swing_(analog::math::splat(loop.swing_)),
          swingPerRoom_(analog::math::splat(loop.swingPerRoom_)), empty_(loop.cell_.rates().empty),
          fill_(loop.cell_.rates().fill),
          perTaken_(analog::math::splat(-loop.cell_.rates().carrierPole) *
                    loop.cell_.rates().store),
          carrierPole_(loop.cell_.rates().carrierPole), state_(state),
          nodeSiemens_(ladder.nodeSiemens + state.cell.carrierSiemens) {}

    // Takes sample values. The result times gains.wiperVolts is the voltage at the GAIN wiper.
    // Always inline: a call would send the whole state through memory.
    [[nodiscard, gnu::always_inline]] Frame step(Frame line, const Gains &gains) noexcept;
    // The part of a step that is left without a signal: the cell, with the panel at this position of
    // the light table.
    [[gnu::always_inline]] void shine(double position, const Ladder &ladder) noexcept;
    // While R7 moves: takes the cell from one ladder to the next.
    void move(const Ladder &from, const Ladder &to) noexcept {
        nodeSiemens_ += to.nodeSiemens - from.nodeSiemens;
    }

    // The ladder is the last step's.
    [[nodiscard, gnu::always_inline]] State state(const Ladder &ladder) const noexcept {
        State state = state_;
        state.cell.carrierSiemens = nodeSiemens_ - ladder.nodeSiemens;
        return state;
    }
    // Never below the loudest result so far, and at most 1 % above it.
    [[nodiscard]] double loudest() const noexcept {
        return (1.0 + values::cellEven) * analog::math::loudestOf(loudest_);
    }

  private:
    const OptoCell::LightCubic *light_;
    std::array<Frame, 3> plateSums_;
    Frame lasts_; // of the plate, of the panel
    Frame panelFirst_;
    Frame swing_;
    Frame swingPerRoom_;
    Frame empty_;
    Frame fill_;
    Frame perTaken_;
    double carrierPole_;

    State state_;        // but for the carriers, which are in
    double nodeSiemens_; // node C with all that hangs on it
    Frame loudest_ = analog::math::splat(0.0);
};

inline LevelingLoop::Frame LevelingLoop::Runner::step(Frame line, const Gains &gains) noexcept {
    using namespace analog::math;
    const Ladder &ladder = gains.ladder;
    const Frame nodeOhms = splat(1.0 / nodeSiemens_);
    const Frame toMemories = ladder.memoriesFixed + ladder.memoriesPerOhm * nodeOhms;
    const Frame tap_bend = ladder.tapFixed_bend + ladder.tapPerOhm_bendPerOhm * nodeOhms;

    // S1 and S2.
    const Frame open = line + state_.memories;
    const Frame memories = state_.nextMemories + byLeft(open, toMemories);
    state_.nextMemories = state_.memories + byRight(open, toMemories);
    state_.memories = memories;

    // Only the voltage towards GAIN gets the cell's bend; the side-chain's tap does not.
    const Frame straight = open * nodeOhms;
    const Frame size = abs(straight);
    const Frame wiper = straight - byRight(size, tap_bend);
    loudest_ = largerOf(loudest_, size);

    // P1 up to V4's plate, which is straight up to the end of its swing. This stop sets the ceiling
    // on gain reduction.
    auto &[plate1, plate2, plate3, plate4] = state_.plate;
    const Frame first = plate1;
    // Not over the tap's gain, which would be ready later: all the rest waits for this.
    const Frame free = first + byLeft(open, ladder.tapFixed_bend) +
                       byLeft(straight, ladder.tapPerOhm_bendPerOhm);
    plate1 = plate2 + byLeft(free, plateSums_[0]) + byRight(first, plateSums_[0]);
    plate2 = plate3 + byLeft(free, plateSums_[1]) + byRight(first, plateSums_[1]);
    plate3 = plate4 + byLeft(free, plateSums_[2]) + byRight(first, plateSums_[2]);
    plate4 = plate4 + byLeft(free, lasts_);
    const Frame plate = within(free, swing_ + byRight(swingPerRoom_, state_.cell.trapRoom));

    // From the plate to the panel.
    auto &[panel1, panel2] = state_.panel;
    const Frame panel = plate + panel1;
    panel1 = panel2 + byLeft(plate, panelFirst_) + byRight(panel, panelFirst_);
    panel2 = panel2 + byRight(panel, lasts_);

    shine(loudestOf(panel), ladder); // the louder side
    return wiper;
}

// See OptoCell::Rates. The carriers are nodeSiemens_ less ladder.nodeSiemens. Multiplied out, that
// leaves the constants darkLoad and darkKept.
inline void LevelingLoop::Runner::shine(double position, const Ladder &ladder) noexcept {
    using namespace analog::math;
    const OptoCell::LightCubic &cubic =
        light_[wholeUpTo<OptoCell::lightIntervals>(position)];
    const Frame halves = loadPair(&cubic.c0) + loadPair(&cubic.c1) * splat(position);

    Frame &room = state_.cell.trapRoom;
    const Frame load = ladder.darkLoad + fill_ * splat(nodeSiemens_);
    state_.cell.trapScale = closerInverse(splat(1.0) + load, state_.cell.trapScale);
    const Frame taken = (room * load - empty_) * state_.cell.trapScale;
    room = room - taken;
    const double kept = ladder.darkKept + carrierPole_ * nodeSiemens_ +
                        leftOf(perTaken_) * leftOf(taken) + rightOf(perTaken_) * rightOf(taken);
    nodeSiemens_ = kept + leftOf(halves) + position * position * rightOf(halves);
}

} // namespace analog::la_aa
