// Modified by lolfireball, 2026-12-25, for OPTO LEVELER; the original is by ClouDSP. See README.md.
#pragma once

#include "components/math/DoublePair.h"
#include "devices/la-aa/LevelingAmpParameters.h"
#include "devices/la-aa/LevelingLoop.h"
#include "devices/la-aa/OutputAmplifier.h"

#include <array>
#include <atomic>

// Stops the compiler from joining neighbouring loads of whole NEON registers. LLVM's model of the
// Cortex-A55 has the joined load occupy the load unit much longer than two single ones.
#if defined(__clang__) && defined(__aarch64__)
#define ANALOG_SINGLE_LOADS [[gnu::target("slow-paired-128")]]
#else
#define ANALOG_SINGLE_LOADS
#endif

namespace analog::la_aa {

// Optical leveling amplifier, spec §2: S1 and S2, the side-chain P1 and the cell that closes the
// loop (LevelingLoop), then GAIN and S3 to S5 (OutputAmplifier).
//
// OPTO LEVELER: stereo only and always linked: one cell, driven by the louder side, so both sides are
// turned down by the same amount. ClouDSP's also has mono and independent channels.
class LevelingAmp final {
  public:
    // sampleRate 44100..12288000. Throws std::runtime_error if the amplifier cannot be prepared, as
    // with a sampleRate outside the range.
    void prepare(double sampleRate);
    void reset() noexcept;
    // Frames (left, right, left, right ...) in place. The results still lack outputGain(), a power of
    // two that whoever reads them can apply without loss.
    void process(float *frames, int count) noexcept;
    [[nodiscard]] float outputGain() const noexcept {
        return static_cast<float>(amplifier_.outputGain());
    }
    // For count frames of silence: does what process() would and returns true, or does nothing
    // and returns false if a filter still rings or a control glides. The output is silence, too.
    [[nodiscard]] bool passSilence(int count) noexcept;
    // Units: LevelingAmpParameters.h. Values are clamped. Safe from any thread.
    void setParameter(Parameter parameter, double value) noexcept;

    // For a meter: 0 or more, at the end of the last block. Comes from the cell alone, so it needs
    // no signal and ignores GAIN. Audio thread.
    [[nodiscard]] double getGainReductionDb() const noexcept;

  private:
    using Frame = analog::math::DoublePair;
    using Controls = LevelingLoop::Controls;
    using Dials = std::array<double, parameterCount>;

    // What each dial asks for, worked out again only when a dial has moved.
    void readTargets() noexcept;
    [[nodiscard]] static Controls controlsFor(const Dials &dials) noexcept;

    static constexpr int longestRun = OutputAmplifier::longestRun;
    static constexpr int framesAhead = 4;
    // count frames in place, up to longestRun.
    template <bool gliding> class Loop;
    template <bool gliding> void run(float *frames, int count) noexcept;
    template <bool gliding, bool limits>
    ANALOG_SINGLE_LOADS void runTogether(float *frames, int count) noexcept;
    template <bool gliding> void runApart(float *frames, int count) noexcept;
    // Writes the result, or starts again from silence if a sample is not finite.
    void finish(const Frame *results, float *frames, int count) noexcept;

    LevelingLoop loop_;
    OutputAmplifier amplifier_;
    LevelingLoop::State loopState_;
    OutputAmplifier::State amplifierState_;
    std::array<std::atomic<double>, parameterCount> targets_{
        parameterInfo[peakReduction].defaultValue, parameterInfo[gain].defaultValue,
        parameterInfo[mode].defaultValue};
    Dials dials_{};           // the targets_ that controlTargets_ was worked out from
    Controls controlTargets_; // audio thread
    Controls controls_;
    bool settled_ = false;      // nothing glides
    bool cellRests_ = false;    // without light it would stay as it is
    bool needsLimiter_ = false; // the last run did: picks the faster way, not another result
    double smoothingStep_ = 1.0;
};

} // namespace analog::la_aa
