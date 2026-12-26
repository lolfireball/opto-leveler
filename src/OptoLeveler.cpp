// OPTO LEVELER - a tube opto leveling amplifier for the MPC, by lolfireball.
//
// SPDX-License-Identifier: AGPL-3.0-only
//
// Built on ASP LA-AA 1.1.0 by ClouDSP (https://github.com/cloudsp-audio/asp-la-aa). The circuit model
// and the oversampling filters are ClouDSP's, in src/devices, src/dsp and src/components.
//
// Signal flow:
//   in -> 2x up -> [ input transformer -> light cell -> Gain -> tube amplifier -> transformer ] -> 2x down -> out
//                          ^                  |
//                          '- light panel <- tube amplifier <- Peak Reduction
//   One cell turns both sides down by the same amount, so the stereo image stays still.

#include "mpc_plugin.h"

#include "SampleChecks.h"
#include "VuNeedle.h"
#include "components/realtime/ScopedDenormalFlush.h"
#include "devices/la-aa/LevelingAmp.h"
#include "dsp/oversampling/FrameHalfband.h"
#include "dsp/oversampling/OversamplingDesign.h"

#include <algorithm>
#include <array>
#include <exception>
#include <limits>

namespace {

namespace asp = analog::la_aa;
namespace shared = analog::shared;

// The order is permanent once a project uses the plugin. New parameters go at the end.
enum ParamIndex
{
    kGain = 0,       // GAIN dial, 0 to 100: level into the tube amplifier. It never changes the compression
    kPeakReduction,  // PEAK REDUCTION dial, 0 to 100. More = more compression
    kMode,           // Compress or Limit
    kMeter,          // what the needle shows: gain reduction, output (+4 or +10)
    kVu,             // the needle itself. The plugin moves it; it changes no sound
    kNumParams
};

enum MeterMode { kMeterGr = 0, kMeterPlus4, kMeterPlus10 };

constexpr auto kOversampling = shared::OversamplingFactor::x2;

} // namespace

class OptoLeveler : public mpc::Plugin
{
public:
    OptoLeveler() : mpc::Plugin(makeInfo())
    {
        addParam(mpc::intParam   ("gain",           "Gain",           0, 100, 28));
        addParam(mpc::intParam   ("peak_reduction", "Peak Reduction", 0, 100, 0));
        addParam(mpc::choiceParam("mode",           "Mode",  {"Compress", "Limit"}, 0));
        addParam(mpc::choiceParam("meter",          "Meter", {"GR", "+4", "+10"}, kMeterGr));
        mpc::Param vu = mpc::floatParam("vu", "VU", 0.0f, 1.0f, VuNeedle::kZeroVu, "", 2);
        vu.automatable = false;   // keeps the moving needle out of automation recordings
        addParam(vu);
        if (numParams() != kNumParams) mpc::log("OPTO LEVELER: parameter count mismatch");
    }

    void prepare(double sampleRate, int) override
    {
        ready_ = false;
        try
        {
            oversampler_.setCoefficients(shared::stageCoefficients(kOversampling, 0).data());
            pushParameters();
            leveler_.prepare(sampleRate * kFactor);
            needle_.prepare(sampleRate);
            ready_ = true;
        }
        catch (const std::exception&) {}   // a sample rate the model cannot run at: the audio passes unchanged
    }

    void reset() override
    {
        if (!ready_) return;
        pushParameters();
        oversampler_.clear();
        leveler_.reset();
    }

    void process(mpc::ProcessContext& ctx) override
    {
        if (ctx.numOutputs < kChannels) return;
        for (int ch = 0; ch < kChannels; ++ch)   // usually the same buffers, then nothing to copy
        {
            const float* in = ctx.inputs != nullptr && ch < ctx.numInputs ? ctx.inputs[ch] : nullptr;
            if (in == nullptr) std::fill_n(ctx.outputs[ch], ctx.numFrames, 0.0f);
            else if (in != ctx.outputs[ch]) std::copy_n(in, ctx.numFrames, ctx.outputs[ch]);
        }
        if (!ready_) return;

        const analog::realtime::ScopedDenormalFlush denormalGuard;
        pushParameters();
        for (int start = 0; start < ctx.numFrames; start += kRun)
            processRun(ctx.outputs[0] + start, ctx.outputs[1] + start, std::min(kRun, ctx.numFrames - start));
        moveNeedle(ctx.outputs, ctx.numFrames);
    }

private:
    static constexpr int kChannels = 2;
    static constexpr int kFactor = shared::factorValue(kOversampling);
    static constexpr int kRun = 128;   // samples that go through one stage after the other

    static mpc::PluginInfo makeInfo()
    {
        mpc::PluginInfo info;
        info.name           = "OPTO LEVELER";
        info.vendor         = "lolfireball";                   // == plugin.json "manufacturer"
        info.uniqueId       = MPC_FOURCC('L', 'H', 'O', '2');  // == plugin.json "uid"
        info.version        = 1000;
        info.isInstrument   = false;
        info.numInputs      = kChannels;
        info.numOutputs     = kChannels;
        info.latencySamples = shared::computeFactorLatency(kOversampling, 0).baseSamples;
        info.tailSamples    = 0;   // the transformers' low end rings out for a moment
        return info;
    }

    void pushParameters() noexcept
    {
        leveler_.setParameter(asp::gain, get(kGain));
        leveler_.setParameter(asp::peakReduction, get(kPeakReduction));
        leveler_.setParameter(asp::mode, getInt(kMode));
    }

    void processRun(float* left, float* right, int count) noexcept
    {
        const float power = powerOf(left, right, count);
        if (power == 0.0f && isSilent(left, count) && isSilent(right, count))
        {
            // Silence goes through empty filters as silence, and the leveler knows a shorter way through it.
            if (oversampler_.isUpEmpty() && leveler_.passSilence(count * kFactor))
            {
                oversampler_.clear();   // what is still on its way down is as quiet
                std::fill_n(left, count, 0.0f);   // -0.0 too
                std::fill_n(right, count, 0.0f);
                return;
            }
        }
        else if (!(power <= std::numeric_limits<float>::max()))
        {
            // A broken sample (NaN, or absurdly large) would stay in the filters for ever.
            zeroBrokenSamples(left, count);
            zeroBrokenSamples(right, count);
        }

        std::array<float, kChannels * kFactor * kRun> frames;   // left, right, left, right ...
        oversampler_.up(frames.data(), left, right, count);
        leveler_.process(frames.data(), count * kFactor);
        oversampler_.down(left, right, frames.data(), count, leveler_.outputGain());
        if (oversampler_.isFinite()) return;
        // Cannot happen with sound samples in; if it does, silence is better than a stuck NaN.
        reset();
        std::fill_n(left, count, 0.0f);
        std::fill_n(right, count, 0.0f);
    }

    // The MPC has no level feed for a plugin's screen: the needle is a parameter that the plugin
    // moves. The host hears about it at most 30 times a second, and only when the picture changes.
    void moveNeedle(const float* const* io, int count) noexcept
    {
        const int mode = getInt(kMeter);
        const double target = mode == kMeterGr
            ? VuNeedle::forGainReduction(leveler_.getGainReductionDb())
            : needle_.forOutput(io[0], io[1], count, mode == kMeterPlus4 ? 4.0 : 10.0);
        const float shown = needle_.follow(target, count);

        sinceNeedleMoved_ = std::min(sinceNeedleMoved_ + count, 1 << 20);
        if (sinceNeedleMoved_ * 30.0 < sampleRate() || shown == getNormalised(kVu)) return;
        sinceNeedleMoved_ = 0;
        setNormalised(kVu, shown);
        notifyHostParameterChanged(kVu);
    }

    asp::LevelingAmp leveler_;
    shared::FrameHalfband<shared::stageCoefficientCounts[0]> oversampler_;
    VuNeedle needle_;
    int sinceNeedleMoved_ = 0;
    bool ready_ = false;
};

MPC_PLUGIN_ENTRY(OptoLeveler)
