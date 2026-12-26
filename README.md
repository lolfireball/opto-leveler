# OPTO LEVELER

![The OPTO LEVELER panel on the MPC's screen](docs/screenshot.png)

A tube opto leveling amplifier for Akai MPC standalone, by lolfireball. It is a modified version of
[ASP LA-AA](https://github.com/cloudsp-audio/asp-la-aa) 1.1.0 by **ClouDSP**: the same circuit model, cut down to the controls
of the pure unit, made much lighter for the MPC's processor, with a new panel.

## Controls

| Control | What it does |
|---|---|
| Gain | Level into the tube amplifier, 0 to 100. It never changes the compression. High settings get loud |
| Peak Reduction | How much is turned down, 0 to 100. At 0 the light panel stays dark |
| Limit / Compress | Limit holds loud sounds down harder |
| Meter: GR | Gain reduction. The needle rests at 0 and moves left |
| Meter: +4, +10 | Output level. 0 VU is a sine at -15.5 dBFS (+4) or -9.5 dBFS (+10) |

There is no attack or release knob, as on the original: the light cell reacts at once and lets go slowly, and more
slowly after long loud passages. Both sides are always turned down together, and the model always runs at twice the
sample rate.

**Q-Links.** Gain, Peak Reduction, Limit/Compress, Meter. On the MPC Sample the knobs are Peak Reduction, Gain and
Limit/Compress.

## What is different from ASP LA-AA

**New**

- Runs on a standalone MPC instead of in a DAW, with touch screen, Q-Links and MPC preset files.
- A new panel.

**Left out**, because the pure unit's front does not have them or because the software added them

- The side-chain HF screw (fixed at flat), trims, mix, unlinked sides, bypass, and the other oversampling settings
  (always 2x).
- 31 of the factory presets, because they need the HF screw, an input trim or a mix. The other 9 are ClouDSP's and sound
  like the originals.

**Changed in the code.** Every equation and constant that is left is the original's, and the circuit is still worked out
in double precision. Changed files say so in their first line; notes marked `lolfireball` in the source explain the rest.

- Taken out: the HF screw, single and unlinked channels, other oversampling settings.
- `OutputAmplifier`: the amplifier's equation is written so that nearly every sample needs its curve once instead of
  two or three times. Tables only choose where the solver starts; the answer has to pass ClouDSP's own tolerance, and
  what does not goes to ClouDSP's bracketed solver.
- `LevelingLoop.h` (new), `InputAttenuator`, `SideChainDrive`, `OptoCell`: the parts that never change are worked out
  once as one linear system, and only one division per step is left.
- `FrameHalfband.h`, `FloatPair.h`, `DoublePair.h`: both sides at once with ARM vector instructions, with the same
  rounding in the oversampling filters as the original.
- `AmplifierCurve.cpp`: a shared object was destroyed after the library had been unloaded, which crashed the host when
  it closed. It now stays.

**The sound,** compared with ClouDSP's code at the same settings:

| | Largest difference, relative to the signal |
|---|---|
| All presets at 44.1, 48 and 96 kHz | -148 dB |
| Random settings, levels, block sizes and automation | -141 dB |
| Input damaged on purpose (samples 1e12 times too large) | -100 dB |

**CPU,** estimated for the MPC's kind of processor, one instance at 44.1 kHz: from about 13 % of a Cortex-A55 core at
1.8 GHz to about 1 %. On the ARM64 computer it was built on, it takes 4.4 times less than before.

**Tested** with the SDK's host simulator. lolfireball ran version 0.1.1 on an MPC Live III (MPC OS 3.11.0) and everything
worked; 0.1.2 changes only the name. CPU use has not been measured on an MPC.

## The needle

An MPC gives a plugin no level for its screen, so the plugin moves the needle through a parameter of its own,
"VU": at most 30 times a second, and only when the picture changes. It cannot be automated.

## Install

Standalone MPC with MPC OS 3.10.1 or later:

1. Build it (below), or take `opto-leveler-0.1.2-mpc.zip` from the [Releases page](https://github.com/lolfireball/opto-leveler/releases).
2. Copy the folder `lolfireball - VST - OPTO LEVELER` into a folder named `VST2 Plugins` at the top level of a USB drive, an
   SD card or the internal drive.
3. On the MPC, open Preferences > Enhancements (Beta) and switch on Enable Enhancements and External Plugin Support.
4. The plugin is under External Plugins, as an insert effect.

**Coming from OPTO 2A?** That was this plugin's name up to version 0.1.1. The sound, the panel and the presets are the same.
Delete the folder `lolfireball - VST - OPTO 2A` before you install this one. The MPC finds a plugin by its name, so
projects and presets you saved with OPTO 2A may not find OPTO LEVELER: note your settings before you switch.

After an update that changes the panel, replace the whole folder and restart the MPC. It also runs on an MPC Sample
(firmware 1.4.0 or later) as a Knob FX.

inMusic and Akai do not support third-party plugins. Save your work often.

## Build

You need Python 3.9 or later, Git, and the [MPC Plugin Builder SDK](https://github.com/inmusic-software/mpc-plugin-builder-sdk) (made with version 1.2), which fetches its
own compiler:

```
git clone https://github.com/inmusic-software/mpc-plugin-builder-sdk.git
cd mpc-plugin-builder-sdk
git apply ../opto-leveler/sdk-patch/knobs-follow-presets.patch
cd ../opto-leveler
MPC_SDK=../mpc-plugin-builder-sdk python3 build.py
python3 ../mpc-plugin-builder-sdk/tools/package.py .
```

The plugin folder is then in `build/` and a zip in `dist/`. Use this project's `build.py`, not the SDK's: the model needs C++20 and its own rounding setting.

`sdk-patch/knobs-follow-presets.patch` is a small change to the SDK's framework. Without it the sound follows a loaded
preset, but the knobs on the screen stay where they were.

## Credits

- **ClouDSP** made [ASP LA-AA](https://github.com/cloudsp-audio/asp-la-aa): the circuit model, the oversampling and the
  factory presets. The history of that project also names **.prodbt ABR**, for its README. This port starts from commit
  `8adcf15b89c7829da41dff340d559cfb6b07ac15`, with [asp-framework](https://github.com/cloudsp-audio/asp-framework) at `c5c6e383ff075948556dbbfc0be988afbba89248`.
- **Laurent de Soras** wrote [HIIR](http://ldesoras.free.fr/prod.html), the oversampling filters.
- **inMusic** made the [MPC Plugin Builder SDK](https://github.com/inmusic-software/mpc-plugin-builder-sdk).
- **lolfireball**: the MPC version, the changes listed above, and the panel design.

Thank you to all of them. If you like the sound, look at the original: it has more controls and runs in a DAW as VST3
and CLAP.

## Licence

GNU Affero General Public License 3.0, see [LICENSE](LICENSE), like ASP LA-AA itself. If you pass this plugin on, changed or
not, pass its source on too. Other people's code and its licences are in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

This is an independent project. It is not made, sponsored or endorsed by the authors of ASP LA-AA, by inMusic or Akai, or by
any maker of the original hardware. "MPC" and "Akai Professional" are trademarks of inMusic Brands, Inc. "VST" is a
trademark of Steinberg Media Technologies GmbH.
