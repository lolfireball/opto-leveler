// SPDX-License-Identifier: AGPL-3.0-only
#pragma once

// lolfireball: one 2x up/down pair for a stereo signal. The filter is HIIR's polyphase halfband, bit
// for bit: two chains of allpass sections, one for the even and one for the odd samples at the high
// rate. The plugin's side is one buffer per channel, the high rate's side is frames (left, right,
// left, right ...).

#include <array>
#include <cstddef>
#include <cstring>

namespace analog::shared {

template <int NC> class FrameHalfband {
    static_assert(NC % 2 == 0 && NC >= 4);
    static constexpr int sections = NC / 2;

  public:
    void setCoefficients(const double *coefs) noexcept {
        for (std::size_t s = 0; s < up_.coefs.size(); ++s) {
            const auto even = static_cast<float>(coefs[2 * s]);
            const auto odd = static_cast<float>(coefs[2 * s + 1]);
            up_.coefs[s] = {even, even, odd, odd};
            down_.coefs[s] = {odd, odd, even, even};
        }
        clear();
    }

    void clear() noexcept {
        up_.links = {};
        down_.links = {};
    }

    // Nothing is left of what went up.
    [[nodiscard]] bool isUpEmpty() const noexcept {
        for (const auto &link : up_.links)
            for (const float x : link)
                if (x != 0.0f)
                    return false;
        return true;
    }
    // False if a number ever got in that is infinite or none: the filters cannot lose it again. The
    // largest number they hold must be below 1e36.
    [[nodiscard]] bool isFinite() const noexcept {
        Four sum{};
        for (const Chain *chain : {&up_, &down_})
            for (const auto &link : chain->links)
                sum += load(link.data());
        const float all = sum[0] + sum[1] + sum[2] + sum[3];
        return all - all == 0.0f;
    }

    // count samples per channel in, 2 x count frames out.
    void up(float *frames, const float *left, const float *right, int count) noexcept {
        const auto read = [=](int i) {
            const Four frame{left[i], right[i], 0.0f, 0.0f};
            return __builtin_shufflevector(frame, frame, 0, 1, 0, 1);
        };
        const auto readFour = [=](int i) {
            const Four lefts = load(left + i);
            const Four rights = load(right + i);
            const Four first = __builtin_shufflevector(lefts, rights, 0, 4, 1, 5);
            const Four second = __builtin_shufflevector(lefts, rights, 2, 6, 3, 7);
            return FourTimes{__builtin_shufflevector(first, first, 0, 1, 0, 1),
                             __builtin_shufflevector(first, first, 2, 3, 2, 3),
                             __builtin_shufflevector(second, second, 0, 1, 0, 1),
                             __builtin_shufflevector(second, second, 2, 3, 2, 3)};
        };
        const auto write = [=](int i, const Four &x) { store(frames + 4 * i, x); };
        const auto writeFour = [=](int i, const FourTimes &x) {
            for (int k = 0; k < 4; ++k)
                store(frames + 4 * (i + k), x.at[k]);
        };
        run(up_, count, read, readFour, write, writeFour);
    }

    // 2 x count frames in, count samples per channel out, times gain.
    void down(float *left, float *right, const float *frames, int count, float gain) noexcept {
        const float half = 0.5f * gain;
        const auto read = [=](int i) { return load(frames + 4 * i); };
        const auto readFour = [=](int i) {
            return FourTimes{load(frames + 4 * i), load(frames + 4 * i + 4),
                             load(frames + 4 * i + 8), load(frames + 4 * i + 12)};
        };
        const auto write = [=](int i, const Four &x) {
            left[i] = half * (x[0] + x[2]);
            right[i] = half * (x[1] + x[3]);
        };
        const auto writeFour = [=](int i, const FourTimes &x) {
            const auto sums = [](const Four &a, const Four &b) {
                return __builtin_shufflevector(a, b, 0, 1, 4, 5) +
                       __builtin_shufflevector(a, b, 2, 3, 6, 7);
            };
            const Four first = sums(x.at[0], x.at[1]);
            const Four second = sums(x.at[2], x.at[3]);
            store(left + i, half * __builtin_shufflevector(first, second, 0, 2, 4, 6));
            store(right + i, half * __builtin_shufflevector(first, second, 1, 3, 5, 7));
        };
        run(down_, count, read, readFour, write, writeFour);
    }

  private:
    // Four floats in one register: a frame for the even and one for the odd chain. The compiler has it
    // on 64-bit and on 32-bit ARM.
    using Four = float __attribute__((vector_size(16)));
    struct FourTimes {
        Four at[4];
    };
    [[nodiscard]] static inline Four load(const float *from) noexcept {
        Four x;
        std::memcpy(&x, from, sizeof(x));
        return x;
    }
    static inline void store(float *to, const Four &x) noexcept { std::memcpy(to, &x, sizeof(x)); }
    // Keeps the compiler from fusing the product with the sum behind it. That would round these floats
    // differently from HIIR, and the amplifier, driven far into clipping, makes such errors up to
    // 100 times louder.
    [[nodiscard]] static inline Four rounded(Four product) noexcept {
#if defined(__ARM_NEON)
        __asm__("" : "+w"(product));
#endif
        return product;
    }

    struct Chain {
        std::array<std::array<float, 4>, sections> coefs{};
        // The last input of every section, then the output of the last one.
        std::array<std::array<float, 4>, sections + 1> links{};
    };

    // Every section waits for the one before it, but not for those behind it. So they work on a slope:
    // while section s has sample n, section s - 1 already has sample n + 1. The arithmetic is that of
    // one sample after the other; only the waiting is gone.
    struct Slope {
        Four newest[sections + 1]; // of every link
        Four before[sections + 1];
        Four coefs[sections];

        inline void step(int section) noexcept {
            const Four rise = (newest[section] - newest[section + 1]) * coefs[section];
            const Four out = before[section] + rounded(rise);
            before[section + 1] = newest[section + 1];
            newest[section + 1] = out;
        }
        // From the back, so that each still finds what the last turn left.
        template <int First, int Last> inline void steps() noexcept {
            step(Last);
            if constexpr (Last > First)
                steps<First, Last - 1>();
        }
        // One turn: sections Last to 0, the first one on a new sample.
        template <int Last> inline void turn(const Four &x) noexcept {
            if constexpr (Last > 0)
                steps<1, Last>();
            before[0] = newest[0];
            newest[0] = x;
            step(0);
        }
    };
    // Turns 0 to Last, while only the front sections have a sample.
    template <int Last, typename Read> static inline void start(Slope &slope, const Read &read) {
        if constexpr (Last > 0)
            start<Last - 1>(slope, read);
        slope.template turn<Last>(read(Last));
    }
    // The last turns, for which only the sections from First on still have one.
    template <int First, typename Write>
    static inline void finish(Slope &slope, int count, const Write &write) {
        if constexpr (First < sections) {
            slope.template steps<First, sections - 1>();
            write(count - sections + First, slope.newest[sections]);
            finish<First + 1>(slope, count, write);
        }
    }

    // read(i) is the chain's input i, write(i, y) takes its output i; the other two do four at once.
    template <typename Read, typename ReadFour, typename Write, typename WriteFour>
    [[gnu::always_inline]] static inline void run(Chain &chain, int count, const Read &read,
                                                  const ReadFour &readFour, const Write &write,
                                                  const WriteFour &writeFour) noexcept {
        Slope slope;
        static_assert(sizeof(slope.newest) == sizeof(chain.links));
        std::memcpy(slope.newest, chain.links.data(), sizeof(slope.newest));
        std::memcpy(slope.before, chain.links.data(), sizeof(slope.before));
        std::memcpy(slope.coefs, chain.coefs.data(), sizeof(slope.coefs));

        constexpr int last = sections - 1;
        if (count < sections) { // too short for a slope: one sample after the other
            for (int i = 0; i < count; ++i) {
                slope.before[0] = slope.newest[0];
                slope.newest[0] = read(i);
                for (int s = 0; s < sections; ++s)
                    slope.step(s);
                write(i, slope.newest[sections]);
            }
        } else {
            start<last - 1>(slope, read);
            int i = last;
            // Four turns at a time: the values change places in every turn.
            for (; i + 4 <= count; i += 4) {
                const FourTimes in = readFour(i);
                FourTimes out;
                for (int k = 0; k < 4; ++k) {
                    slope.template turn<last>(in.at[k]);
                    out.at[k] = slope.newest[sections];
                }
                writeFour(i - last, out);
            }
            for (; i < count; ++i) {
                slope.template turn<last>(read(i));
                write(i - last, slope.newest[sections]);
            }
            finish<1>(slope, count, write);
        }
        std::memcpy(chain.links.data(), slope.newest, sizeof(slope.newest));
    }

    Chain up_;
    Chain down_;
};

} // namespace analog::shared
