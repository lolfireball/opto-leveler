#pragma once

// lolfireball: a constant linear circuit with one input and one output, brought to its shortest
// form. Any set of node equations with N capacitors is the same discrete system as one recursion of
// order N, so nothing is approximated; only the rounding differs.

#include "components/math/SquareMatrix.h"

#include <array>
#include <cstddef>

namespace analog::math {

// Per sample: out = c state + d in, then state = a state + b in.
template <std::size_t N> struct LinearSystem {
    SquareMatrix<N> a{};
    std::array<double, N> b{};
    std::array<double, N> c{};
    double d = 0.0;
};

// out[n] = b0 in[n] + ... + bN in[n - N] - a1 out[n - 1] - ... - aN out[n - N]
template <std::size_t N> struct Recursion {
    std::array<double, N + 1> b{};
    std::array<double, N + 1> a{}; // a[0] is 1
};

// Characteristic polynomial and numerator by Faddeev and LeVerrier.
template <std::size_t N>
[[nodiscard]] Recursion<N> recursionOf(const LinearSystem<N> &system) noexcept {
    Recursion<N> out;
    out.a[0] = 1.0;
    out.b[0] = system.d;
    SquareMatrix<N> adjugate{}; // coefficient matrix of z^(N - k) in adj(z I - a)
    for (std::size_t i = 0; i < N; ++i)
        adjugate[i][i] = 1.0;
    for (std::size_t k = 1; k <= N; ++k) {
        double through = 0.0;
        for (std::size_t i = 0; i < N; ++i)
            for (std::size_t j = 0; j < N; ++j)
                through += system.c[i] * adjugate[i][j] * system.b[j];
        SquareMatrix<N> next{};
        double trace = 0.0;
        for (std::size_t i = 0; i < N; ++i) {
            for (std::size_t j = 0; j < N; ++j)
                for (std::size_t m = 0; m < N; ++m)
                    next[i][j] += system.a[i][m] * adjugate[m][j];
            trace += next[i][i];
        }
        out.a[k] = -trace / static_cast<double>(k);
        out.b[k] = through + system.d * out.a[k];
        for (std::size_t i = 0; i < N; ++i)
            next[i][i] += out.a[k];
        adjugate = next;
    }
    return out;
}

// The same recursion for a circuit that lets no DC through, so its b add up to 0. The memories hold
// running sums, which saves an operation and keeps slow poles precise. For an input that has b0 in it:
//   out = in + sum[0]
//   sum[k] = sum[k + 1] + byIn[k] in + byOut[k] out;  the last one: sum[N - 1] += byOut[N - 1] out
template <std::size_t N> struct RunningSums {
    std::array<double, N> byIn{};
    std::array<double, N> byOut{};
};
template <std::size_t N>
[[nodiscard]] RunningSums<N> runningSumsOf(const Recursion<N> &recursion) noexcept {
    RunningSums<N> out;
    double in = 1.0;
    double back = -1.0;
    for (std::size_t k = 0; k < N; ++k) {
        in += recursion.b[k + 1] / recursion.b[0];
        back -= recursion.a[k + 1];
        out.byIn[k] = k + 1 < N ? in : 0.0;
        out.byOut[k] = back;
    }
    return out;
}

} // namespace analog::math
