#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// FIELDS ON WHICH A DIFFERENCE IS EXACT, for the identities of the vector derivative.
//
// An identity between derivatives is tested best where its derivatives carry no
// truncation error: then a tight threshold decides, and a term that is wrong or missing
// shows at its full size. The central scheme of order 4 is exact on polynomials of a
// degree up to 4, so the components of the fields here are polynomials of degree 2 or 3
// with all their monomials up to degree 2, and the step is a coarse 1/4, exactly
// representable, which keeps the rounding of nested differences small in float too.
//
//     polynomial<N>      a polynomial of degree 2 in N variables, every coefficient drawn
//     cubic<N>           the same plus one monomial of degree 3
//     coarse             the step 1/4
//     d1(f), d2(f)       the first and the second derivative of s -> f(s) at s = 0 by the
//                        central schemes of order 4: d1 exact up to degree 4, d2 up to 5
//     gap(a, b)          the coefficient norm of a - b, which no metric can make vanish
//
// A product of two polynomial<N> is of degree 4: exact. A cubic is for fields that are
// differentiated once or twice without being multiplied.
//
// The coefficients come from a generator of its own: the distributions of <random> give
// other numbers in every standard library.

#include <array>   // std::array
#include <cmath>   // std::sqrt
#include <cstddef> // std::size_t
#include <cstdint> // std::uint64_t

#include "ga/detail/type_t/ga_scalar_t.hpp" // detail::coeff_sq
#include "ga/ga_value_t.hpp"                // value_t

namespace polynomial_fields {

using hd::ga::value_t;

inline constexpr value_t coarse = 0.25;

// the numbers in [-1, 1) a test draws, the same on every platform
struct draws {
    std::uint64_t state;
    value_t operator()()
    {
        state = state * 6364136223846793005u + 1442695040888963407u;
        return value_t(double(state >> 11) * 0x1.0p-53 * 2.0 - 1.0);
    }
};

template <std::size_t N> struct polynomial {
    value_t constant{};
    std::array<value_t, N> linear{};
    std::array<std::array<value_t, N>, N> quadratic{};

    explicit polynomial(draws& draw) : constant(draw())
    {
        for (auto& c : linear)
            c = draw();
        for (auto& row : quadratic)
            for (auto& c : row)
                c = draw();
    }
    value_t operator()(std::array<value_t, N> const& x) const
    {
        value_t sum = constant;
        for (std::size_t i = 0; i < N; ++i) {
            sum += linear[i] * x[i];
            for (std::size_t j = 0; j < N; ++j)
                sum += quadratic[i][j] * x[i] * x[j];
        }
        return sum;
    }
};

template <std::size_t N> struct cubic {
    polynomial<N> lower;
    value_t third{};

    explicit cubic(draws& draw) : lower(draw), third(draw()) {}
    value_t operator()(std::array<value_t, N> const& x) const
    {
        // x0 x1 x2, or x0^2 x1 in the plane; the last variable once more with four
        value_t top = x[0] * x[1] * (N > 2 ? x[N - 2] : x[0]);
        if constexpr (N > 3) top += x[0] * x[N - 1] * x[N - 1];
        return lower(x) + third * top;
    }
};

template <typename F> auto d1(F&& f, value_t h = coarse)
{
    return (value_t(1.0) / (value_t(12.0) * h)) *
           (f(value_t(-2.0) * h) - f(value_t(2.0) * h) + value_t(8.0) * (f(h) - f(-h)));
}

template <typename F> auto d2(F&& f, value_t h = coarse)
{
    return (value_t(1.0) / (value_t(12.0) * h * h)) *
           (value_t(16.0) * (f(h) + f(-h)) -
            (f(value_t(2.0) * h) + f(value_t(-2.0) * h)) -
            value_t(30.0) * f(value_t(0.0)));
}

template <typename A, typename B> double gap(A const& a, B const& b)
{
    return std::sqrt(double(value_t(hd::ga::detail::coeff_sq(a - b))));
}

} // namespace polynomial_fields
