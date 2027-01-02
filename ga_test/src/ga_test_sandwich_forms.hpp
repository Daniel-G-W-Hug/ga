#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// Every form of rotate / move* against the two products of the sandwich: one object, a
// std::vector of them, and written into existing memory, other memory and the objects'
// own. One object is moved by the sandwich written out, many by the versor's matrix.
//
//   exact()     on small integers. Every form is a polynomial with integer coefficients
//               in the versor's and the object's numbers, so on integers it is computed
//               without rounding, in double and in float, with and without fused
//               multiply-add, by every compiler: the forms agree EXACTLY or one is wrong.
//               The versors are any numbers, no unit versors: that the result is scaled
//               by the square of the versor's weight is part of what is compared
//
//   rounding()  what a form loses to rounding: evaluated in float and compared with the
//               two products in double, for unit versors
/////////////////////////////////////////////////////////////////////////////////////////

#include <algorithm> // std::max
#include <cmath>     // std::sqrt
#include <cstddef>   // std::size_t
#include <limits>    // std::numeric_limits
#include <random>    // std::mt19937_64
#include <span>      // std::span
#include <vector>    // std::vector

#include "ga/detail/type_t/ga_scalar_t.hpp" // detail::coeff_sq
#include "ga/ga_value_t.hpp"                // value_t

namespace sandwich_forms {

using hd::ga::value_t;

// draws from the engine's bits: a standard distribution differs between the libraries
struct draws {
    std::mt19937_64 gen{20270102};
    value_t integer() { return value_t(int(gen() % 19) - 9); }      // -9 ... 9
    double real() { return double(gen() >> 11) * 0x1.0p-52 - 1.0; } // [-1, 1)
};

template <typename X> bool same_numbers(X const& a, X const& b)
{
    return value_t(hd::ga::detail::coeff_sq(X(a - b))) == value_t(0.0);
}

struct mismatches {
    std::size_t one{}, list{}, memory{}, in_place{};
    bool none() const { return one + list + memory + in_place == 0; }
};

// two(x, V): the two products; one(x, V): one object; list(xs, V): a std::vector of them;
// into(xs, V, out): into existing memory
template <typename Versor, typename Object, typename Two, typename One, typename List,
          typename Into>
mismatches exact(Versor versor, Object object, Two two, One one, List list, Into into)
{
    mismatches m;
    for (int rep = 0; rep < 60; ++rep) {
        auto const V = versor();
        using X = decltype(object());
        std::vector<X> in;
        for (int k = 0; k < 7; ++k)
            in.push_back(object());
        std::vector<X> const moved = list(in, V);
        std::vector<X> out(in.size()), own = in;
        into(std::span<X const>(in), V, std::span<X>(out));
        into(std::span<X const>(own), V, std::span<X>(own));
        for (std::size_t k = 0; k < in.size(); ++k) {
            X const want = two(in[k], V);
            m.one += !same_numbers(X(one(in[k], V)), want);
            m.list += moved.size() != in.size() || !same_numbers(moved[k], want);
            m.memory += !same_numbers(out[k], want);
            m.in_place += !same_numbers(own[k], want);
        }
    }
    return m;
}

// a form's distance from the exact result, in units of float's epsilon times its size
struct loss {
    double sum{}, worst{};
    std::size_t n{};
    template <typename XF, typename XD> void add(XF const& got, XD const& want)
    {
        double const e = std::sqrt(double(hd::ga::detail::coeff_sq(XD(XD(got) - want))) /
                                   double(hd::ga::detail::coeff_sq(want))) /
                         double(std::numeric_limits<float>::epsilon());
        sum += e * e;
        worst = std::max(worst, e);
        ++n;
    }
    double rms() const { return std::sqrt(sum / double(n)); }
};
struct losses {
    loss two, one, list;
};

// versor() and object() give float values; two accepts float and double, list a
// std::vector
template <typename VersorD, typename XD, typename Versor, typename Object, typename Two,
          typename One, typename List>
losses rounding(Versor versor, Object object, Two two, One one, List list)
{
    losses l;
    for (int rep = 0; rep < 20000; ++rep) {
        auto const V = versor();
        auto const x = object();
        XD const want = two(XD(x), VersorD(V));
        l.two.add(two(x, V), want);
        l.one.add(one(x, V), want);
        l.list.add(list(std::vector{x}, V)[0], want);
    }
    return l;
}

} // namespace sandwich_forms
