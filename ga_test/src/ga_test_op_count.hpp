#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// HOW MANY MULTIPLICATIONS AND ADDITIONS AN OPERATION EVALUATES, counted while it runs.
//
// counted is a number that behaves as value_t does and reports every operation it takes
// part in. A value type built from it (Vec3d<counted>, MVec3dp_E<counted>, ...) goes
// through the library's own products and sandwiches, so what is counted is the code
// itself, not a formula about it:
//
//     op_count::ops const n = op_count::count([&] { return rotate(v, R); });
//     CHECK(n == op_count::ops{.mul = 28, .add = 20});
//
// A subtraction counts as an addition. A sign change is counted apart (neg) and left out
// of the comparison: the compiler folds it into the operation beside it. So is a
// division.
//
// A count says what the source asks for, before the compiler removes a common expression
// or joins a multiplication and an addition. It decides whether one form NEEDS less than
// another, on every platform alike; how long either takes is a bench's question.
//
// Two checks are built on it:
//
// - check_products() holds a product to the terms its algebra gives it. For operands of
//   two types, every pair of basis blades whose product is not zero is one term: as many
//   multiplications, and one addition less than terms for every coefficient of the
//   result. The pairs are found with the product itself on the blades, in value_t, so no
//   count is written down. A product that multiplies by a zero, or forms a term twice,
//   needs more.
//
// - the counts of the sandwiches are pinned in the tests, for one object and, with
//   count_batch(), for a list. A smaller one is an improvement: update the number.
/////////////////////////////////////////////////////////////////////////////////////////

#include <array>
#include <compare>
#include <cstddef>
#include <cstring>
#include <ostream>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

#include "doctest/doctest.h"

#include "ga/detail/type_t/ga_type_tags.hpp" // numeric_type, enable_numeric_type
#include "ga/ga_value_t.hpp"                 // value_t

namespace op_count {

using hd::ga::value_t;

struct ops {
    long mul{0};
    long add{0}; // additions and subtractions
    long neg{0}; // sign changes, not compared
    long div{0}; // divisions, not compared

    friend bool operator==(ops const& a, ops const& b)
    {
        return a.mul == b.mul && a.add == b.add;
    }
    friend std::ostream& operator<<(std::ostream& os, ops const& n)
    {
        return os << n.mul << " multiplications, " << n.add << " additions (" << n.neg
                  << " sign changes, " << n.div << " divisions)";
    }
};

inline ops tally; // since the last count()

struct counted {
    value_t v{};

    counted() = default;
    template <typename N>
        requires(std::is_arithmetic_v<N>)
    constexpr counted(N n) : v(static_cast<value_t>(n))
    {
    }

    friend counted operator*(counted a, counted b)
    {
        ++tally.mul;
        return a.v * b.v;
    }
    friend counted operator+(counted a, counted b)
    {
        ++tally.add;
        return a.v + b.v;
    }
    friend counted operator-(counted a, counted b)
    {
        ++tally.add;
        return a.v - b.v;
    }
    friend counted operator/(counted a, counted b)
    {
        ++tally.div;
        return a.v / b.v;
    }
    friend counted operator-(counted a)
    {
        ++tally.neg;
        return -a.v;
    }
    counted& operator*=(counted b) { return *this = *this * b; }
    counted& operator+=(counted b) { return *this = *this + b; }
    counted& operator-=(counted b) { return *this = *this - b; }
    counted& operator/=(counted b) { return *this = *this / b; }

    friend bool operator==(counted a, counted b) { return a.v == b.v; }
    friend auto operator<=>(counted a, counted b) { return a.v <=> b.v; }
};

// what evaluating f() takes
template <typename F> ops count(F&& f)
{
    tally = ops{};
    (void)f();
    return tally;
}

// what an operation on a list of objects takes once, and for every object in it: f(n)
// evaluates it for n objects
struct batch_ops {
    ops once;
    ops each;
};
template <typename F> batch_ops count_batch(F&& f)
{
    ops const one = count([&] { return f(1); });
    ops const two = count([&] { return f(2); });
    return {{2 * one.mul - two.mul, 2 * one.add - two.add, 2 * one.neg - two.neg,
             2 * one.div - two.div},
            {two.mul - one.mul, two.add - one.add, two.neg - one.neg, two.div - one.div}};
}

/////////////////////////////////////////////////////////////////////////////////////////
// a value type with another number type: of<vec3d> is Vec3d<counted>
/////////////////////////////////////////////////////////////////////////////////////////

template <typename X> struct rebind;
template <template <typename, typename> typename S, typename T, typename Tag>
struct rebind<S<T, Tag>> {
    using type = S<counted, Tag>;
};
template <typename X> using of = typename rebind<X>::type;

template <typename X> inline constexpr std::size_t n_coeff = sizeof(X) / sizeof(value_t);

// an object of type X (over value_t or counted) from a function of the coefficient's
// index
template <typename X, typename F> X build(F&& f)
{
    return [&]<std::size_t... I>(std::index_sequence<I...>) {
        return X(f(I)...);
    }(std::make_index_sequence<n_coeff<X>>{});
}

// an object in general position, over counted: of<X> with coefficients that are not zero
template <typename X> of<X> general()
{
    return build<of<X>>([](std::size_t i) { return counted(0.25 * double(i) + 0.5); });
}

/////////////////////////////////////////////////////////////////////////////////////////
// the terms of a product of A and B, by its value on the basis blades
/////////////////////////////////////////////////////////////////////////////////////////

template <typename A, typename B, typename F> ops terms(F const& product)
{
    using R = decltype(product(std::declval<A>(), std::declval<B>()));
    static_assert(std::is_trivially_copyable_v<R>);
    std::array<long, n_coeff<R>> per_coefficient{};
    for (std::size_t i = 0; i < n_coeff<A>; ++i) {
        for (std::size_t j = 0; j < n_coeff<B>; ++j) {
            A const a = build<A>([&](std::size_t k) { return value_t(k == i ? 1 : 0); });
            B const b = build<B>([&](std::size_t k) { return value_t(k == j ? 1 : 0); });
            R const r = product(a, b);
            std::array<value_t, n_coeff<R>> c{};
            std::memcpy(c.data(), &r, sizeof(R));
            for (std::size_t k = 0; k < c.size(); ++k) {
                if (c[k] != value_t(0)) ++per_coefficient[k];
            }
        }
    }
    ops n;
    for (long const t : per_coefficient) {
        n.mul += t;
        n.add += (t > 0) ? t - 1 : 0;
    }
    return n;
}

// the value types of an algebra, to go through in pairs
template <typename... X> struct types {};

// A product as check_products() takes it, an expression of a and b that a test writes
// where the algebra's functions are visible: OP_COUNT_PRODUCT(wdg(a, b)). It exists for
// the operands the library has the product for.
#define OP_COUNT_PRODUCT(...)                                                            \
    [](auto const& a, auto const& b)                                                     \
        requires requires { __VA_ARGS__; }                                               \
    { return __VA_ARGS__; }

// Holds product(a, b) to its terms for every pair of the value types it takes. Returns
// the number of pairs, for the test to see that they were visited: a product whose name
// is not visible where the test writes it takes none.
template <typename... X, typename F>
int check_products(types<X...>, std::string_view name, F const& product)
{
    int pairs = 0;
    auto const pair = [&]<typename A, typename B>() {
        if constexpr (requires(of<A> const& a, of<B> const& b) { product(a, b); }) {
            auto const a = general<A>();
            auto const b = general<B>();
            ops const evaluated = count([&] { return product(a, b); });
            INFO(std::string(name), ", ", n_coeff<A>, " x ", n_coeff<B>,
                 " coefficients, pair ", pairs);
            CHECK(evaluated == terms<A, B>(product));
            ++pairs;
        }
    };
    auto const row = [&]<typename A>() { (pair.template operator()<A, X>(), ...); };
    (row.template operator()<X>(), ...);
    return pairs;
}

} // namespace op_count

template <> inline constexpr bool hd::ga::enable_numeric_type<op_count::counted> = true;
static_assert(hd::ga::numeric_type<op_count::counted>);
static_assert(!hd::ga::numeric_type<op_count::ops>); // not without being enabled
