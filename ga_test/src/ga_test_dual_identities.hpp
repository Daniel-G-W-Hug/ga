#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// THE DUAL LINKS THE WEDGE PRODUCTS AND THE DOT PRODUCT (ga_docu.pdf, "The dual"). For
// the right dual of every algebra, the bulk dual in PGA:
//
//     dual(wdg(a, b))      = rwdg(dual(a), dual(b))              dual_of_first
//     wdg(a, dual(b))      = wdg(dot(a, b), I)                   first_with_dual
//     rwdg(a, dual(b))     = dot(a, b)                           second_with_dual
//
// and for the right weight dual, where the library has the regressive dot product, in PGA
// and in CGA, where the weight dual is called the antidual:
//
//     wdual(rwdg(a, b))    = wdg(wdual(a), wdual(b))             dual_of_first
//     rwdg(a, wdual(b))    = rwdg(rdot(a, b), 1)                 first_with_dual
//     wdg(a, wdual(b))     = rdot(a, b)                          second_with_dual
//
// The second set is the first one with the two wedge products, the two dot products and
// the two neutral elements exchanged, so one function checks both. The equations with a
// dot product hold for a and b of equal grade.
//
// Both sides are linear in a and in b, so every pair of basis blades covers every pair
// of multivectors. The typed overloads are held to the full multivector's by the
// generated cross-checks.
//
// Falsifiers: the left dual in the place of the right one on the left-hand side has the
// wrong sign where the product has an odd grade, in an even dimension; in an odd one the
// two duals are the same function. And at unequal grades the dot product is zero, while
// the product with the dual is not wherever one blade is contained in the other.
/////////////////////////////////////////////////////////////////////////////////////////

#include "doctest/doctest.h"

#include "ga_test_transwedge.hpp" // the basis blades as full multivectors

#include <cstddef>

namespace dual_identities {

// on how many ordered pairs of basis blades each equation fails, and how many pairs have
// a product with a dual, and a dot product, different from zero
struct counts {
    std::size_t images{};
    std::size_t dots{};
    std::size_t dual_of_first{};
    std::size_t first_with_dual{};
    std::size_t second_with_dual{};
    std::size_t left_dual{};      // falsifier: left dual of first(a, b)
    std::size_t first_unequal{};  // falsifier: first_with_dual at unequal grades
    std::size_t second_unequal{}; // falsifier: second_with_dual at unequal grades
};

// unit: I for the dual, 1 for the weight dual; ld / rd: the left and the right dual (one
// function for both in an odd dimension); first, second and scalar: wdg, rwdg and dot for
// the dual, or rwdg, wdg and rdot for the weight dual. All on the full multivector M of
// dimension n
template <typename M, std::size_t n, typename LD, typename RD, typename F, typename S,
          typename D>
counts mismatches(M const& unit, LD ld, RD rd, F first, S second, D scalar)
{
    constexpr std::size_t N = std::size_t(1) << n;
    counts c;
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = 0; j < N; ++j) {
            M const a = transwedge::basis_blade<M, N>(i);
            M const b = transwedge::basis_blade<M, N>(j);
            M const a_dual = rd(a);
            M const b_dual = rd(b);
            M const ab = first(a, b);
            M const ab_dual = rd(ab);
            M const product_of_duals = second(a_dual, b_dual);

            if (ab_dual != M{}) ++c.images;
            if (ab_dual != product_of_duals) ++c.dual_of_first;
            if (M(ld(ab)) != product_of_duals) ++c.left_dual;

            M const a_dot_b = scalar(a, b);
            bool const first_fails = M(first(a, b_dual)) != M(first(a_dot_b, unit));
            bool const second_fails = M(second(a, b_dual)) != a_dot_b;

            if (transwedge::grade_of(i, n) == transwedge::grade_of(j, n)) {
                if (a_dot_b != M{}) ++c.dots;
                if (first_fails) ++c.first_with_dual;
                if (second_fails) ++c.second_with_dual;
            }
            else {
                if (first_fails) ++c.first_unequal;
                if (second_fails) ++c.second_unequal;
            }
        }
    }
    return c;
}

// the three equations hold on every pair. Over m basis vectors, all n of them for a
// non-degenerate metric and the n - 1 Euclidean ones for PGA, 3^m pairs have a product
// with a dual different from zero and 2^m a dot product; a function that were zero
// everywhere would be seen here
inline void check_identities(counts const& c, std::size_t three_to_the_m,
                             std::size_t two_to_the_m)
{
    CHECK(c.images == three_to_the_m);
    CHECK(c.dots == two_to_the_m);
    CHECK(c.dual_of_first == 0);
    CHECK(c.first_with_dual == 0);
    CHECK(c.second_with_dual == 0);
}

} // namespace dual_identities
