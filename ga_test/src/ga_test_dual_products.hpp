#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// THE DUALS AS PRODUCTS (ga_docu.pdf, "The dual"). The library computes a dual as the
// complement of the metric's image. The same element is the product of the reverse with
// the neutral element of the OTHER product:
//
//     right dual(A)         = rev(A) * I                 right
//     left dual(A)          = I * rev(A)                 left
//
//     right weight dual(A)  = rgpr(rrev(A), 1)           right
//     left weight dual(A)   = rgpr(1, rrev(A))           left
//
// The first pair holds in every algebra, with the bulk dual in PGA; the second where the
// library has the regressive geometric product, in PGA and in CGA, where the weight dual
// is called the antidual. In an odd dimension the left and the right dual are one
// function, and both products return it.
//
// Every side is linear in A, so the basis blades cover every multivector. The typed
// overloads are held to the full multivector's by the generated cross-checks.
//
// Falsifiers: the product without the reverse has the wrong sign at the grades the
// reverse negates, and the product from the wrong side at the odd grades of an even
// dimension.
/////////////////////////////////////////////////////////////////////////////////////////

#include <cstddef>

#include "doctest/doctest.h"

#include "ga_test_transwedge.hpp" // the basis blades as full multivectors

namespace dual_products {

// how many basis blades have a dual different from zero, and on how many each equation
// fails
struct counts {
    std::size_t duals{};
    std::size_t right{};
    std::size_t left{};
    std::size_t no_reverse{}; // falsifier: product(A, unit) for the right dual
    std::size_t wrong_side{}; // falsifier: product(unit, reverse(A)) for the right dual
};

// unit: I for the geometric product, 1 for the regressive one; ld / rd: the left and the
// right dual (one function for both in an odd dimension); reverse and product: rev and
// the geometric product, or rrev and rgpr. All on the full multivector M of dimension n
template <typename M, std::size_t n, typename LD, typename RD, typename R, typename P>
counts mismatches(M const& unit, LD ld, RD rd, R reverse, P product)
{
    constexpr std::size_t N = std::size_t(1) << n;
    counts c;
    for (std::size_t i = 0; i < N; ++i) {
        M const a = transwedge::basis_blade<M, N>(i);
        M const a_rev = reverse(a);
        M const right_dual = rd(a);
        M const left_dual = ld(a);

        if (right_dual != M{}) ++c.duals;
        if (right_dual != M(product(a_rev, unit))) ++c.right;
        if (left_dual != M(product(unit, a_rev))) ++c.left;

        if (right_dual != M(product(a, unit))) ++c.no_reverse;
        if (right_dual != M(product(unit, a_rev))) ++c.wrong_side;
    }
    return c;
}

// both equations hold on every blade. A non-degenerate metric gives every blade a dual,
// the metric of PGA half of them: those without the projective basis vector a bulk dual,
// those with it a weight dual
inline void check_identities(counts const& c, std::size_t duals)
{
    CHECK(c.duals == duals);
    CHECK(c.right == 0);
    CHECK(c.left == 0);
}

} // namespace dual_products
