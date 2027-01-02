#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// THE WEDGE AND THE REGRESSIVE WEDGE THROUGH EACH OTHER, by rules analogous to De
// Morgan's laws, with either of the two complements (ga_docu.pdf, "The complement"):
//
//     rwdg(a, b)         = l_cmpl( wdg(r_cmpl(a), r_cmpl(b)) )     meet_by_right
//                        = r_cmpl( wdg(l_cmpl(a), l_cmpl(b)) )     meet_by_left
//
//     r_cmpl(rwdg(a, b)) = wdg(r_cmpl(a), r_cmpl(b))               right_of_meet
//     l_cmpl(rwdg(a, b)) = wdg(l_cmpl(a), l_cmpl(b))               left_of_meet
//
//     wdg(a, b)          = r_cmpl( rwdg(l_cmpl(a), l_cmpl(b)) )    join_by_left
//                        = l_cmpl( rwdg(r_cmpl(a), r_cmpl(b)) )    join_by_right
//
// Both sides are linear in a and in b, so every pair of basis blades covers every pair
// of multivectors. The typed overloads are held to the full multivector's by the
// generated cross-checks.
//
// The falsifier takes the right complement on both sides. Applied twice it returns
// (-1)^(k(n-k)) times an element of grade k, so in an even dimension the sign is wrong
// where the result has an odd grade, and in an odd dimension the two complements are the
// same function. A test on bivectors alone does not see the difference in 4D.
/////////////////////////////////////////////////////////////////////////////////////////

#include <cstddef>

#include "doctest/doctest.h"

#include "ga_test_transwedge.hpp" // the basis blades as full multivectors

namespace de_morgan {

// on how many ordered pairs of basis blades each equation fails, and how many pairs have
// a wedge and a regressive wedge different from zero
struct counts {
    std::size_t joins{};
    std::size_t meets{};
    std::size_t meet_by_right{};
    std::size_t meet_by_left{};
    std::size_t right_of_meet{};
    std::size_t left_of_meet{};
    std::size_t join_by_left{};
    std::size_t join_by_right{};
    std::size_t meet_one_sided{}; // falsifier: r_cmpl( wdg(r_cmpl(a), r_cmpl(b)) )
    std::size_t join_one_sided{}; // falsifier: r_cmpl( rwdg(r_cmpl(a), r_cmpl(b)) )
};

// lc / rc: the left and the right complement (cmpl for both in an odd dimension), join /
// meet: the wedge and the regressive wedge, all on the full multivector M of dimension n
template <typename M, std::size_t n, typename LC, typename RC, typename J, typename R>
counts mismatches(LC lc, RC rc, J join, R meet)
{
    constexpr std::size_t N = std::size_t(1) << n;
    counts c;
    for (std::size_t i = 0; i < N; ++i) {
        for (std::size_t j = 0; j < N; ++j) {
            M const a = transwedge::basis_blade<M, N>(i);
            M const b = transwedge::basis_blade<M, N>(j);
            M const la = lc(a), lb = lc(b);
            M const ra = rc(a), rb = rc(b);
            M const a_join_b = join(a, b);
            M const a_meet_b = meet(a, b);

            if (a_join_b != M{}) ++c.joins;
            if (a_meet_b != M{}) ++c.meets;

            if (a_meet_b != M(lc(join(ra, rb)))) ++c.meet_by_right;
            if (a_meet_b != M(rc(join(la, lb)))) ++c.meet_by_left;

            if (M(rc(a_meet_b)) != M(join(ra, rb))) ++c.right_of_meet;
            if (M(lc(a_meet_b)) != M(join(la, lb))) ++c.left_of_meet;

            if (a_join_b != M(rc(meet(la, lb)))) ++c.join_by_left;
            if (a_join_b != M(lc(meet(ra, rb)))) ++c.join_by_right;

            if (a_meet_b != M(rc(join(ra, rb)))) ++c.meet_one_sided;
            if (a_join_b != M(rc(meet(ra, rb)))) ++c.join_one_sided;
        }
    }
    return c;
}

// the six equations hold on every pair. The wedge of two basis blades is not zero where
// no basis vector is in both, the regressive wedge where each is in at least one of them:
// 3^n pairs each, and a product that were zero everywhere would be seen here
inline void check_identities(counts const& c, std::size_t three_to_the_n)
{
    CHECK(c.joins == three_to_the_n);
    CHECK(c.meets == three_to_the_n);
    CHECK(c.meet_by_right == 0);
    CHECK(c.meet_by_left == 0);
    CHECK(c.right_of_meet == 0);
    CHECK(c.left_of_meet == 0);
    CHECK(c.join_by_left == 0);
    CHECK(c.join_by_right == 0);
}

} // namespace de_morgan
