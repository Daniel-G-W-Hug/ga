#pragma once

// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// THE DEFINING PROPERTIES OF THE BASIC OPERATIONS (ga_docu.pdf, section "Basics"),
// checked for every algebra by the same functions.
//
// An algebra is passed as a struct A: its documented basis and vector metric, which are
// the independent input of the checks, and its operations on the full multivector.
//
//     M, n                 the full multivector and the dimension
//     names                the basis blades in storage order, each as the digits of its
//                          vectors in the order of their wedge product, "" for the
//                          scalar: "41" is e4 ^ e1
//     g(i, j)              the metric of the basis vectors, counted from 0
//     det                  the determinant of g
//     constants()          the library's named basis elements in the same order
//     parts()              the multivector 1, 2, 3, ... built from its graded parts
//     G(), rG()            the exported extended metric and, where it exists, the
//                          regressive one
//     vec_g()              the exported metric of the basis vectors, a part of G()
//     one(), I()           the neutral elements
//     lc, rc, ld, rd       the left and the right complement and dual (one function for
//                          both in an odd dimension); the bulk dual in PGA
//     lwd, rwd             the weight duals of PGA, the antiduals of CGA
//     gi, rev, conj, rrev  the grade involution and the reverses
//     w, rw, gp, rgp       the wedge and the geometric products
//     dot, rdot, lcon, rcon   the dot products and the contractions a << b, b >> a
//     bulk, weight, nrm_sq where the algebra has them
//     twdg1, rtwdg1        the typed transwedge products of order one
//     graded()             a tuple with one general object of every grade
//     project, reject      the typed projections and rejections
//
// What an algebra does not have, its struct leaves out, and the checks that need it are
// skipped by a requires expression.
//
// An equation linear in its arguments holds for all multivectors when it holds for the
// basis blades, so the checks run over every blade or every pair of blades and count
// the failures. That the operations ARE linear is checked with general multivectors.
// The typed overloads are held to the full multivector's by the generated cross-checks.
/////////////////////////////////////////////////////////////////////////////////////////

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <string_view>
#include <tuple>
#include <vector>

#include "doctest/doctest.h"

#include "ga/detail/ga_solver.hpp"          // lu_solve
#include "ga/detail/type_t/ga_scalar_t.hpp" // detail::coeff_sq

#include "ga_test_transwedge.hpp" // the basis blades as full multivectors

namespace foundations {

using hd::ga::value_t;

/////////////////////////////////////////////////////////////////////////////////////////
// blades, coefficients, and the two loops
/////////////////////////////////////////////////////////////////////////////////////////

template <typename A> inline constexpr std::size_t size = std::size_t(1) << A::n;

template <typename A> typename A::M blade(std::size_t i)
{
    return transwedge::basis_blade<typename A::M, size<A>>(i);
}

// the basis vectors are stored directly after the scalar
template <typename A> typename A::M basis_vector(std::size_t i)
{
    return blade<A>(1 + i);
}

template <typename A> auto coefficients(typename A::M const& u)
{
    return std::bit_cast<std::array<value_t, size<A>>>(u);
}

// the scalar part as a multivector, and the part of grade k (zero for a grade the
// algebra does not have)
template <typename A> typename A::M grade_part(typename A::M const& u, int k)
{
    auto c = coefficients<A>(u);
    for (std::size_t i = 0; i < size<A>; ++i) {
        if (int(transwedge::grade_of(i, A::n)) != k) c[i] = value_t(0.0);
    }
    return std::bit_cast<typename A::M>(c);
}

// on how many basis blades an equation(blade, grade) fails
template <typename A, typename F> std::size_t failing_blades(F equation)
{
    std::size_t bad = 0;
    for (std::size_t i = 0; i < size<A>; ++i) {
        if (!equation(blade<A>(i), int(transwedge::grade_of(i, A::n)))) ++bad;
    }
    return bad;
}

// on how many ordered pairs of basis blades an equation(blade, blade, grade, grade) fails
template <typename A, typename F> std::size_t failing_pairs(F equation)
{
    std::size_t bad = 0;
    for (std::size_t i = 0; i < size<A>; ++i) {
        for (std::size_t j = 0; j < size<A>; ++j) {
            if (!equation(blade<A>(i), blade<A>(j), int(transwedge::grade_of(i, A::n)),
                          int(transwedge::grade_of(j, A::n)))) {
                ++bad;
            }
        }
    }
    return bad;
}

// two multivectors without a zero coefficient; small integers, so that every product of
// two of them is exact
template <typename A> typename A::M sample(std::size_t offset)
{
    constexpr std::array<int, 11> values{2, -3, 5, 1, -4, 7, -2, 6, 3, -5, -1};
    std::array<value_t, size<A>> c{};
    for (std::size_t i = 0; i < size<A>; ++i)
        c[i] = value_t(values[(i + offset) % values.size()]);
    return std::bit_cast<typename A::M>(c);
}

// f(u) is the sum of the coefficients of u times the images of the basis blades
template <typename A, typename F> bool is_linear(F f)
{
    using M = typename A::M;
    M const u = sample<A>(0);
    auto const c = coefficients<A>(u);
    M sum{};
    for (std::size_t i = 0; i < size<A>; ++i)
        sum = sum + c[i] * M(f(blade<A>(i)));
    return M(f(u)) == sum;
}

// the same for a product, in both arguments
template <typename A, typename F> bool is_bilinear(F f)
{
    using M = typename A::M;
    M const u = sample<A>(0);
    M const v = sample<A>(4);
    auto const c = coefficients<A>(u);
    auto const d = coefficients<A>(v);
    M sum{};
    for (std::size_t i = 0; i < size<A>; ++i) {
        for (std::size_t j = 0; j < size<A>; ++j)
            sum = sum + (c[i] * d[j]) * M(f(blade<A>(i), blade<A>(j)));
    }
    return M(f(u, v)) == sum;
}

constexpr int sign_of(int exponent) { return exponent % 2 == 0 ? 1 : -1; }

/////////////////////////////////////////////////////////////////////////////////////////
// the basis ("Basis vectors for each modeled algebra")
/////////////////////////////////////////////////////////////////////////////////////////

// the wedge product of the vectors a blade's name lists, read forward or backward
template <typename A> typename A::M named_blade(std::string_view name, bool backward)
{
    typename A::M u = A::one();
    for (std::size_t k = 0; k < name.size(); ++k) {
        char const digit = backward ? name[name.size() - 1 - k] : name[k];
        u = A::w(u, basis_vector<A>(std::size_t(digit - '1')));
    }
    return u;
}

template <typename A> void check_basis(int pseudoscalar_square)
{
    using M = typename A::M;
    M const one = A::one();

    // every component of a multivector belongs to the documented blade, and the
    // library's named constants are these blades
    std::size_t misnamed = 0;
    std::size_t wrong_constants = 0;
    auto const constants = A::constants();
    CHECK(constants.size() == size<A>);
    for (std::size_t i = 0; i < size<A>; ++i) {
        if (named_blade<A>(A::names[i], false) != blade<A>(i)) ++misnamed;
        if (constants[i] != blade<A>(i)) ++wrong_constants;
    }
    CHECK(misnamed == 0);
    CHECK(wrong_constants == 0);

    // the graded parts take their places in the same order
    std::array<value_t, size<A>> counted{};
    for (std::size_t i = 0; i < size<A>; ++i)
        counted[i] = value_t(i + 1);
    CHECK(A::parts() == std::bit_cast<M>(counted));

    // the products of the basis vectors: e_i * e_j + e_j * e_i = 2 g_ij, for i = j the
    // square, and g_ij = e_i . e_j
    std::size_t wrong_squares = 0;
    std::size_t wrong_dots = 0;
    for (std::size_t i = 0; i < A::n; ++i) {
        for (std::size_t j = 0; j < A::n; ++j) {
            M const a = basis_vector<A>(i);
            M const b = basis_vector<A>(j);
            M const g = value_t(A::g(int(i), int(j))) * one;
            if (A::gp(a, b) + A::gp(b, a) != value_t(2.0) * g) ++wrong_squares;
            if (A::dot(a, b) != g) ++wrong_dots;
        }
    }
    CHECK(wrong_squares == 0);
    CHECK(wrong_dots == 0);

    CHECK(A::gp(A::I(), A::I()) == value_t(pseudoscalar_square) * one);
}

/////////////////////////////////////////////////////////////////////////////////////////
// the complement ("The complement")
/////////////////////////////////////////////////////////////////////////////////////////

template <typename A> void check_complements()
{
    using M = typename A::M;
    constexpr int n = int(A::n);
    M const I = A::I();

    // l_cmpl(u) ^ u = I and u ^ r_cmpl(u) = I
    CHECK(failing_blades<A>([&](M const& u, int) { return A::w(A::lc(u), u) == I; }) ==
          0);
    CHECK(failing_blades<A>([&](M const& u, int) { return A::w(u, A::rc(u)) == I; }) ==
          0);

    CHECK(is_linear<A>([](M const& u) { return A::lc(u); }));
    CHECK(is_linear<A>([](M const& u) { return A::rc(u); }));

    // the two are inverses of each other
    CHECK(failing_blades<A>([](M const& u, int) { return A::rc(A::lc(u)) == u; }) == 0);
    CHECK(failing_blades<A>([](M const& u, int) { return A::lc(A::rc(u)) == u; }) == 0);

    // the same one twice: (-1)^(k(n-k)) u
    CHECK(failing_blades<A>([](M const& u, int k) {
              return A::rc(A::rc(u)) == value_t(sign_of(k * (n - k))) * u;
          }) == 0);
    CHECK(failing_blades<A>([](M const& u, int k) {
              return A::lc(A::lc(u)) == value_t(sign_of(k * (n - k))) * u;
          }) == 0);

    // falsifier: from the other side the complement has the wrong sign for the odd
    // grades of an even dimension, half of all blades
    CHECK(failing_blades<A>([&](M const& u, int) { return A::w(A::rc(u), u) == I; }) ==
          (n % 2 == 0 ? size<A> / 2 : 0));
}

/////////////////////////////////////////////////////////////////////////////////////////
// the extended metric and the duals ("The metric", "The dual")
/////////////////////////////////////////////////////////////////////////////////////////

// the extended metric G, built from the documented metric of the vectors alone: the
// image of a basis vector is sum_j g_ij e_j, that of a blade the wedge product of the
// images of its vectors
template <typename A> typename A::M metric(typename A::M const& u)
{
    using M = typename A::M;
    auto const c = coefficients<A>(u);
    M sum{};
    for (std::size_t i = 0; i < size<A>; ++i) {
        if (c[i] == value_t(0.0)) continue;
        M image = A::one();
        for (char const digit : std::string_view(A::names[i])) {
            M v{};
            for (std::size_t j = 0; j < A::n; ++j)
                v = v + value_t(A::g(int(digit - '1'), int(j))) * basis_vector<A>(j);
            image = A::w(image, v);
        }
        sum = sum + c[i] * image;
    }
    return sum;
}

// the regressive metric, the complement of G on the complement
template <typename A> typename A::M rmetric(typename A::M const& u)
{
    return A::lc(metric<A>(A::rc(u)));
}

template <typename A> void check_metric()
{
    using M = typename A::M;
    auto const G = [](M const& u) { return metric<A>(u); };
    auto const rG = [](M const& u) { return rmetric<A>(u); };
    M const one = A::one();
    value_t const det = value_t(A::det);

    // G(a ^ b) = G(a) ^ G(b) and rG(a v b) = rG(a) v rG(b)
    CHECK(failing_pairs<A>([&](M const& a, M const& b, int, int) {
              return G(A::w(a, b)) == A::w(G(a), G(b));
          }) == 0);
    CHECK(failing_pairs<A>([&](M const& a, M const& b, int, int) {
              return rG(A::rw(a, b)) == A::rw(rG(a), rG(b));
          }) == 0);

    // the regressive metric from the other side
    CHECK(failing_blades<A>(
              [&](M const& u, int) { return rG(u) == A::rc(G(A::lc(u))); }) == 0);

    // G rG = rG G = det(g) Id, and det(g) is the entry of the pseudoscalar
    CHECK(G(A::I()) == det * A::I());
    CHECK(failing_blades<A>([&](M const& u, int) { return G(rG(u)) == det * u; }) == 0);
    CHECK(failing_blades<A>([&](M const& u, int) { return rG(G(u)) == det * u; }) == 0);
    // with vectors of square +-1, or a null pair, G is its own inverse
    if constexpr (A::det != 0) {
        CHECK(failing_blades<A>([&](M const& u, int) { return rG(u) == det * G(u); }) ==
              0);
    }

    // a . b = a^T G b, with the arrays the library exports, and its regressive twin,
    // which is a pseudoscalar
    std::size_t wrong_G = 0;
    std::size_t wrong_dot = 0;
    for (std::size_t j = 0; j < size<A>; ++j) {
        auto const column = coefficients<A>(G(blade<A>(j)));
        for (std::size_t i = 0; i < size<A>; ++i) {
            if (value_t(A::G()[i, j]) != column[i]) ++wrong_G;
            if (A::dot(blade<A>(i), blade<A>(j)) != column[i] * one) ++wrong_dot;
        }
    }
    CHECK(wrong_G == 0);
    CHECK(wrong_dot == 0);

    // the exported metric of the vectors has the documented entries, and they are those
    // of G, not a copy; it is a constant expression
    constexpr auto vec_g = A::vec_g();
    static_assert(vec_g.extent(0) == A::n && vec_g.extent(1) == A::n);
    auto at_run_time = A::vec_g(); // the same view where the call is no constant
    std::size_t wrong_vec_g = 0;
    std::size_t copied = 0;
    for (std::size_t i = 0; i < A::n; ++i) {
        for (std::size_t j = 0; j < A::n; ++j) {
            if (vec_g[i, j] != A::g(static_cast<int>(i), static_cast<int>(j))) {
                ++wrong_vec_g;
            }
            if (&vec_g[i, j] != &A::G()[i + 1, j + 1]) ++copied;
            if (&at_run_time[i, j] != &vec_g[i, j]) ++copied;
        }
    }
    CHECK(wrong_vec_g == 0);
    CHECK(copied == 0);
    CHECK(is_bilinear<A>([](M const& a, M const& b) { return A::dot(a, b); }));

    if constexpr (requires { A::rG(); }) {
        std::size_t wrong_rG = 0;
        std::size_t wrong_rdot = 0;
        for (std::size_t j = 0; j < size<A>; ++j) {
            auto const column = coefficients<A>(rG(blade<A>(j)));
            for (std::size_t i = 0; i < size<A>; ++i) {
                if (value_t(A::rG()[i, j]) != column[i]) ++wrong_rG;
                if (A::rdot(blade<A>(i), blade<A>(j)) != column[i] * A::I()) ++wrong_rdot;
            }
        }
        CHECK(wrong_rG == 0);
        CHECK(wrong_rdot == 0);
        CHECK(is_bilinear<A>([](M const& a, M const& b) { return A::rdot(a, b); }));
    }

    // the bulk and the weight are the images under the two metrics
    if constexpr (requires { A::bulk(one); }) {
        M const u = sample<A>(0);
        CHECK(A::bulk(u) == G(u));
        CHECK(A::weight(u) == rG(u));
        CHECK(A::bulk(u) + A::weight(u) == u);
        CHECK(A::bulk(u) != M{});
        CHECK(A::weight(u) != M{});
    }

    // the scalar part of the reverse of a blade times the blade is its entry in the
    // metric, what nrm_sq returns; the blade times itself differs from it by the sign of
    // the reverse
    CHECK(failing_blades<A>([](M const& u, int) {
              return grade_part<A>(A::gp(A::rev(u), u), 0) == A::dot(u, u);
          }) == 0);
    CHECK(failing_blades<A>([](M const& u, int k) {
              return grade_part<A>(A::gp(u, u), 0) ==
                     value_t(sign_of(k * (k - 1) / 2)) * A::dot(u, u);
          }) == 0);
    if constexpr (requires { A::nrm_sq(one); }) {
        CHECK(failing_blades<A>([&](M const& u, int) {
                  return A::nrm_sq(u) * one == A::dot(u, u);
              }) == 0);
    }
}

template <typename A> void check_duals()
{
    using M = typename A::M;
    auto const G = [](M const& u) { return metric<A>(u); };

    // the dual is the complement of the metric's image
    CHECK(failing_blades<A>([&](M const& u, int) { return A::rd(u) == A::rc(G(u)); }) ==
          0);
    CHECK(failing_blades<A>([&](M const& u, int) { return A::ld(u) == A::lc(G(u)); }) ==
          0);
    CHECK(is_linear<A>([](M const& u) { return A::rd(u); }));
    CHECK(is_linear<A>([](M const& u) { return A::ld(u); }));

    // falsifier: the complement alone is the dual only where the metric is the identity
    std::size_t moved = 0;
    for (std::size_t i = 0; i < size<A>; ++i) {
        if (G(blade<A>(i)) != blade<A>(i)) ++moved;
    }
    CHECK(failing_blades<A>([](M const& u, int) { return A::rd(u) == A::rc(u); }) ==
          moved);

    // the weight dual, or the antidual, with the regressive metric
    if constexpr (requires { A::rwd(A::one()); }) {
        auto const rG = [](M const& u) { return rmetric<A>(u); };
        CHECK(failing_blades<A>(
                  [&](M const& u, int) { return A::rwd(u) == A::rc(rG(u)); }) == 0);
        CHECK(failing_blades<A>(
                  [&](M const& u, int) { return A::lwd(u) == A::lc(rG(u)); }) == 0);
        CHECK(is_linear<A>([](M const& u) { return A::rwd(u); }));
        CHECK(is_linear<A>([](M const& u) { return A::lwd(u); }));
        CHECK(moved > 0);
        // the antidual is the negative dual, and in PGA the two duals share the
        // complement between them
        if constexpr (A::det == -1) {
            CHECK(failing_blades<A>([](M const& u, int) {
                      return A::rwd(u) == value_t(-1.0) * A::rd(u) &&
                             A::lwd(u) == value_t(-1.0) * A::ld(u);
                  }) == 0);
        }
        if constexpr (requires { A::bulk(A::one()); }) {
            CHECK(failing_blades<A>([](M const& u, int) {
                      return A::rd(u) == A::rc(A::bulk(u)) &&
                             A::ld(u) == A::lc(A::bulk(u)) &&
                             A::rwd(u) == A::rc(A::weight(u)) &&
                             A::lwd(u) == A::lc(A::weight(u)) &&
                             A::rd(u) + A::rwd(u) == A::rc(u) &&
                             A::ld(u) + A::lwd(u) == A::lc(u);
                  }) == 0);
        }
    }
}

/////////////////////////////////////////////////////////////////////////////////////////
// the reverses and the conjugation ("Reverse, conjugations and inverses")
/////////////////////////////////////////////////////////////////////////////////////////

template <typename A> void check_reverses()
{
    using M = typename A::M;

    // the signs per grade
    CHECK(failing_blades<A>([](M const& u, int k) {
              return A::gi(u) == value_t(sign_of(k)) * u;
          }) == 0);
    CHECK(failing_blades<A>([](M const& u, int k) {
              return A::rev(u) == value_t(sign_of(k * (k - 1) / 2)) * u;
          }) == 0);
    CHECK(failing_blades<A>([](M const& u, int k) {
              return A::conj(u) == value_t(sign_of(k * (k + 1) / 2)) * u;
          }) == 0);

    // the reverse of a blade writes its factors in the opposite order
    std::size_t wrong_order = 0;
    for (std::size_t i = 0; i < size<A>; ++i) {
        if (named_blade<A>(A::names[i], true) != A::rev(blade<A>(i))) ++wrong_order;
    }
    CHECK(wrong_order == 0);

    // linear, the order of a product turned round, and its own inverse
    CHECK(is_linear<A>([](M const& u) { return A::gi(u); }));
    CHECK(is_linear<A>([](M const& u) { return A::rev(u); }));
    CHECK(is_linear<A>([](M const& u) { return A::conj(u); }));
    CHECK(failing_pairs<A>([](M const& a, M const& b, int, int) {
              return A::rev(A::gp(a, b)) == A::gp(A::rev(b), A::rev(a));
          }) == 0);
    CHECK(failing_blades<A>([](M const& u, int) { return A::rev(A::rev(u)) == u; }) == 0);

    // the conjugation is the reverse of the grade involution, in either order
    CHECK(failing_blades<A>([](M const& u, int) {
              return A::conj(u) == A::rev(A::gi(u)) && A::conj(u) == A::gi(A::rev(u));
          }) == 0);

    // the inverse of a blade: u * rev(u) is the scalar <u * rev(u)>_0
    CHECK(failing_blades<A>([](M const& u, int) {
              M const square = A::gp(u, A::rev(u));
              return square == grade_part<A>(square, 0) && square == A::dot(u, u);
          }) == 0);

    // falsifier: the product of the reverses in the unchanged order
    CHECK(failing_pairs<A>([](M const& a, M const& b, int, int) {
              return A::rev(A::gp(a, b)) == A::gp(A::rev(a), A::rev(b));
          }) > 0);

    // the regressive reverse counts the vectors a blade does NOT contain
    if constexpr (requires { A::rrev(A::one()); }) {
        constexpr int n = int(A::n);
        CHECK(failing_blades<A>([](M const& u, int k) {
                  return A::rrev(u) == value_t(sign_of((n - k) * (n - k - 1) / 2)) * u;
              }) == 0);
        CHECK(is_linear<A>([](M const& u) { return A::rrev(u); }));
        CHECK(failing_blades<A>(
                  [](M const& u, int) { return A::rrev(A::rrev(u)) == u; }) == 0);
        if constexpr (requires { A::rgp(A::one(), A::one()); }) {
            CHECK(failing_pairs<A>([](M const& a, M const& b, int, int) {
                      return A::rrev(A::rgp(a, b)) == A::rgp(A::rrev(b), A::rrev(a));
                  }) == 0);
            CHECK(failing_pairs<A>([](M const& a, M const& b, int, int) {
                      return A::rrev(A::rgp(a, b)) == A::rgp(A::rrev(a), A::rrev(b));
                  }) > 0);
        }
    }
}

/////////////////////////////////////////////////////////////////////////////////////////
// the products ("Geometric products")
/////////////////////////////////////////////////////////////////////////////////////////

template <typename A> void check_products()
{
    using M = typename A::M;
    M const one = A::one();
    M const I = A::I();

    CHECK(is_bilinear<A>([](M const& a, M const& b) { return A::w(a, b); }));
    CHECK(is_bilinear<A>([](M const& a, M const& b) { return A::rw(a, b); }));
    CHECK(is_bilinear<A>([](M const& a, M const& b) { return A::gp(a, b); }));

    // 1 is the neutral element of the geometric and the wedge product, I that of the
    // regressive ones
    CHECK(failing_blades<A>([&](M const& u, int) {
              return A::gp(one, u) == u && A::gp(u, one) == u;
          }) == 0);
    CHECK(failing_blades<A>([&](M const& u, int) {
              return A::w(one, u) == u && A::w(u, one) == u;
          }) == 0);
    CHECK(failing_blades<A>([&](M const& u, int) {
              return A::rw(I, u) == u && A::rw(u, I) == u;
          }) == 0);

    if constexpr (requires { A::rgp(one, one); }) {
        CHECK(is_bilinear<A>([](M const& a, M const& b) { return A::rgp(a, b); }));
        CHECK(failing_blades<A>([&](M const& u, int) {
                  return A::rgp(I, u) == u && A::rgp(u, I) == u;
              }) == 0);

        // the regressive product is the geometric one of the complements
        CHECK(failing_pairs<A>([](M const& a, M const& b, int, int) {
                  return A::rgp(a, b) == A::lc(A::gp(A::rc(a), A::rc(b)));
              }) == 0);

        // so the complements of the basis vectors have the squares of the vectors, with
        // I in the place of 1
        std::size_t wrong_squares = 0;
        for (std::size_t i = 0; i < A::n; ++i) {
            M const c = A::rc(basis_vector<A>(i));
            if (A::rgp(c, c) != value_t(A::g(int(i), int(i))) * I) ++wrong_squares;
        }
        CHECK(wrong_squares == 0);
    }

    // the dot product: the scalar part of a product with a reverse; zero between
    // different grades
    CHECK(failing_pairs<A>([](M const& a, M const& b, int, int) {
              return A::dot(a, b) == grade_part<A>(A::gp(a, A::rev(b)), 0) &&
                     A::dot(a, b) == grade_part<A>(A::gp(b, A::rev(a)), 0);
          }) == 0);
    CHECK(failing_pairs<A>([](M const& a, M const& b, int j, int k) {
              return j == k || A::dot(a, b) == M{};
          }) == 0);
    // falsifier: without the reverse the sign is wrong at the grades it negates
    CHECK(failing_pairs<A>([](M const& a, M const& b, int, int) {
              return A::dot(a, b) == grade_part<A>(A::gp(a, b), 0);
          }) > 0);
}

template <typename A> void check_contractions()
{
    using M = typename A::M;

    CHECK(is_bilinear<A>([](M const& a, M const& b) { return A::lcon(a, b); }));
    CHECK(is_bilinear<A>([](M const& b, M const& a) { return A::rcon(b, a); }));

    // a << b = l_dual(a) v b and b >> a = b v r_dual(a), the bulk duals in PGA
    CHECK(failing_pairs<A>([](M const& a, M const& b, int, int) {
              return A::lcon(a, b) == A::rw(A::ld(a), b);
          }) == 0);
    CHECK(failing_pairs<A>([](M const& a, M const& b, int, int) {
              return A::rcon(b, a) == A::rw(b, A::rd(a));
          }) == 0);

    // the parts of grade gr(b) - gr(a) of the products with the reverse of a; zero when
    // b has the lower grade
    CHECK(failing_pairs<A>([](M const& a, M const& b, int j, int k) {
              return A::lcon(a, b) == grade_part<A>(A::gp(b, A::rev(a)), k - j);
          }) == 0);
    CHECK(failing_pairs<A>([](M const& a, M const& b, int j, int k) {
              return A::rcon(b, a) == grade_part<A>(A::gp(A::rev(a), b), k - j);
          }) == 0);
    // falsifier: without the reverse
    CHECK(failing_pairs<A>([](M const& a, M const& b, int j, int k) {
              return A::lcon(a, b) == grade_part<A>(A::gp(b, a), k - j);
          }) > 0);

    // the contractions of Dorst, Fontijne and Mann, the parts of a * b and b * a, are
    // the opposite ones here, with the reverse of a
    CHECK(failing_pairs<A>([](M const& a, M const& b, int j, int k) {
              return grade_part<A>(A::gp(a, b), k - j) == A::rcon(b, A::rev(a)) &&
                     grade_part<A>(A::gp(b, a), k - j) == A::lcon(A::rev(a), b);
          }) == 0);

    // at equal grades both are the dot product
    CHECK(failing_pairs<A>([](M const& a, M const& b, int j, int k) {
              return j != k ||
                     (A::lcon(a, b) == A::dot(a, b) && A::rcon(b, a) == A::dot(a, b));
          }) == 0);

    // a vector times anything: v * B = (B >> v) + v ^ B and B * v = (v << B) + B ^ v,
    // also with the wedge products alone; for two vectors the contraction is the dot
    // product
    CHECK(failing_pairs<A>([](M const& v, M const& B, int j, int) {
              return j != 1 || A::gp(v, B) == A::rcon(B, v) + A::w(v, B);
          }) == 0);
    CHECK(failing_pairs<A>([](M const& v, M const& B, int j, int) {
              return j != 1 || A::gp(B, v) == A::lcon(v, B) + A::w(B, v);
          }) == 0);
    CHECK(failing_pairs<A>([](M const& v, M const& B, int j, int) {
              return j != 1 || A::gp(v, B) == A::rw(B, A::rd(v)) + A::w(v, B);
          }) == 0);
    CHECK(failing_pairs<A>([](M const& v, M const& B, int j, int) {
              return j != 1 || A::gp(B, v) == A::rw(A::ld(v), B) + A::w(B, v);
          }) == 0);
    CHECK(failing_pairs<A>([](M const& u, M const& v, int j, int k) {
              return j != 1 || k != 1 || A::gp(u, v) == A::dot(u, v) + A::w(u, v);
          }) == 0);
    // falsifier: the other contraction, equal only where it is a scalar or zero
    CHECK(failing_pairs<A>([](M const& v, M const& B, int j, int) {
              return j != 1 || A::gp(v, B) == A::lcon(v, B) + A::w(v, B);
          }) > 0);
}

/////////////////////////////////////////////////////////////////////////////////////////
// the transwedge products ("Transwedge products")
/////////////////////////////////////////////////////////////////////////////////////////

// a twdg_k b, by its definition with the wedge and the regressive wedge product
template <typename A>
typename A::M twdg(typename A::M const& a, typename A::M const& b, int order)
{
    typename A::M sum{};
    for (std::size_t i = 0; i < size<A>; ++i) {
        if (int(transwedge::grade_of(i, A::n)) != order) continue;
        auto const c = blade<A>(i);
        sum = sum + A::w(A::rw(A::lc(c), a), A::rw(b, A::rd(c)));
    }
    return sum;
}

// the same with the wedge product and the complements alone
template <typename A>
typename A::M twdg_by_wedge(typename A::M const& a, typename A::M const& b, int order)
{
    typename A::M sum{};
    for (std::size_t i = 0; i < size<A>; ++i) {
        if (int(transwedge::grade_of(i, A::n)) != order) continue;
        auto const c = blade<A>(i);
        sum =
            sum + A::w(A::lc(A::w(c, A::rc(a))), A::lc(A::w(A::rc(b), A::rc(A::rd(c)))));
    }
    return sum;
}

// the regressive product of order k: the complement of the product of the complements
template <typename A>
typename A::M rtwdg(typename A::M const& a, typename A::M const& b, int order)
{
    return A::rc(twdg<A>(A::lc(a), A::lc(b), order));
}

template <typename A>
typename A::M rtwdg_by_wedge(typename A::M const& a, typename A::M const& b, int order)
{
    typename A::M sum{};
    for (std::size_t i = 0; i < size<A>; ++i) {
        if (int(transwedge::grade_of(i, A::n)) != order) continue;
        auto const c = blade<A>(i);
        sum = sum + A::rc(A::w(A::lc(A::w(c, a)), A::lc(A::w(b, A::rc(A::rd(c))))));
    }
    return sum;
}

// The last two arguments: how many pairs of grades have a product of order one that is
// not zero, but no typed overload for it.
template <typename A>
void check_transwedge(std::size_t left_out = 0, std::size_t regressive_left_out = 0)
{
    using M = typename A::M;

    // every order by itself, on every pair of blades
    for (int order = 0; order <= int(A::n); ++order) {
        CAPTURE(order);
        CHECK(failing_pairs<A>([&](M const& a, M const& b, int, int) {
                  return twdg<A>(a, b, order) == twdg_by_wedge<A>(a, b, order);
              }) == 0);
        CHECK(failing_pairs<A>([&](M const& a, M const& b, int, int) {
                  return rtwdg<A>(a, b, order) == rtwdg_by_wedge<A>(a, b, order);
              }) == 0);
    }

    // order zero is the wedge product, and its regressive twin the regressive one
    CHECK(failing_pairs<A>([](M const& a, M const& b, int, int) {
              return twdg<A>(a, b, 0) == A::w(a, b) && rtwdg<A>(a, b, 0) == A::rw(a, b);
          }) == 0);
    // order one of two vectors is their dot product
    CHECK(failing_pairs<A>([](M const& a, M const& b, int j, int k) {
              return j != 1 || k != 1 || twdg<A>(a, b, 1) == A::dot(a, b);
          }) == 0);

    // the library's products of order one, on general objects of every pair of grades;
    // two different ones of the same grade, since a bivector commutes with itself
    auto const another = []<typename T>(T const& b) {
        auto c = std::bit_cast<std::array<value_t, sizeof(T) / sizeof(value_t)>>(b);
        for (std::size_t i = 0; i < c.size(); ++i)
            c[i] = c[i] + value_t(i * i + 1);
        return std::bit_cast<T>(c);
    };
    std::size_t overloads = 0;
    std::size_t regressive_overloads = 0;
    std::size_t missing = 0;
    std::size_t regressive_missing = 0;
    auto const compare = [&](auto const& a, auto const& b) {
        M const ab = twdg<A>(M(a), M(b), 1);
        if constexpr (requires { A::twdg1(a, b); }) {
            CHECK(A::twdg1(a, b) == ab);
            ++overloads;
        }
        else if (ab != M{}) {
            ++missing;
        }
        M const rab = rtwdg<A>(M(a), M(b), 1);
        if constexpr (requires { A::rtwdg1(a, b); }) {
            CHECK(A::rtwdg1(a, b) == rab);
            ++regressive_overloads;
        }
        else if (rab != M{}) {
            ++regressive_missing;
        }
    };
    auto const objects = A::graded();
    std::apply(
        [&](auto const&... a) {
            auto const with_all = [&](auto const& first) {
                std::apply([&](auto const&... b) { (compare(first, another(b)), ...); },
                           objects);
            };
            (with_all(a), ...);
        },
        objects);
    CHECK(missing == left_out);
    CHECK(regressive_missing == regressive_left_out);
    // two blades of grades j and k have such a product if they can share exactly one
    // vector, j + k <= n + 1, which holds for n(n + 1)/2 pairs of grades above zero; the
    // regressive product has as many
    CHECK(overloads + missing == A::n * (A::n + 1) / 2);
    CHECK(regressive_overloads + regressive_missing == A::n * (A::n + 1) / 2);
}

/////////////////////////////////////////////////////////////////////////////////////////
// the projections ("Projections and rejections"), for a typed object a and a blade b
/////////////////////////////////////////////////////////////////////////////////////////

template <typename A> int grade_of_blade(typename A::M const& u)
{
    auto const c = coefficients<A>(u);
    for (std::size_t i = 0; i < size<A>; ++i) {
        if (c[i] != value_t(0.0)) return int(transwedge::grade_of(i, A::n));
    }
    return -1;
}

template <typename A, typename S, typename T>
void check_projection(S const& source, T const& target)
{
    using M = typename A::M;
    M const a(source);
    M const b(target);
    M const projection(A::project(source, target));
    M const rejection(A::reject(source, target));
    int const j = grade_of_blade<A>(a);
    int const k = grade_of_blade<A>(b);

    // the orthogonal projection: with the weight dual and the weight norm where the
    // metric is degenerate, with the dual and the norm elsewhere. Quadratic in b
    auto const meet_of = [&a](M const& t) {
        if constexpr (A::det == 0) {
            return A::rw(t, A::w(a, A::rwd(t)));
        }
        else {
            return A::rw(t, A::w(a, A::rd(t)));
        }
    };
    CHECK(projection + rejection == a);
    CHECK(meet_of(value_t(3.0) * b) == value_t(9.0) * meet_of(b));
    if constexpr (A::det == 0) {
        // for equal grades only the form after this one
        value_t const norm_sq = coefficients<A>(A::rdot(b, b))[size<A> - 1];
        if (j != k) CHECK(norm_sq * projection == meet_of(b));
    }
    else {
        CHECK(coefficients<A>(A::dot(b, b))[0] * projection == meet_of(b));
    }
    if (j == k) {
        value_t const ab = coefficients<A>(A::dot(a, b))[0];
        CHECK(coefficients<A>(A::dot(b, b))[0] * projection == ab * b);
    }

    // the classical forms need an inverse of b, so an invertible metric
    if constexpr (A::det != 0) {
        value_t const bb = coefficients<A>(A::dot(b, b))[0];
        M const contraction = A::rcon(b, a);
        // b^-1 = rev(b) / (b . b); the sign is the one of the reverse of a
        M const classical = A::gp(contraction, A::rev(b));
        CHECK(bb * projection == value_t(sign_of(j * (j - 1) / 2)) * classical);
        if (j == 2) CHECK(bb * projection != classical);
        // contracted twice, without a sign
        CHECK(bb * projection == A::lcon(contraction, b));
        // for a vector the product with b splits into the two parts
        if (j == 1) {
            CHECK(A::gp(A::gp(a, b), A::rev(b)) == bb * a);
            CHECK(A::gp(A::w(a, b), A::rev(b)) == bb * rejection);
        }
    }
}

/////////////////////////////////////////////////////////////////////////////////////////
// the reciprocal basis by the metric (ga_docu.pdf, section "Calculus")
/////////////////////////////////////////////////////////////////////////////////////////

// With g_ij = b_i . b_j the metric of the basis b and g^ij the entries of the inverse
// matrix, the reciprocal basis b^i, defined by b^i . b_j = delta^i_j, is
//
//     b^i = sum_j g^ij b_j,    g^ij = b^i . b^j
//
// b is a basis that is NOT orthonormal, r what reciprocal_frame() returned for it. The
// inverse is solved for here, column by column, without a product of the algebra;
// metric(u, v) is the algebra's dot product of two vectors.
template <typename V, std::size_t N, typename Metric>
void reciprocal_by_metric(std::array<V, N> const& b, std::array<V, N> const& r,
                          double tol, Metric metric)
{
    std::vector<value_t> g(N * N);
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j < N; ++j)
            g[i * N + j] = metric(b[i], b[j]);
    std::vector<value_t> inverse(N * N);
    for (std::size_t j = 0; j < N; ++j) {
        std::vector<value_t> unit(N, value_t(0.0));
        unit[j] = value_t(1.0);
        std::vector<value_t> const column = hd::ga::lu_solve(g, unit, N);
        for (std::size_t i = 0; i < N; ++i)
            inverse[i * N + j] = column[i];
    }
    auto size_of = [](V const& v) {
        return std::sqrt(double(value_t(hd::ga::detail::coeff_sq(v))));
    };
    double by_inverse = 0.0, entries = 0.0, by_metric = 0.0;
    for (std::size_t i = 0; i < N; ++i) {
        V raised{}, not_inverted{};
        for (std::size_t j = 0; j < N; ++j) {
            raised = raised + inverse[i * N + j] * b[j];
            not_inverted = not_inverted + g[i * N + j] * b[j];
            entries = std::max(entries, std::abs(double(metric(r[i], r[j])) -
                                                 double(inverse[i * N + j])));
        }
        by_inverse = std::max(by_inverse, size_of(raised - r[i]));
        by_metric = std::max(by_metric, size_of(not_inverted - r[i]));
    }
    CHECK(by_inverse < tol);
    CHECK(entries < tol);
    CHECK(by_metric > 0.1); // the metric in the place of its inverse
}

} // namespace foundations
