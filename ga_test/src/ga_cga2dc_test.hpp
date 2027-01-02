// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <array>
#include <bit>
#include <cstddef>
#include <random>
#include <string_view>
#include <tuple>

#include "doctest/doctest.h"
#include "fmt/format.h" // formatting

// include functions to be tested
#include "ga/ga_cga.hpp"

#include "ga_test_de_morgan.hpp"       // wedge and regressive wedge by complements
#include "ga_test_dual_identities.hpp" // the duals, the wedge and the dot products
#include "ga_test_dual_products.hpp"   // the duals as products with I and with 1
#include "ga_test_foundations.hpp"     // the defining properties of the operations
#include "ga_test_tolerance.hpp"       // scaled_tol

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::cga; // use specific operations of CGA (Conformal Algebra)


/////////////////////////////////////////////////////////////////////////////////////////
// Conformal Geometric Algebra of 2d Euclidean space: cga2dc
// (G(3,1,0) after diagonalization of the native null-basis metric)
/////////////////////////////////////////////////////////////////////////////////////////

namespace {

// embed a Euclidean point (x, y) as a normalized round point on the null cone
// (w = 1, u = 0.5*(x^2 + y^2)); q * q = 0 for every embedded point
vec2dc point2dc(value_t x, value_t y) { return vec2dc(x, y, 1.0, 0.5 * (x * x + y * y)); }

// random multivectors with small integer coefficients: all products and
// grade-wise sums stay exact in double, so tests can compare with operator==
std::mt19937 rnd_gen(20260815);

value_t rnd_int()
{
    static std::uniform_int_distribution<int> dist(-3, 3);
    return value_t(dist(rnd_gen));
}

mvec2dc rnd_mv()
{
    return mvec2dc(rnd_int(), rnd_int(), rnd_int(), rnd_int(), rnd_int(), rnd_int(),
                   rnd_int(), rnd_int(), rnd_int(), rnd_int(), rnd_int(), rnd_int(),
                   rnd_int(), rnd_int(), rnd_int(), rnd_int());
}

vec2dc rnd_vec() { return vec2dc(rnd_int(), rnd_int(), rnd_int(), rnd_int()); }

bivec2dc rnd_bivec()
{
    return bivec2dc(rnd_int(), rnd_int(), rnd_int(), rnd_int(), rnd_int(), rnd_int());
}

trivec2dc rnd_trivec() { return trivec2dc(rnd_int(), rnd_int(), rnd_int(), rnd_int()); }

} // anonymous namespace


TEST_SUITE("CGA 2dc Tests")
{

    TEST_CASE("G<3,1,0>: cga2dc")
    {
        fmt::println("G<3,1,0>: cga2dc");
        // Conformal algebra of 2d Euclidean space; the native null-basis
        // metric (e3.e3 = e4.e4 = 0, e3.e4 = -1) diagonalizes to G(3,1,0)
        const algebra<3, 1, 0> alg;
        CHECK(alg.p() == 3);
        CHECK(alg.q() == 1);
        CHECK(alg.r() == 0);
        CHECK(alg.dim_space() == 4);                 // dim_space == p+q+r
        CHECK(alg.num_components() == 16);           // num_components == 2^dim
        CHECK(alg.num_components_grade.size() == 5); // == dim_space + 1
        fmt::println("   cga2dc: dim_grade = {}",
                     fmt::join(alg.num_components_grade, ", "));
        fmt::println("   cga2dc: basis_name = {}", fmt::join(alg.basis_name, ", "));
        fmt::println("");
    }

    TEST_CASE("cga2dc: type layer round trips")
    {
        fmt::println("cga2dc: type layer round trips");

        auto v = rnd_vec();
        auto B = rnd_bivec();
        auto t = rnd_trivec();
        auto s = scalar2dc(3.0);
        auto ps = pscalar2dc(-2.0);

        // grades of the graded types
        CHECK(gr(s) == 0);
        CHECK(gr(v) == 1);
        CHECK(gr(B) == 2);
        CHECK(gr(t) == 3);
        CHECK(gr(ps) == 4);
        CHECK(rgr(s) == 4);
        CHECK(rgr(v) == 3);
        CHECK(rgr(B) == 2);
        CHECK(rgr(t) == 1);
        CHECK(rgr(ps) == 0);

        // graded-part constructors and grade selection round-trip
        mvec2dc M(s, v, B, t, ps);
        CHECK(gr0(M) == s);
        CHECK(gr1(M) == v);
        CHECK(gr2(M) == B);
        CHECK(gr3(M) == t);
        CHECK(gr4(M) == ps);

        mvec2dc_e Me(s, B, ps);
        CHECK(gr0(Me) == s);
        CHECK(gr2(Me) == B);
        CHECK(gr4(Me) == ps);

        mvec2dc_u Mu(v, t);
        CHECK(gr1(Mu) == v);
        CHECK(gr3(Mu) == t);

        // even/odd embedding into the full multivector
        CHECK(mvec2dc(Me) == mvec2dc(s, vec2dc(), B, trivec2dc(), ps));
        CHECK(mvec2dc(Mu) == mvec2dc(scalar2dc(0.0), v, bivec2dc(), t, pscalar2dc(0.0)));
    }

    TEST_CASE("cga2dc: involutions")
    {
        fmt::println("cga2dc: involutions");

        // grade-wise sign patterns (dimension 4):
        // gr_inv: + - + - +, rev: + + - - +, rrev: + - - + +, conj: + - - + +
        CHECK(gr_inv(scalar2dc(1.0)) == scalar2dc(1.0));
        CHECK(gr_inv(e1_2dc) == -e1_2dc);
        CHECK(gr_inv(e12_2dc) == e12_2dc);
        CHECK(gr_inv(e314_2dc) == -e314_2dc);
        CHECK(gr_inv(I_2dc) == I_2dc);

        CHECK(rev(scalar2dc(1.0)) == scalar2dc(1.0));
        CHECK(rev(e1_2dc) == e1_2dc);
        CHECK(rev(e12_2dc) == -e12_2dc);
        CHECK(rev(e314_2dc) == -e314_2dc);
        CHECK(rev(I_2dc) == I_2dc);

        CHECK(rrev(scalar2dc(1.0)) == scalar2dc(1.0));
        CHECK(rrev(e1_2dc) == -e1_2dc);
        CHECK(rrev(e12_2dc) == -e12_2dc);
        CHECK(rrev(e314_2dc) == e314_2dc);
        CHECK(rrev(I_2dc) == I_2dc);

        CHECK(conj(scalar2dc(1.0)) == scalar2dc(1.0));
        CHECK(conj(e1_2dc) == -e1_2dc);
        CHECK(conj(e12_2dc) == -e12_2dc);
        CHECK(conj(e314_2dc) == e314_2dc);
        CHECK(conj(I_2dc) == I_2dc);

        // structural identities on random multivectors
        for (int i = 0; i < 3; ++i) {
            auto M = rnd_mv();
            CHECK(rev(rev(M)) == M);
            CHECK(gr_inv(gr_inv(M)) == M);
            CHECK(conj(M) == gr_inv(rev(M)));
            CHECK(rrev(M) == l_cmpl(rev(r_cmpl(M))));
        }
    }

    TEST_CASE("cga2dc: complements")
    {
        fmt::println("cga2dc: complements");

        // defining property per unit basis blade: l_cmpl(u) ^ u = u ^ r_cmpl(u) = I
        CHECK(wdg(l_cmpl(scalar2dc(1.0)), scalar2dc(1.0)) == I_2dc);
        CHECK(wdg(scalar2dc(1.0), r_cmpl(scalar2dc(1.0))) == I_2dc);
        CHECK(wdg(l_cmpl(e1_2dc), e1_2dc) == I_2dc);
        CHECK(wdg(e1_2dc, r_cmpl(e1_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e2_2dc), e2_2dc) == I_2dc);
        CHECK(wdg(e2_2dc, r_cmpl(e2_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e3_2dc), e3_2dc) == I_2dc);
        CHECK(wdg(e3_2dc, r_cmpl(e3_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e4_2dc), e4_2dc) == I_2dc);
        CHECK(wdg(e4_2dc, r_cmpl(e4_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e31_2dc), e31_2dc) == I_2dc);
        CHECK(wdg(e31_2dc, r_cmpl(e31_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e32_2dc), e32_2dc) == I_2dc);
        CHECK(wdg(e32_2dc, r_cmpl(e32_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e12_2dc), e12_2dc) == I_2dc);
        CHECK(wdg(e12_2dc, r_cmpl(e12_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e14_2dc), e14_2dc) == I_2dc);
        CHECK(wdg(e14_2dc, r_cmpl(e14_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e24_2dc), e24_2dc) == I_2dc);
        CHECK(wdg(e24_2dc, r_cmpl(e24_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e34_2dc), e34_2dc) == I_2dc);
        CHECK(wdg(e34_2dc, r_cmpl(e34_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e314_2dc), e314_2dc) == I_2dc);
        CHECK(wdg(e314_2dc, r_cmpl(e314_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e324_2dc), e324_2dc) == I_2dc);
        CHECK(wdg(e324_2dc, r_cmpl(e324_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e124_2dc), e124_2dc) == I_2dc);
        CHECK(wdg(e124_2dc, r_cmpl(e124_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(e321_2dc), e321_2dc) == I_2dc);
        CHECK(wdg(e321_2dc, r_cmpl(e321_2dc)) == I_2dc);
        CHECK(wdg(l_cmpl(I_2dc), I_2dc) == I_2dc);
        CHECK(wdg(I_2dc, r_cmpl(I_2dc)) == I_2dc);

        // round trips on random multivectors
        for (int i = 0; i < 3; ++i) {
            auto M = rnd_mv();
            CHECK(l_cmpl(r_cmpl(M)) == M);
            CHECK(r_cmpl(l_cmpl(M)) == M);
        }
    }

    TEST_CASE("cga2dc: dual/antidual transcription gate")
    {
        fmt::println("cga2dc: dual/antidual transcription gate");

        // The extended metric G is a signed permutation (hand-pinned from the
        // literature-reviewed rule reference, reference_output/
        // ga_prdxpr_rulegen_cga2dc.txt):
        //
        //     G(1) = 1, G(e1) = e1, G(e2) = e2, G(e3) = -e4, G(e4) = -e3,
        //     G(e31) = e14, G(e32) = e24, G(e12) = e12,
        //     G(e14) = e31, G(e24) = e32, G(e34) = -e34,
        //     G(e314) = -e314, G(e324) = -e324, G(e124) = e321, G(e321) = e124,
        //     G(e1234) = -e1234
        //
        // gate: dual(e) == cmpl(G(e)) per unit basis blade (both l/r variants)
        CHECK(l_dual(scalar2dc(1.0)) == l_cmpl(scalar2dc(1.0)));
        CHECK(l_dual(e1_2dc) == l_cmpl(e1_2dc));
        CHECK(l_dual(e2_2dc) == l_cmpl(e2_2dc));
        CHECK(l_dual(e3_2dc) == l_cmpl(vec2dc(-e4_2dc)));
        CHECK(l_dual(e4_2dc) == l_cmpl(vec2dc(-e3_2dc)));
        CHECK(l_dual(e31_2dc) == l_cmpl(e14_2dc));
        CHECK(l_dual(e32_2dc) == l_cmpl(e24_2dc));
        CHECK(l_dual(e12_2dc) == l_cmpl(e12_2dc));
        CHECK(l_dual(e14_2dc) == l_cmpl(e31_2dc));
        CHECK(l_dual(e24_2dc) == l_cmpl(e32_2dc));
        CHECK(l_dual(e34_2dc) == l_cmpl(bivec2dc(-e34_2dc)));
        CHECK(l_dual(e314_2dc) == l_cmpl(trivec2dc(-e314_2dc)));
        CHECK(l_dual(e324_2dc) == l_cmpl(trivec2dc(-e324_2dc)));
        CHECK(l_dual(e124_2dc) == l_cmpl(e321_2dc));
        CHECK(l_dual(e321_2dc) == l_cmpl(e124_2dc));
        CHECK(l_dual(I_2dc) == l_cmpl(pscalar2dc(-1.0)));

        CHECK(r_dual(scalar2dc(1.0)) == r_cmpl(scalar2dc(1.0)));
        CHECK(r_dual(e1_2dc) == r_cmpl(e1_2dc));
        CHECK(r_dual(e2_2dc) == r_cmpl(e2_2dc));
        CHECK(r_dual(e3_2dc) == r_cmpl(vec2dc(-e4_2dc)));
        CHECK(r_dual(e4_2dc) == r_cmpl(vec2dc(-e3_2dc)));
        CHECK(r_dual(e31_2dc) == r_cmpl(e14_2dc));
        CHECK(r_dual(e32_2dc) == r_cmpl(e24_2dc));
        CHECK(r_dual(e12_2dc) == r_cmpl(e12_2dc));
        CHECK(r_dual(e14_2dc) == r_cmpl(e31_2dc));
        CHECK(r_dual(e24_2dc) == r_cmpl(e32_2dc));
        CHECK(r_dual(e34_2dc) == r_cmpl(bivec2dc(-e34_2dc)));
        CHECK(r_dual(e314_2dc) == r_cmpl(trivec2dc(-e314_2dc)));
        CHECK(r_dual(e324_2dc) == r_cmpl(trivec2dc(-e324_2dc)));
        CHECK(r_dual(e124_2dc) == r_cmpl(e321_2dc));
        CHECK(r_dual(e321_2dc) == r_cmpl(e124_2dc));
        CHECK(r_dual(I_2dc) == r_cmpl(pscalar2dc(-1.0)));

        // direct value pins against the same reference (transcription gate for
        // the complement side as well)
        CHECK(l_dual(scalar2dc(1.0)) == I_2dc);
        CHECK(l_dual(e1_2dc) == e324_2dc);
        CHECK(l_dual(e2_2dc) == -e314_2dc);
        CHECK(l_dual(e3_2dc) == e321_2dc);
        CHECK(l_dual(e4_2dc) == e124_2dc);
        CHECK(l_dual(e31_2dc) == -e32_2dc);
        CHECK(l_dual(e32_2dc) == e31_2dc);
        CHECK(l_dual(e12_2dc) == e34_2dc);
        CHECK(l_dual(e14_2dc) == e24_2dc);
        CHECK(l_dual(e24_2dc) == -e14_2dc);
        CHECK(l_dual(e34_2dc) == -e12_2dc);
        CHECK(l_dual(e314_2dc) == -e2_2dc);
        CHECK(l_dual(e324_2dc) == e1_2dc);
        CHECK(l_dual(e124_2dc) == e4_2dc);
        CHECK(l_dual(e321_2dc) == e3_2dc);
        CHECK(l_dual(I_2dc) == scalar2dc(-1.0));

        CHECK(r_dual(scalar2dc(1.0)) == I_2dc);
        CHECK(r_dual(e1_2dc) == -e324_2dc);
        CHECK(r_dual(e2_2dc) == e314_2dc);
        CHECK(r_dual(e3_2dc) == -e321_2dc);
        CHECK(r_dual(e4_2dc) == -e124_2dc);
        CHECK(r_dual(e31_2dc) == -e32_2dc);
        CHECK(r_dual(e32_2dc) == e31_2dc);
        CHECK(r_dual(e12_2dc) == e34_2dc);
        CHECK(r_dual(e14_2dc) == e24_2dc);
        CHECK(r_dual(e24_2dc) == -e14_2dc);
        CHECK(r_dual(e34_2dc) == -e12_2dc);
        CHECK(r_dual(e314_2dc) == e2_2dc);
        CHECK(r_dual(e324_2dc) == -e1_2dc);
        CHECK(r_dual(e124_2dc) == -e4_2dc);
        CHECK(r_dual(e321_2dc) == -e3_2dc);
        CHECK(r_dual(I_2dc) == scalar2dc(-1.0));

        // antidual == negated dual (the anti-exomorphism equals -G for cga2dc;
        // the identity is verified at rule-generation time, pinned here per
        // unit basis blade)
        auto const check_antidual = [](auto const& e) {
            CHECK(l_antidual(e) == -l_dual(e));
            CHECK(r_antidual(e) == -r_dual(e));
        };
        check_antidual(scalar2dc(1.0));
        check_antidual(e1_2dc);
        check_antidual(e2_2dc);
        check_antidual(e3_2dc);
        check_antidual(e4_2dc);
        check_antidual(e31_2dc);
        check_antidual(e32_2dc);
        check_antidual(e12_2dc);
        check_antidual(e14_2dc);
        check_antidual(e24_2dc);
        check_antidual(e34_2dc);
        check_antidual(e314_2dc);
        check_antidual(e324_2dc);
        check_antidual(e124_2dc);
        check_antidual(e321_2dc);
        check_antidual(I_2dc);

        // aggregate duals delegate grade-wise
        for (int i = 0; i < 3; ++i) {
            auto M = rnd_mv();
            auto D = l_dual(M);
            CHECK(gr1(D) == l_dual(gr3(M)));
            CHECK(gr3(D) == l_dual(gr1(M)));
            CHECK(gr2(D) == l_dual(gr2(M)));
        }
    }

    TEST_CASE("cga2dc: dot and the extended metric")
    {
        fmt::println("cga2dc: dot and the extended metric");

        // vector level: the native null-pair metric
        CHECK(dot(e1_2dc, e1_2dc) == scalar2dc(1.0));
        CHECK(dot(e2_2dc, e2_2dc) == scalar2dc(1.0));
        CHECK(dot(e3_2dc, e3_2dc) == scalar2dc(0.0)); // null vector
        CHECK(dot(e4_2dc, e4_2dc) == scalar2dc(0.0)); // null vector
        CHECK(dot(e3_2dc, e4_2dc) == scalar2dc(-1.0));
        CHECK(dot(e1_2dc, e2_2dc) == scalar2dc(0.0));

        // blade level: G is a signed permutation -- w-blades pair with u-blades
        CHECK(dot(e31_2dc, e31_2dc) == scalar2dc(0.0));
        CHECK(dot(e14_2dc, e14_2dc) == scalar2dc(0.0));
        CHECK(dot(e31_2dc, e14_2dc) == scalar2dc(1.0));
        CHECK(dot(e32_2dc, e24_2dc) == scalar2dc(1.0));
        CHECK(dot(e12_2dc, e12_2dc) == scalar2dc(1.0));
        CHECK(dot(e34_2dc, e34_2dc) == scalar2dc(-1.0));
        CHECK(dot(e314_2dc, e314_2dc) == scalar2dc(-1.0));
        CHECK(dot(e324_2dc, e324_2dc) == scalar2dc(-1.0));
        CHECK(dot(e124_2dc, e124_2dc) == scalar2dc(0.0));
        CHECK(dot(e124_2dc, e321_2dc) == scalar2dc(1.0));
        CHECK(dot(I_2dc, I_2dc) == scalar2dc(-1.0));

        // multivector dot == sum of the graded dots
        for (int i = 0; i < 3; ++i) {
            auto A = rnd_mv();
            auto B = rnd_mv();
            auto expected =
                scalar2dc(value_t(dot(gr0(A), gr0(B))) + value_t(dot(gr1(A), gr1(B))) +
                          value_t(dot(gr2(A), gr2(B))) + value_t(dot(gr3(A), gr3(B))) +
                          value_t(dot(gr4(A), gr4(B))));
            CHECK(dot(A, B) == expected);
        }
    }

    TEST_CASE("cga2dc: geometric product identities")
    {
        fmt::println("cga2dc: geometric product identities");

        // the null pair makes single basis products multi-term
        auto m34 = e3_2dc * e4_2dc; // -1 + e34
        CHECK(gr0(m34) == scalar2dc(-1.0));
        CHECK(gr2(m34) == e34_2dc);
        CHECK(gr4(m34) == pscalar2dc(0.0));
        CHECK(e34_2dc * e34_2dc == mvec2dc_e(scalar2dc(1.0)));
        CHECK(I_2dc * I_2dc == scalar2dc(-1.0));

        // vector anticommutators reproduce the vector Gram matrix: v_i v_j +
        // v_j v_i = 2 G[i,j]
        std::array<vec2dc, 4> const basis_vec{e1_2dc, e2_2dc, e3_2dc, e4_2dc};
        std::array<std::array<value_t, 4>, 4> const G{{{1.0, 0.0, 0.0, 0.0},
                                                       {0.0, 1.0, 0.0, 0.0},
                                                       {0.0, 0.0, 0.0, -1.0},
                                                       {0.0, 0.0, -1.0, 0.0}}};
        for (size_t i = 0; i < 4; ++i) {
            for (size_t j = 0; j < 4; ++j) {
                auto acmt = basis_vec[i] * basis_vec[j] + basis_vec[j] * basis_vec[i];
                CHECK(gr0(acmt) == scalar2dc(2.0 * G[i][j]));
                CHECK(gr2(acmt) == bivec2dc());
                CHECK(gr4(acmt) == pscalar2dc(0.0));
            }
        }

        // gpr(v1,v2) = dot(v1,v2) + wdg(v1,v2) for vectors
        for (int i = 0; i < 3; ++i) {
            auto v1 = rnd_vec();
            auto v2 = rnd_vec();
            CHECK(v1 * v2 == mvec2dc_e(dot(v1, v2), wdg(v1, v2), pscalar2dc(0.0)));
        }

        // associativity (exact for integer coefficients)
        for (int i = 0; i < 3; ++i) {
            auto A = rnd_mv();
            auto B = rnd_mv();
            auto C = rnd_mv();
            CHECK((A * B) * C == A * (B * C));
        }

        // commutator product
        CHECK(cmt(e3_2dc, e4_2dc) == e34_2dc);
        for (int i = 0; i < 3; ++i) {
            auto A = rnd_mv();
            auto B = rnd_mv();
            CHECK(cmt(A, B) == 0.5 * (A * B - B * A));
        }
    }

    TEST_CASE("cga2dc: null-point embedding")
    {
        fmt::println("cga2dc: null-point embedding");

        // every embedded point lies on the null cone: q * q = 0
        CHECK(point2dc(3.0, 4.0) * point2dc(3.0, 4.0) == mvec2dc_e(scalar2dc(0.0)));
        CHECK(point2dc(-1.0, 2.0) * point2dc(-1.0, 2.0) == mvec2dc_e(scalar2dc(0.0)));
        CHECK(point2dc(0.0, 0.0) * point2dc(0.0, 0.0) == mvec2dc_e(scalar2dc(0.0)));

        // the conformal distance identity for normalized points:
        // dot(p, q) = -0.5 * |p - q|^2
        auto const check_dist = [](value_t px, value_t py, value_t qx, value_t qy) {
            auto p = point2dc(px, py);
            auto q = point2dc(qx, qy);
            value_t const d_sq = (px - qx) * (px - qx) + (py - qy) * (py - qy);
            CHECK(dot(p, q) == scalar2dc(-0.5 * d_sq));
        };
        check_dist(3.0, 4.0, 1.0, 2.0);
        check_dist(0.0, 0.0, 5.0, 0.0);
        check_dist(-2.0, 1.0, 2.0, -1.0);
    }

    TEST_CASE("cga2dc: regressive product family")
    {
        fmt::println("cga2dc: regressive product family");

        // the pseudoscalar is the identity element of rgpr
        for (int i = 0; i < 3; ++i) {
            auto M = rnd_mv();
            CHECK(rgpr(M, I_2dc) == M);
            CHECK(rgpr(I_2dc, M) == M);
        }

        // rgpr(1,1) = l_cmpl(gpr(r_cmpl(1), r_cmpl(1))) = l_cmpl(I * I) = -e1234
        // (non-degenerate metric: I * I = -1; this case is identically zero in
        // the degenerate pga algebras -- do not transplant the zero here)
        CHECK(rgpr(scalar2dc(1.0), scalar2dc(1.0)) == pscalar2dc(-1.0));
        CHECK(rdot(scalar2dc(1.0), scalar2dc(1.0)) == pscalar2dc(-1.0));

        // complement conjugation identities on random multivectors
        for (int i = 0; i < 3; ++i) {
            auto A = rnd_mv();
            auto B = rnd_mv();
            CHECK(rgpr(A, B) == l_cmpl(r_cmpl(A) * r_cmpl(B)));
            CHECK(rwdg(A, B) == l_cmpl(wdg(r_cmpl(A), r_cmpl(B))));
            CHECK(rdot(A, B) == l_cmpl(dot(r_cmpl(A), r_cmpl(B))));
            CHECK(rcmt(A, B) == 0.5 * (rgpr(A, B) - rgpr(B, A)));
        }
    }

    TEST_CASE("cga2dc: contractions and expansions")
    {
        fmt::println("cga2dc: contractions and expansions");

        // contraction = dual + regressive wedge (single pair, non-degenerate)
        for (int i = 0; i < 3; ++i) {
            auto A = rnd_mv();
            auto B = rnd_mv();
            CHECK((A << B) == rwdg(l_dual(A), B));
            CHECK((A >> B) == rwdg(A, r_dual(B)));
        }

        // on equal grades the contraction reduces to the metric inner product
        for (int i = 0; i < 3; ++i) {
            auto v1 = rnd_vec();
            auto v2 = rnd_vec();
            auto B1 = rnd_bivec();
            auto B2 = rnd_bivec();
            auto t1 = rnd_trivec();
            auto t2 = rnd_trivec();
            CHECK((v1 << v2) == dot(v1, v2));
            CHECK((v1 >> v2) == dot(v1, v2));
            CHECK((B1 << B2) == dot(B1, B2));
            CHECK((B1 >> B2) == dot(B1, B2));
            CHECK((t1 << t2) == dot(t1, t2));
            CHECK((t1 >> t2) == dot(t1, t2));
        }

        // expansions: wdg-based duals of the contractions, with a hand-pinned
        // value each: l_dual(e12) = e34, wdg(e34, e1) = e3^e4^e1 = -e314;
        // r_dual(e12) = e34, wdg(e1, e34) = e1^e3^e4 = -e314
        CHECK(l_expand2dc(e12_2dc, e1_2dc) == -e314_2dc);
        CHECK(r_expand2dc(e1_2dc, e12_2dc) == -e314_2dc);
        for (int i = 0; i < 3; ++i) {
            auto B = rnd_bivec();
            auto v = rnd_vec();
            CHECK(l_expand2dc(B, v) == wdg(l_dual(B), v));
            CHECK(r_expand2dc(v, B) == wdg(v, r_dual(B)));
        }
    }

    TEST_CASE("cga2dc: inv and rinv")
    {
        fmt::println("cga2dc: inv and rinv");

        // pinned values (non-degenerate metric: BOTH pseudoscalar inv and
        // scalar rinv exist, unlike in the degenerate pga algebras)
        CHECK(inv(scalar2dc(2.0)) == scalar2dc(0.5));
        CHECK(inv(I_2dc) == pscalar2dc(-1.0));          // I * I = -1
        CHECK(rinv(scalar2dc(1.0)) == scalar2dc(-1.0)); // rgpr(1, -1) = I
        CHECK(is_close(rgpr(scalar2dc(1.0), rinv(scalar2dc(1.0))), pscalar2dc(1.0)));

        // null elements are not invertible -- including every embedded point
        CHECK_THROWS(inv(e3_2dc));
        CHECK_THROWS(inv(e4_2dc));
        CHECK_THROWS(inv(point2dc(3.0, 4.0)));

        // gate: u * inv(u) = 1 for random (generically non-null) elements
        auto const one_e = mvec2dc_e(scalar2dc(1.0));
        auto const one_m = mvec2dc(scalar2dc(1.0));
        auto const I_e = mvec2dc_e(pscalar2dc(1.0));
        auto const I_m = mvec2dc(pscalar2dc(1.0));
        for (int i = 0; i < 3; ++i) {
            auto v = rnd_vec();
            auto B = rnd_bivec();
            auto t = rnd_trivec();
            auto Me = mvec2dc_e(rnd_bivec()) + mvec2dc_e(scalar2dc(rnd_int()));
            auto Mu = mvec2dc_u(rnd_vec(), rnd_trivec());
            auto M = rnd_mv();
            CHECK(is_close(v * inv(v), one_e));
            CHECK(is_close(inv(v) * v, one_e));
            CHECK(is_close(B * inv(B), one_e));
            CHECK(is_close(inv(B) * B, one_e));
            CHECK(is_close(t * inv(t), one_e));
            CHECK(is_close(inv(t) * t, one_e));
            CHECK(is_close(Me * inv(Me), one_e));
            CHECK(is_close(Mu * inv(Mu), one_e));
            CHECK(is_close(M * inv(M), one_m));
            CHECK(is_close(inv(M) * M, one_m));

            // gate: rgpr(u, rinv(u)) = I (the rgpr identity element)
            CHECK(is_close(rgpr(v, rinv(v)), I_e));
            CHECK(is_close(rgpr(rinv(v), v), I_e));
            CHECK(is_close(rgpr(B, rinv(B)), I_e));
            CHECK(is_close(rgpr(t, rinv(t)), I_e));
            CHECK(is_close(rgpr(M, rinv(M)), I_m));
            CHECK(is_close(rgpr(rinv(M), M), I_m));
        }
    }

    TEST_CASE("cga2dc: a small object is not a degenerate one")
    {
        fmt::println("cga2dc: a small object is not a degenerate one");

        // The same contract as in cga3dc: what makes a conformal blade degenerate is
        // null-ness, not size, so every divisor is judged against the object's own sum of
        // squared coefficients -- and the same geometry in millimetres instead of metres
        // answers the same.
        double const px = 1.0, py = 2.0, r = 2.5;
        auto const c0 = circle2dc(px, py, r);
        auto const d0 = dipole2dc(px, py, r, 1.0, 0.0);
        auto const l0 = line2dc(px, py, 1.0, 0.0);
        auto const rp0 = round_point2dc(px, py, r);
        auto const v0 = vec2dc(1.0, 2.0, 0.5, 2.0);
        auto const one_e = mvec2dc_e(scalar2dc(1.0));

        for (double w : {1.0, 1.0e-4, 1.0e-8, 1.0e-12}) {
            INFO("weight = ", w);
            CHECK(radius_sq(trivec2dc(w * c0)) == doctest::Approx(r * r));
            CHECK(radius_sq(bivec2dc(w * d0)) == doctest::Approx(r * r));
            CHECK(radius_sq(vec2dc(w * rp0)) == doctest::Approx(r * r));
            CHECK(radius(trivec2dc(w * c0)) == doctest::Approx(r));
            CHECK(!is_flat(trivec2dc(w * c0)));
            CHECK(is_round(trivec2dc(w * c0)));
            CHECK(is_flat(trivec2dc(w * l0)));
            CHECK(is_close(vec2dc(w * v0) * inv(vec2dc(w * v0)), one_e));
            CHECK_THROWS(inv(vec2dc(w * round_point2dc(px, py, 0.0))));
        }

        // the zero element is not a conformal object: it is neither flat nor round
        CHECK_THROWS(is_flat(vec2dc{}));
        CHECK_THROWS(is_round(trivec2dc{}));
    }

    TEST_CASE("cga2dc: congruence and closeness")
    {
        fmt::println("cga2dc: congruence and closeness");

        auto v = vec2dc(1.0, -2.0, 3.0, 0.5);
        auto B = bivec2dc(1.0, 0.0, -2.0, 3.0, 0.0, 1.5);
        auto t = trivec2dc(-1.0, 2.0, 0.0, 4.0);

        // congruent: same subspace up to any non-zero scale (sign included)
        CHECK(is_congruent(v, vec2dc(2.0 * v)));
        CHECK(is_congruent(v, vec2dc(-3.0 * v)));
        CHECK(is_congruent(B, bivec2dc(-0.5 * B)));
        CHECK(is_congruent(t, trivec2dc(7.0 * t)));
        CHECK_FALSE(is_congruent(v, e1_2dc));
        CHECK_FALSE(is_congruent(B, e12_2dc));
        CHECK(is_congruent(scalar2dc(2.0), scalar2dc(-5.0)));
        CHECK(is_congruent(I_2dc, pscalar2dc(-3.0)));

        // embedded points scale-normalize to the same round point
        auto p = point2dc(3.0, 4.0);
        CHECK(is_congruent(p, vec2dc(2.5 * p)));

        // is_close: same value within a relative tolerance
        CHECK(is_close(v, v));
        CHECK_FALSE(is_close(v, vec2dc(2.0 * v)));
        CHECK(is_close(mvec2dc(v, t), mvec2dc(v, t)));
    }

    TEST_CASE("cga2dc: geometric objects, split and norms")
    {
        fmt::println("cga2dc: geometric objects, split and norms");

        // round point (1,2) r=1; null point embedding is the r=0 special case
        auto a = round_point2dc(1.0, 2.0, 1.0);
        CHECK(a == vec2dc(1.0, 2.0, 1.0, 3.0));
        CHECK(round_point2dc(3.0, 4.0, 0.0) == point2dc(3.0, 4.0));

        // circle (1,2) r=1: negative carrier weight, center readable directly
        auto c = circle2dc(1.0, 2.0, 1.0);
        CHECK(c == trivec2dc(2.0, -1.0, -2.0, -1.0));

        // a dipole's two points lie perpendicular to its normal: for center
        // (1,2), r=2, normal (0,1) the points are (-1,2) and (3,2); the join
        // of those embedded points is congruent to the constructed dipole
        auto d = dipole2dc(1.0, 2.0, 2.0, 1.0, 0.0);
        CHECK(is_congruent(d, wdg(point2dc(-1.0, 2.0), point2dc(3.0, 2.0))));

        // the flat point is the dipole with vanishing carrier-line part
        auto fp = flat_point2dc(3.0, 4.0);
        CHECK(round_weight_nrm_sq(fp) == 0.0);
        CHECK(round_bulk_nrm_sq(fp) == 0.0);

        // split: the four parts are disjoint and sum to the object
        auto B = rnd_bivec();
        auto t = rnd_trivec();
        auto v = rnd_vec();
        CHECK(round_bulk(B) + round_weight(B) + flat_bulk(B) + flat_weight(B) == B);
        CHECK(round_bulk(t) + round_weight(t) + flat_bulk(t) + flat_weight(t) == t);
        CHECK(round_bulk(v) + round_weight(v) + flat_bulk(v) + flat_weight(v) == v);

        // norm pins (reference-table values through the dictionaries):
        // round point: rb = |center dist|*w, rw = |w|, fb = |u-comp|, fw = 0
        CHECK(round_bulk_nrm_sq(a) == 5.0);
        CHECK(round_weight_nrm_sq(a) == 1.0);
        CHECK(flat_bulk_nrm_sq(a) == 9.0);
        CHECK(flat_weight_nrm_sq(a) == 0.0);
        CHECK(center_nrm_sq(a) == 5.0); // origin<->center distance squared
        // circle: rw = |w|, fw = center dist * |w|
        CHECK(round_weight_nrm_sq(c) == 1.0);
        CHECK(flat_weight_nrm_sq(c) == 5.0);
        CHECK(center_nrm_sq(c) == 5.0);

        // radius norms: the antidot square r^2 (signed), the dot square -r^2
        CHECK(radius_nrm_sq(a) == 1.0);
        CHECK(radius_nrm_sq(c) == 1.0);
        CHECK(is_close(scalar2dc(radius_sq(d)), scalar2dc(4.0)));
        CHECK(dot(c, c) == scalar2dc(-1.0));
        CHECK(radius_nrm_sq(point2dc(3.0, 4.0)) == 0.0); // null point

        // unitize: the circle's round weight is one coefficient, divided out signed --
        // the result has round weight +1 (c itself carries -1, so it comes back negated)
        auto c3 = trivec2dc(3.0 * c.x, 3.0 * c.y, 3.0 * c.z, 3.0 * c.w);
        CHECK(c.w == -1.0);
        CHECK(unitize(c3).w == 1.0);
        CHECK(unitize(c3) == -c);
        CHECK_THROWS(unitize(fp)); // flat objects have no round weight
    }

    TEST_CASE("cga2dc: carrier, cocarrier, attitude")
    {
        fmt::println("cga2dc: carrier, cocarrier, attitude");

        auto a = round_point2dc(1.0, 2.0, 1.0);
        auto c = circle2dc(1.0, 2.0, 1.0);
        auto d = dipole2dc(1.0, 2.0, 2.0, 1.0, 0.0);

        // carrier: lowest-dimensional flat containing the object. For a round
        // point: the flat point at the same position -- the same object exactly,
        // sign included, as in cga3dc; the flat point is the pga2dp point lifted by
        // the point at infinity, P ^ e4 (a congruence check could not see the sign)
        CHECK(car(a) == flat_point2dc(1.0, 2.0));
        CHECK(wdg(vec2dc(1.0, 2.0, 1.0, 0.0), e4_2dc) == flat_point2dc(1.0, 2.0));
        CHECK(car(a) != -flat_point2dc(1.0, 2.0)); // the pin sees the sign
        // for a dipole: the carrier line -- every point of the dipole lies on
        // it: join of carrier line with either end point vanishes
        CHECK(wdg(point2dc(-1.0, 2.0), car(d)) == pscalar2dc(0.0));
        CHECK(wdg(point2dc(3.0, 2.0), car(d)) == pscalar2dc(0.0));
        // for a circle: the whole space (pseudoscalar; the trailing-wedge
        // convention gives car(c) = -c.w * I -- odd-grade orientation flip
        // vs. the reference's leading-wedge 2D table)
        CHECK(car(c) == pscalar2dc(1.0));

        // cocarrier = carrier of the antidual; meet of cocarrier and carrier
        // is the object's (flat) center
        CHECK(is_congruent(rwdg(ccr(d), car(d)), flat_point2dc(1.0, 2.0)));

        // attitude: origin removed; unitized round point -> weight 1; dipole:
        // carrier direction (perpendicular to the normal) in the v-fields
        CHECK(att(a) == scalar2dc(1.0));
        auto ad = att(d);
        CHECK(is_congruent(vec2dc(ad.x, ad.y, 0.0, 0.0), vec2dc(2.0, 0.0, 0.0, 0.0)));
    }

    TEST_CASE("cga2dc: center, container, partner")
    {
        fmt::println("cga2dc: center, container, partner");

        auto a = round_point2dc(1.0, 2.0, 1.0);
        auto c = circle2dc(1.0, 2.0, 1.0);
        auto d = dipole2dc(1.0, 2.0, 2.0, 1.0, 0.0);

        // cen: the round point with the object's position AND radius
        CHECK(cen(a) == a); // unitized round point is its own center
        CHECK(cen(c) == a); // exact: pins the ccr orientation convention, not
                            // just the subspace
        CHECK(is_congruent(cen(d), round_point2dc(1.0, 2.0, 2.0)));
        // center coordinates: normalize by the origin component
        auto cd = cen(d);
        CHECK(is_close(vec2dc(cd.x / cd.z, cd.y / cd.z, 1.0, cd.w / cd.z),
                       round_point2dc(1.0, 2.0, 2.0)));

        // con: the smallest circle containing the object
        CHECK(is_congruent(con(a), c)); // container of a round point: same r
        CHECK(is_congruent(con(d), circle2dc(1.0, 2.0, 2.0)));
        CHECK(is_congruent(con(c), c)); // a circle is its own container

        // par: same center and carrier, radius squared negated,
        // and always orthogonal to the object (u . par(u) = 0)
        CHECK(par(a) == vec2dc(1.0, 2.0, 1.0, 2.0)); // exact: pins the par sign
        CHECK(is_close(scalar2dc(radius_sq(par(a))), scalar2dc(-1.0)));
        CHECK(is_close(scalar2dc(radius_sq(par(d))), scalar2dc(-4.0)));
        CHECK(is_close(scalar2dc(radius_sq(par(c))), scalar2dc(-1.0)));
        CHECK(is_congruent(cen(par(d)), round_point2dc(1.0, 2.0, 2.0)) ==
              false); // radius differs -> cen not congruent ...
        CHECK(is_close(vec2dc(cen(par(d)).x / cen(par(d)).z,
                              cen(par(d)).y / cen(par(d)).z, 1.0, 0.0),
                       vec2dc(1.0, 2.0, 1.0, 0.0))); // ... but same position
        CHECK(dot(a, par(a)) == scalar2dc(0.0));
        CHECK(dot(d, par(d)) == scalar2dc(0.0));
        CHECK(dot(c, par(c)) == scalar2dc(0.0));
        // par of par restores the object up to a positive factor
        CHECK(is_congruent(par(par(d)), d));

        // the factorization u = car(u) v con(u) holds EXACTLY for a unitized object, the
        // dipole included -- its container takes the right antidual; with the left one,
        // until 2026-12-03, it returned -u -- and the partner keeps the carrier's
        // orientation
        {
            auto const ua = unitize(a);
            auto const ud = unitize(d);
            auto const uc = unitize(c);
            CHECK(is_close(rwdg(car(ua), con(ua)), ua));
            CHECK(is_close(rwdg(car(ud), con(ud)), ud));
            CHECK(is_close(rwdg(car(uc), con(uc)), uc));
            CHECK(is_close(car(par(ud)), car(ud)));
        }
    }

    TEST_CASE("cga2dc: conformal distance and same-type dot products")
    {
        fmt::println("cga2dc: conformal distance and same-type dot products");

        // unitized round points: a1.a2 = -1/2 (v^2 + r1^2 + r2^2)
        auto a1 = round_point2dc(1.0, 2.0, 1.0);
        auto a2 = round_point2dc(4.0, 6.0, 0.0);
        CHECK(dot(a1, a2) == scalar2dc(-0.5 * (25.0 + 1.0 + 0.0)));

        // unitized circles (the codim-1 rounds): c1.c2 = +1/2 (v^2 - r1^2 - r2^2)
        auto c1 = circle2dc(1.0, 0.0, 2.0);
        auto c2 = circle2dc(3.0, 0.0, 2.0);
        CHECK(dot(c1, c2) == scalar2dc(0.5 * (4.0 - 4.0 - 4.0)));

        // orthogonal circles: r1^2 + r2^2 = v^2 (right-aligned intersection)
        auto o1 = circle2dc(0.0, 0.0, 3.0);
        auto o2 = circle2dc(5.0, 0.0, 4.0);
        CHECK(dot(o1, o2) == scalar2dc(0.0));
    }

    TEST_CASE("cga2dc: flat/round classification")
    {
        fmt::println("cga2dc: flat/round classification");

        // in the plane the pairs are dipole/flat point at grade 2 and
        // circle/line at grade 3
        auto rp = round_point2dc(1.0, 2.0, 0.0);
        auto d = dipole2dc(1.0, 2.0, 2.0, 1.0, 0.0);
        auto c = circle2dc(1.0, 2.0, 2.0);
        auto fp = flat_point2dc(1.0, 2.0);
        // cga2dc has no line ctor -- build the flat from its definition,
        // a line is the join of two points with the point at infinity
        auto l = wdg(wdg(round_point2dc(0.0, 0.0, 0.0), round_point2dc(1.0, 0.0, 0.0)),
                     e4_2dc);

        CHECK(is_round(rp));
        CHECK(is_round(d)); // grade 2, round
        CHECK(is_flat(fp)); // grade 2, flat
        CHECK(is_round(c)); // grade 3, round
        CHECK(is_flat(l));  // grade 3, flat

        CHECK(is_round(d) == !is_flat(d));
        CHECK(is_flat(car(rp))); // the carrier of a round point is a flat point

        // relative, so independent of the object's weight
        CHECK(is_flat(1.0e8 * l));
        CHECK(is_round(1.0e8 * c));

        // discriminates at the limit, not at exact zero: l + f c is a circle of radius
        // 1 / f, flat from flat_radius on, which goes with the objects' own type: 1e8 for
        // these, doubles in a float build too
        double const fl = 1.0e-9;
        double const ro = 1.0e-7;
        CHECK(is_flat(l + fl * c));
        CHECK(is_round(l + ro * c));
        CHECK(is_flat(1.0e8 * (l + fl * c)));
        CHECK(is_round(1.0e8 * (l + ro * c)));
        // the limit as an argument is a length; a tolerance is refused
        CHECK(is_flat(l + ro * c, 50.0));
        CHECK_THROWS_WITH_AS(is_flat(l, 1.0e-3), doctest::Contains("is a length"),
                             std::invalid_argument);

        CHECK(round_weight_nrm_sq(l) == 0.0);
        CHECK(round_weight_nrm_sq(c) != 0.0);
    }

    TEST_CASE("cga2dc: directional-argument convention and vector overloads")
    {
        fmt::println("cga2dc: directional-argument convention and vector overloads");

        auto const p = vec2d(1.0, 2.0);
        value_t const r = 2.0;

        // the 2D dipole now takes its DIRECTION, like dipole3dc and like the
        // lines of both algebras: its two points lie at center +/- r*direction
        for (auto const& d : {vec2d(1.0, 0.0), vec2d(0.0, 1.0), vec2d(0.6, 0.8)}) {
            auto dp = dipole2dc(p.x, p.y, r, d.x, d.y);
            auto pts = dipole_points(dp);
            CHECK(pts.first.x / pts.first.z == doctest::Approx(p.x + r * d.x));
            CHECK(pts.first.y / pts.first.z == doctest::Approx(p.y + r * d.y));
            CHECK(pts.second.x / pts.second.z == doctest::Approx(p.x - r * d.x));
            CHECK(pts.second.y / pts.second.z == doctest::Approx(p.y - r * d.y));

            // the new line2dc: points along the direction are incident with it
            auto l = line2dc(p.x, p.y, d.x, d.y);
            auto on = round_point2dc(p.x + 3.0 * d.x, p.y + 3.0 * d.y, 0.0);
            CHECK(is_close(mvec2dc(wdg(on, l)), mvec2dc(scalar2dc(0.0))));
            // a line is FLAT, a dipole is ROUND -- same grade split as in 3d
            CHECK(is_flat(l));
            CHECK(is_round(dp));
        }

        // line2dc matches the hand-built join of two points with infinity
        auto l0 = line2dc(0.0, 0.0, 1.0, 0.0);
        auto l0_by_hand = wdg(
            wdg(round_point2dc(0.0, 0.0, 0.0), round_point2dc(1.0, 0.0, 0.0)), e4_2dc);
        CHECK(l0 == l0_by_hand);

        // the vector-taking overloads build exactly the component-form object
        auto d = vec2d(0.0, 1.0);
        CHECK(round_point2dc(p, r) == round_point2dc(p.x, p.y, r));
        CHECK(flat_point2dc(p) == flat_point2dc(p.x, p.y));
        CHECK(circle2dc(p, r) == circle2dc(p.x, p.y, r));
        CHECK(dipole2dc(p, r, d) == dipole2dc(p.x, p.y, r, d.x, d.y));
        CHECK(line2dc(p, d) == line2dc(p.x, p.y, d.x, d.y));

        // the accessors feed straight back in
        auto c = circle2dc(p, r);
        CHECK(circle2dc(position(c), radius(c)) == c);
    }

    TEST_CASE("cga2dc: direction as one accessor over the object kinds")
    {
        fmt::println("cga2dc: direction as one accessor over the object kinds");

        auto const p = vec2d(1.0, 2.0);
        auto const d = vec2d(0.6, 0.8); // unit
        value_t const r = 2.0;

        auto same = [](vec2d const& a, vec2d const& b) {
            return a.x == doctest::Approx(b.x) && a.y == doctest::Approx(b.y);
        };

        CHECK(same(direction(dipole2dc(p, r, d)), d));
        CHECK(same(direction(line2dc(p, d)), d));

        // weight-independent
        CHECK(same(direction(1.0e7 * dipole2dc(p, r, d)), d));
        CHECK(same(direction(1.0e-7 * line2dc(p, d)), d));

        // the kinds that have none: a flat point, and in the plane a circle
        CHECK_THROWS_AS(direction(flat_point2dc(p)), std::runtime_error);
        CHECK_THROWS_AS(direction(circle2dc(p, r)), std::runtime_error);

        // a rotation by pi/2 carries x to y for both kinds at once
        auto R = get_rotation(0.0, 0.0, pi / 2.0);
        auto const ex = vec2d(1.0, 0.0), ey = vec2d(0.0, 1.0);
        CHECK(same(direction(transform(dipole2dc(p, r, ex), R)), ey));
        CHECK(same(direction(transform(line2dc(p, ex), R)), ey));
        // a translation leaves the direction alone
        auto M = get_translation(4.0, -5.0);
        CHECK(same(direction(transform(line2dc(p, d), M)), d));
    }

    TEST_CASE("cga2dc: Euclidean accessors - radius and position")
    {
        fmt::println("cga2dc: Euclidean accessors - radius and position");

        double const px = 1.0, py = 2.0, r = 2.5;
        auto rp = round_point2dc(px, py, r);
        auto d = dipole2dc(px, py, r, 1.0, 0.0);
        auto c = circle2dc(px, py, r);
        auto fp = flat_point2dc(px, py);

        CHECK(radius(rp) == doctest::Approx(r));
        CHECK(radius(d) == doctest::Approx(r));
        CHECK(radius(c) == doctest::Approx(r));

        // position returns an EGA vec2d; ga_cga.hpp carries the EGA types but
        // not the EGA operations, so compare componentwise here
        auto same = [](vec2d const& a, vec2d const& b) {
            return a.x == doctest::Approx(b.x) && a.y == doctest::Approx(b.y);
        };
        auto const expect = vec2d(px, py);
        CHECK(same(position(rp), expect));
        CHECK(same(position(d), expect));
        CHECK(same(position(c), expect));
        CHECK(same(position(fp), expect)); // flat point: from the flat part

        CHECK(radius(1.0e6 * c) == doctest::Approx(r));
        CHECK(same(position(1.0e6 * c), expect));
        CHECK(same(position(1.0e6 * fp), expect));

        CHECK(radius_sq(par(c)) == doctest::Approx(-r * r));
        CHECK_THROWS_AS(radius(par(c)), std::runtime_error);

        // two circles that do not reach each other meet in an imaginary dipole
        auto miss = rwdg(circle2dc(0.0, 0.0, 1.0), circle2dc(10.0, 0.0, 1.0));
        CHECK(radius_sq(miss) < 0.0);
        CHECK_THROWS_AS(radius(miss), std::runtime_error);

        // a line has no centre
        auto l = wdg(wdg(round_point2dc(0.0, 0.0, 0.0), round_point2dc(1.0, 0.0, 0.0)),
                     e4_2dc);
        CHECK_THROWS_AS(position(l), std::runtime_error);
        CHECK_THROWS(radius(l));

        auto M = get_translation(1.0, -2.0);
        CHECK(same(position(transform(c, M)), vec2d(px + 1.0, py - 2.0)));
        CHECK(radius(transform(c, M)) == doctest::Approx(r));
    }

    TEST_CASE("cga2dc: circle intersection end to end")
    {
        fmt::println("cga2dc: circle intersection end to end");

        // the showcase chain: meet -> radius sign test -> unitize ->
        // p_1,2 = cen(d) +/- (radius/weight) att(d), x/y coordinates
        auto const intersect = [](trivec2dc const& c1, trivec2dc const& c2, vec2dc& p1,
                                  vec2dc& p2) -> bool {
            auto d = rwdg(c1, c2);
            if (radius_sq(d) < 0.0) return false; // no intersection
            auto du = unitize(d);
            auto ctr = cen(du);
            auto dir = att(du);
            value_t const r = std::sqrt(radius_sq(du));
            // center normalized to weight one; only x/y carry meaning here
            value_t const izw = 1.0 / ctr.z;
            p1 = vec2dc(ctr.x * izw + r * dir.x, ctr.y * izw + r * dir.y, 1.0, 0.0);
            p2 = vec2dc(ctr.x * izw - r * dir.x, ctr.y * izw - r * dir.y, 1.0, 0.0);
            return true;
        };

        vec2dc p1, p2;

        // two r=2 circles at (1,0), (3,0): intersection (2, +/-sqrt(3))
        CHECK(intersect(circle2dc(1.0, 0.0, 2.0), circle2dc(3.0, 0.0, 2.0), p1, p2));
        value_t const s3 = std::sqrt(3.0);
        bool const order_a = is_close(p1, vec2dc(2.0, s3, 1.0, 0.0)) &&
                             is_close(p2, vec2dc(2.0, -s3, 1.0, 0.0));
        bool const order_b = is_close(p1, vec2dc(2.0, -s3, 1.0, 0.0)) &&
                             is_close(p2, vec2dc(2.0, s3, 1.0, 0.0));
        CHECK((order_a || order_b));

        // externally tangent circles: single intersection point
        CHECK(intersect(circle2dc(0.0, 0.0, 1.0), circle2dc(3.0, 0.0, 2.0), p1, p2));
        CHECK(is_close(p1, vec2dc(1.0, 0.0, 1.0, 0.0)));
        CHECK(is_close(p2, vec2dc(1.0, 0.0, 1.0, 0.0)));

        // disjoint circles: no intersection (imaginary meet radius)
        CHECK_FALSE(
            intersect(circle2dc(0.0, 0.0, 1.0), circle2dc(5.0, 0.0, 1.0), p1, p2));

        // concentric circles: a DEGENERATE meet. It is not a flat object -- it
        // keeps a round bulk, so is_flat is false -- but it has no round weight
        // at all, hence no radius and no centre. All three accessors must
        // refuse rather than divide by zero (in an ordinary build, without
        // _HD_GA_EXTENDED_TEST_DIV_BY_ZERO, the unguarded division returns
        // -inf, which a caller's `radius_sq < 0` sign test reads as a clean
        // miss). The MESSAGE is pinned because this build's division check
        // would throw anyway, so a bare CHECK_THROWS cannot see the guard.
        auto dcc = rwdg(circle2dc(0.0, 0.0, 1.0), circle2dc(0.0, 0.0, 2.0));
        CHECK_FALSE(is_flat(dcc));
        CHECK(round_weight_nrm_sq(dcc) == 0.0);
        CHECK_THROWS_WITH_AS(radius_sq(dcc), doctest::Contains("no round weight"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS(radius(dcc), doctest::Contains("no round weight"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS(position(dcc), doctest::Contains("no round weight"),
                             std::runtime_error);
        // is_degenerate names that condition, independently of flat/round
        CHECK(is_degenerate(dcc));
        CHECK(is_round(dcc)); // round AND degenerate: the two are independent
        CHECK(is_degenerate(circle2dc(0.0, 0.0, 1.0)) == false); // an ordinary circle
        // nearly concentric: an exact `round_weight_nrm_sq == 0` test misses it,
        // the length of its radius does not -- the reason this is a function
        auto const near_ = rwdg(circle2dc(0.0, 0.0, 1.0), circle2dc(1.0e-16, 0.0, 2.0));
        CHECK(round_weight_nrm_sq(near_) > 0.0);
        CHECK(is_degenerate(near_));

        // the same chain intersects a circle with a LINE, and the line need not
        // pass through the center: a line is the join of two of its points with
        // the point at infinity (a circle through infinity, see the flat objects
        // above). Circle r=2 about the origin against y = 1 (half the radius),
        // y = 2 (tangent) and y = 3 (missing it):
        auto const line_through = [](value_t px, value_t py, value_t dx,
                                     value_t dy) -> trivec2dc {
            return wdg(wdg(round_point2dc(px, py, value_t(0.0)),
                           round_point2dc(px + dx, py + dy, value_t(0.0))),
                       e4_2dc);
        };

        auto const c_r2 = circle2dc(0.0, 0.0, 2.0);
        CHECK(intersect(c_r2, line_through(0.0, 1.0, 1.0, 0.0), p1, p2));
        bool const chord_a = is_close(p1, vec2dc(s3, 1.0, 1.0, 0.0)) &&
                             is_close(p2, vec2dc(-s3, 1.0, 1.0, 0.0));
        bool const chord_b = is_close(p1, vec2dc(-s3, 1.0, 1.0, 0.0)) &&
                             is_close(p2, vec2dc(s3, 1.0, 1.0, 0.0));
        CHECK((chord_a || chord_b)); // x = +/- sqrt(r^2 - 1^2) = +/- sqrt(3)

        CHECK(intersect(c_r2, line_through(0.0, 2.0, 1.0, 0.0), p1, p2)); // tangent
        CHECK(is_close(p1, vec2dc(0.0, 2.0, 1.0, 0.0)));
        CHECK(is_close(p2, vec2dc(0.0, 2.0, 1.0, 0.0)));

        CHECK_FALSE(intersect(c_r2, line_through(0.0, 3.0, 1.0, 0.0), p1, p2));
        CHECK(radius_sq(rwdg(c_r2, line_through(0.0, 3.0, 1.0, 0.0))) == -5.0);

        // the same chain as the library's dipole_points(), which returns NULL points
        // (round_point2dc(x, y, 0), not the weight-only vectors above): the secant
        // pair, the tangent pair coinciding, the imaginary meet throwing
        {
            auto const [q1, q2] =
                dipole_points(rwdg(circle2dc(1.0, 0.0, 2.0), circle2dc(3.0, 0.0, 2.0)));
            bool const oa =
                is_close(q1, round_point2dc(value_t(2.0), s3, value_t(0.0))) &&
                is_close(q2, round_point2dc(value_t(2.0), -s3, value_t(0.0)));
            bool const ob =
                is_close(q1, round_point2dc(value_t(2.0), -s3, value_t(0.0))) &&
                is_close(q2, round_point2dc(value_t(2.0), s3, value_t(0.0)));
            CHECK((oa || ob));
            auto const [t1, t2] =
                dipole_points(rwdg(circle2dc(0.0, 0.0, 1.0), circle2dc(3.0, 0.0, 2.0)));
            CHECK(is_close(t1, round_point2dc(1.0, 0.0, 0.0)));
            CHECK(is_close(t2, round_point2dc(1.0, 0.0, 0.0)));
            CHECK_THROWS(
                dipole_points(rwdg(circle2dc(0.0, 0.0, 1.0), circle2dc(5.0, 0.0, 1.0))));
        }

        // two-link inverse kinematics as that meet: base (0, 0), tip (2, 0), links
        // of length 2 -> the joint at (1, +/- sqrt 3), each solution at L1 from the
        // base and L2 from the tip; a tip beyond L1 + L2 is out of reach (throws),
        // and so is one closer than |L1 - L2|
        {
            auto const [j1, j2] = two_link_ik2dc(0.0, 0.0, 2.0, 0.0, 2.0, 2.0);
            bool const ka =
                is_close(j1, round_point2dc(value_t(1.0), s3, value_t(0.0))) &&
                is_close(j2, round_point2dc(value_t(1.0), -s3, value_t(0.0)));
            bool const kb =
                is_close(j1, round_point2dc(value_t(1.0), -s3, value_t(0.0))) &&
                is_close(j2, round_point2dc(value_t(1.0), s3, value_t(0.0)));
            // the first joint lies to the right of the directed segment from b to t,
            // so swapping b and t swaps the pair
            CHECK(kb);
            CHECK_FALSE(ka);
            auto const [i1, i2] = two_link_ik2dc(2.0, 0.0, 0.0, 0.0, 2.0, 2.0);
            CHECK(is_close(i1, round_point2dc(value_t(1.0), s3, value_t(0.0))));
            CHECK(is_close(i2, round_point2dc(value_t(1.0), -s3, value_t(0.0))));
            // an unequal pair, checked by the link lengths alone
            auto const [k1, k2] = two_link_ik2dc(0.3, -0.2, 1.1, 0.9, 0.8, 0.7);
            for (auto const& k : {k1, k2}) {
                CHECK(std::hypot(k.x - 0.3, k.y + 0.2) == doctest::Approx(0.8));
                CHECK(std::hypot(k.x - 1.1, k.y - 0.9) == doctest::Approx(0.7));
            }
            CHECK_THROWS(two_link_ik2dc(0.0, 0.0, 5.0, 0.0, 2.0, 2.0));
            CHECK_THROWS(two_link_ik2dc(0.0, 0.0, 0.5, 0.0, 2.0, 1.0));
        }
    }

    TEST_CASE("cga2dc: the direction of a dipole, joined and met")
    {
        // the join of two points runs from the first to the second, and so does the line
        // through them
        auto const a1 = round_point2dc(-1.0, 0.0, 0.0);
        auto const a2 = round_point2dc(1.0, 0.0, 0.0);
        auto const d12 = wdg(a1, a2);
        CHECK(direction(d12) == vec2d(1.0, 0.0));
        CHECK(direction(wdg(a2, a1)) == vec2d(-1.0, 0.0));
        CHECK(direction(wdg(d12, e4_2dc)) == vec2d(1.0, 0.0));
        CHECK(position(d12) == vec2d(0.0, 0.0));
        CHECK(std::abs(radius_sq(d12) - 1.0) < 10.0 * eps);

        // two unit circles, c2 at the distance D to the right of c1. The dipole c1 v c2
        // has the same direction (0, -1) whether the circles cross (D = 1.5), touch
        // (D = 2) or miss (D = 5), and the reversed meet has the opposite one. The
        // direction decides which of the two points is p+ = p + r v
        auto const c1 = circle2dc(0.0, 0.0, 1.0);
        auto const v = vec2d(0.0, -1.0);

        struct row {
            value_t dist, r_sq, px;
        };

        for (auto const& k :
             {row{1.5, 0.4375, 0.75}, row{2.0, 0.0, 1.0}, row{5.0, -5.25, 2.5}}) {
            auto const c2 = circle2dc(k.dist, value_t(0.0), value_t(1.0));
            auto const d = rwdg(c1, c2);
            auto const d_rev = rwdg(c2, c1);
            CAPTURE(k.dist);
            CHECK(std::abs(radius_sq(d) - k.r_sq) < 10.0 * eps);
            CHECK(position(d) == vec2d(k.px, 0.0));
            CHECK(direction(d) == v);
            CHECK(direction(d_rev) == -v);
            // the carrier, the radical axis, runs the same way as the dipole
            CHECK(direction(car(d)) == v);

            if (k.r_sq < 0.0) {
                CHECK_THROWS(dipole_points(d));
                continue;
            }
            auto const r = std::sqrt(k.r_sq);
            auto const [p_plus, p_minus] = dipole_points(d);
            CHECK(is_close(p_plus, round_point2dc(k.px, -r, value_t(0.0))));
            CHECK(is_close(p_minus, round_point2dc(k.px, r, value_t(0.0))));
            auto const [q_plus, q_minus] = dipole_points(d_rev);
            CHECK(is_close(q_plus, p_minus));
            CHECK(is_close(q_minus, p_plus));
        }
    }

    TEST_CASE("cga2dc: conformal conjugate and containment")
    {
        fmt::println("cga2dc: conformal conjugate and containment");

        auto a = round_point2dc(1.0, 2.0, 1.0);
        auto d = dipole2dc(1.0, 2.0, 2.0, 1.0, 0.0);
        auto c = circle2dc(1.0, 2.0, 1.0);

        // involution
        CHECK(cconj(cconj(a)) == a);
        CHECK(cconj(cconj(d)) == d);
        CHECK(cconj(cconj(c)) == c);

        // alternate center norm: dot(u, cconj(u)) = center_nrm_sq(u)
        // = squared distance origin <-> center for unitized round objects
        CHECK(dot(a, cconj(a)) == scalar2dc(5.0));
        CHECK(dot(c, cconj(c)) == scalar2dc(5.0));
        CHECK(scalar2dc(center_nrm_sq(a)) == dot(a, cconj(a)));
        CHECK(scalar2dc(center_nrm_sq(c)) == dot(c, cconj(c)));
        CHECK(is_close(scalar2dc(center_nrm_sq(d)),
                       scalar2dc(value_t(dot(d, cconj(d))) / round_weight_nrm_sq(d))));

        // the conjugate's center is reflected through the origin, its radius
        // adjusted: for a unitized round point r'^2 = -2*|p|^2 - r^2, for a
        // unitized circle r'^2 = 2*|p|^2 - r^2
        CHECK(is_close(scalar2dc(radius_sq(cconj(a))), scalar2dc(-11.0)));
        CHECK(is_close(scalar2dc(radius_sq(cconj(c))), scalar2dc(9.0)));
        auto cc = cen(cconj(c));
        CHECK(is_close(vec2dc(cc.x / cc.z, cc.y / cc.z, 1.0, 0.0),
                       vec2dc(-1.0, -2.0, 1.0, 0.0)));

        // containment: wdg(a, c) = -1/2 (v^2 + r^2 - R^2) * I for a unitized
        // round point (radius r) and circle (radius R) with center distance v
        auto const contain = [](value_t px, value_t py, value_t r, value_t cx, value_t cy,
                                value_t R) {
            auto val = wdg(round_point2dc(px, py, r), circle2dc(cx, cy, R));
            value_t const v_sq = (px - cx) * (px - cx) + (py - cy) * (py - cy);
            CHECK(val == pscalar2dc(-0.5 * (v_sq + r * r - R * R)));
        };
        contain(0.0, 0.0, 0.0, 1.0, 0.0, 2.0); // off-circle null point
        contain(3.0, 0.0, 0.0, 1.0, 0.0, 2.0); // on-circle null point -> 0
        contain(2.0, 1.0, 1.0, 1.0, 1.0, 2.0); // polar aligned: v^2+r^2 = R^2 -> 0
        contain(2.0, -1.0, 1.5, -1.0, 0.5, 2.0);

        // every round object contains its own round center: u ^ cen(u) = 0
        CHECK(wdg(a, cen(a)) == bivec2dc());
        CHECK(is_close(wdg(d, cen(d)), trivec2dc()));
        CHECK(wdg(c, cen(c)) == pscalar2dc(0.0));

        // dipole surface points p_pm = cen(d) +/- radius_nrm * att(d) (the
        // formula behind the circle-intersection chain), unitized dipole
        auto du = unitize(d);
        auto ctr = cen(du);
        auto dir = att(du);
        value_t const rn = std::sqrt(radius_sq(du));
        auto p1 =
            vec2dc(ctr.x / ctr.z + rn * dir.x, ctr.y / ctr.z + rn * dir.y, 1.0, 0.0);
        auto p2 =
            vec2dc(ctr.x / ctr.z - rn * dir.x, ctr.y / ctr.z - rn * dir.y, 1.0, 0.0);
        // d was built with center (1,2), r=2, normal (0,1): points (-1,2), (3,2)
        bool const ok_a = is_close(p1, vec2dc(3.0, 2.0, 1.0, 0.0)) &&
                          is_close(p2, vec2dc(-1.0, 2.0, 1.0, 0.0));
        bool const ok_b = is_close(p1, vec2dc(-1.0, 2.0, 1.0, 0.0)) &&
                          is_close(p2, vec2dc(3.0, 2.0, 1.0, 0.0));
        CHECK((ok_a || ok_b));
    }

    TEST_CASE("cga2dc: exp, log and sqrt of regressive versors")
    {
        fmt::println("cga2dc: exp, log and sqrt of regressive versors");

        auto const I_e = mvec2dc_e(pscalar2dc(1.0));

        // line through two Euclidean points (a circle through infinity)
        auto const line_through = [](value_t x1, value_t y1, value_t x2, value_t y2) {
            return wdg(wdg(point2dc(x1, y1), point2dc(x2, y2)), e4_2dc);
        };
        // even-versor sandwich, spelled out with rgpr until transform() lands
        auto const sandwich = [](mvec2dc_e const& M, vec2dc const& X) {
            return gr1(rgpr(rgpr(M, X), rrev(M)));
        };

        // the identity: exp of the zero generator is the rgpr identity I
        CHECK(rexp(bivec2dc()) == I_e);

        // group gates on generic generators
        for (int i = 0; i < 3; ++i) {
            auto B = bivec2dc(0.1 * rnd_int(), 0.1 * rnd_int(), 0.1 * rnd_int(),
                              0.1 * rnd_int(), 0.1 * rnd_int(), 0.1 * rnd_int());
            auto U = rexp(B);
            CHECK(is_close(rgpr(U, rrev(U)), I_e)); // unit versor
            CHECK(is_close(rgpr(rexp(0.3 * B), rexp(0.5 * B)), rexp(0.8 * B)));
            CHECK(is_close(rlog(U), B)); // principal
            CHECK(is_close(rgpr(rsqrt(U), rsqrt(U)), U));
            CHECK(is_close(rsqrt(U), rexp(0.5 * B)));
        }

        // TRANSLATION: reflections in the parallel lines x=0 and x=1 compose
        // to the translation by (2,0); the versor is exactly I - e24 and its
        // generator is exactly parabolic (rgpr(B,B) = 0, series terminates)
        auto Mt = rgpr(line_through(1.0, 0.0, 1.0, 1.0),  // x = 1
                       line_through(0.0, 0.0, 0.0, 1.0)); // x = 0
        CHECK(Mt == mvec2dc_e(scalar2dc(0.0), bivec2dc(0.0, 0.0, 0.0, 0.0, -1.0, 0.0),
                              pscalar2dc(1.0)));
        CHECK(rgpr(Mt, rrev(Mt)) == I_e);
        CHECK(sandwich(Mt, point2dc(0.5, 2.0)) == point2dc(2.5, 2.0)); // exact
        auto Bt = rlog(Mt);
        CHECK(rgpr(Bt, Bt) == mvec2dc_e(scalar2dc(0.0))); // parabolic generator
        CHECK(rexp(Bt) == Mt);

        // ROTATION about the origin by pi/2 (line pair at 45 degrees); the
        // raw two-line versor is not unit -- normalize the sandwiched point
        auto Mr =
            rgpr(line_through(0.0, 0.0, 1.0, 1.0), line_through(0.0, 0.0, 1.0, 0.0));
        CHECK(is_close(unitize(sandwich(Mr, point2dc(1.0, 0.0))), point2dc(0.0, 1.0)));

        // a full turn (2 pi) exponentiates to -I, the far root, where the principal
        // logarithm is singular: rlog returns the generator of -(-I) = I, the same
        // transformation, the identity (it threw until 2026-10-27)
        auto Br = rlog(mvec2dc_e(1.0 / std::sqrt(2.0) * Mr)); // pi/2 generator
        CHECK(is_close(rexp(4.0 * Br), mvec2dc_e(pscalar2dc(-1.0))));
        CHECK(is_close(rlog(rexp(4.0 * Br)), bivec2dc{}));
        CHECK(is_same_transform(rexp(rlog(rexp(4.0 * Br))), rexp(4.0 * Br)));
        // ... and the raw two-line versor, which is not unit, has the same generator:
        // rlog normalizes its input (since 2026-10-27)
        CHECK(is_close(rlog(Mr), Br));

        // DILATION: inversion in concentric circles r=1 then r=2 scales by 4
        auto Md = rgpr(circle2dc(0.0, 0.0, 2.0), circle2dc(0.0, 0.0, 1.0));
        CHECK(is_close(unitize(sandwich(Md, point2dc(1.0, 0.0))), point2dc(4.0, 0.0)));
        CHECK(is_close(unitize(sandwich(Md, point2dc(-0.5, 0.25))), point2dc(-2.0, 1.0)));
    }

    TEST_CASE("cga2dc: conformal transformations")
    {
        fmt::println("cga2dc: conformal transformations");

        auto const up = [](vec2dc const& v) { return unitize(v); };

        // TRANSLATION: exact on embedded points; matches the two-line versor
        auto Tr = get_translation(2.0, 0.0);
        CHECK(transform(point2dc(0.5, 2.0), Tr) == point2dc(2.5, 2.0));
        auto line_x0 = wdg(wdg(point2dc(0.0, 0.0), point2dc(0.0, 1.0)), e4_2dc);
        auto line_x1 = wdg(wdg(point2dc(1.0, 0.0), point2dc(1.0, 1.0)), e4_2dc);
        CHECK(is_same_transform(Tr, mvec2dc_e(rgpr(line_x1, line_x0))));
        // a translated circle keeps its radius
        auto c = circle2dc(1.0, 2.0, 1.5);
        CHECK(is_close(scalar2dc(radius_sq(transform(c, Tr))), scalar2dc(radius_sq(c))));

        // ROTATION about a point (counterclockwise for positive angles)
        auto Ro = get_rotation(0.0, 0.0, 0.5 * pi);
        CHECK(is_close(up(transform(point2dc(1.0, 0.0), Ro)), point2dc(0.0, 1.0)));
        auto Rc = get_rotation(1.0, 1.0, 0.5 * pi);
        CHECK(is_close(up(transform(point2dc(2.0, 1.0), Rc)), point2dc(1.0, 2.0)));
        CHECK(is_close(scalar2dc(radius_sq(transform(c, Rc))), scalar2dc(radius_sq(c))));
        // rotation angles add; a full turn acts as the identity
        CHECK(is_same_transform(rgpr(Ro, Ro), get_rotation(0.0, 0.0, pi)));
        CHECK(is_same_transform(get_rotation(0.5, 0.5, 2.0 * pi),
                                mvec2dc_e(pscalar2dc(1.0))));
        // the generator as the builder's comment states it: the NEGATED flat point
        // (the flat point P ^ e4 carries the clockwise orientation); with the flat
        // point itself the same angle turns the other way
        auto const fp_c = flat_point2dc(1.0, 1.0);
        CHECK(is_close(Rc, rexp(bivec2dc(-0.25 * pi * fp_c))));
        CHECK(
            is_close(up(transform(point2dc(2.0, 1.0), rexp(bivec2dc(0.25 * pi * fp_c)))),
                     point2dc(1.0, 0.0)));

        // DILATION about a point; radius scales by sigma
        auto Di = get_dilation(0.0, 0.0, 4.0);
        CHECK(is_close(up(transform(point2dc(1.0, 0.0), Di)), point2dc(4.0, 0.0)));
        auto Dm = get_dilation(1.0, 1.0, 2.0);
        CHECK(is_close(up(transform(point2dc(2.0, 1.0), Dm)), point2dc(3.0, 1.0)));
        CHECK(is_close(scalar2dc(radius_sq(transform(c, Dm))),
                       scalar2dc(4.0 * radius_sq(c))));
        // matches the concentric-circle inversion pair
        auto Dc = rgpr(circle2dc(0.0, 0.0, 2.0), circle2dc(0.0, 0.0, 1.0));
        CHECK(is_same_transform(Di, mvec2dc_e(Dc)));
        CHECK_THROWS(get_dilation(0.0, 0.0, 0.0));
        // the generator as the builder's comment states it: the right antidual of the
        // flat point, as the antidual of flat_point3dc in cga3dc; its dual would shrink
        auto const ln2 = std::log(2.0);
        CHECK(is_close(Dm, rexp(bivec2dc(-0.5 * ln2 * r_antidual(fp_c)))));
        CHECK(is_close(
            up(transform(point2dc(2.0, 1.0), rexp(bivec2dc(-0.5 * ln2 * r_dual(fp_c))))),
            point2dc(1.5, 1.0)));

        // INVERSION in the unit circle: geometric reciprocal r^2/x, on-circle
        // points fixed, involutive
        auto uc = circle2dc(0.0, 0.0, 1.0);
        CHECK(is_congruent(invert_on(point2dc(2.0, 0.0), uc), point2dc(0.5, 0.0)));
        CHECK(is_congruent(invert_on(point2dc(0.0, -1.0), uc), point2dc(0.0, -1.0)));
        CHECK(is_congruent(invert_on(invert_on(point2dc(0.3, -0.7), uc), uc),
                           point2dc(0.3, -0.7)));
        // a circle through the center of inversion maps to a LINE (round
        // weight zero); its image contains the image of any circle point
        auto c0 = circle2dc(1.0, 0.0, 1.0); // passes through the origin
        auto img = invert_on(c0, uc);
        CHECK(std::abs(round_weight_nrm_sq(img)) < 1.0e-12);
        CHECK(std::abs(value_t(wdg(invert_on(point2dc(2.0, 0.0), uc), img))) < 1.0e-12);
        // a circle NOT through the center maps to a circle
        CHECK(round_weight_nrm_sq(invert_on(circle2dc(3.0, 0.0, 1.0), uc)) > 0.1);

        // versor equality is decided by action: M vs -M and uniform rescaling
        // act identically; genuinely different motors do not
        CHECK(is_same_transform(Ro, mvec2dc_e(-1.0 * Ro)));
        CHECK(is_same_transform(Ro, mvec2dc_e(2.0 * Ro)));
        CHECK_FALSE(is_same_transform(Ro, get_rotation(0.0, 0.0, pi)));
        CHECK_FALSE(is_same_transform(Tr, Di));

        // composition sanity: rotation about m = T(m) o rotation about origin
        // o T(-m)
        auto Rc2 = rgpr(rgpr(get_translation(1.0, 1.0), Ro), get_translation(-1.0, -1.0));
        CHECK(is_same_transform(Rc, mvec2dc_e(Rc2)));
    }

    TEST_CASE("cga2dc: exported extended metric arrays")
    {
        fmt::println("cga2dc: exported extended metric arrays");

        // the regressive extended metric is the anti-exomorphism = -G
        for (size_t i = 0; i < cga2dc_metric.size(); ++i) {
            CHECK(cga2dc_rmetric[i] == -cga2dc_metric[i]);
        }

        // G against the LIVE dot product, per grade block (dot(e_i, e_j) is
        // the extended metric pairing); rdot likewise against the regressive
        // metric
        auto G = cga2dc_metric_view();
        auto Gr = cga2dc_rmetric_view();
        CHECK(value_t(dot(scalar2dc(1.0), scalar2dc(1.0))) == G[0, 0]);
        CHECK(value_t(rdot(scalar2dc(1.0), scalar2dc(1.0))) == Gr[0, 0]);
        std::array<vec2dc, 4> const vs{e1_2dc, e2_2dc, e3_2dc, e4_2dc};
        for (size_t i = 0; i < 4; ++i) {
            for (size_t j = 0; j < 4; ++j) {
                CHECK(value_t(dot(vs[i], vs[j])) == G[i + 1, j + 1]);
                CHECK(value_t(rdot(vs[i], vs[j])) == Gr[i + 1, j + 1]);
            }
        }
        std::array<bivec2dc, 6> const bs{e31_2dc, e32_2dc, e12_2dc,
                                         e14_2dc, e24_2dc, e34_2dc};
        for (size_t i = 0; i < 6; ++i) {
            for (size_t j = 0; j < 6; ++j) {
                CHECK(value_t(dot(bs[i], bs[j])) == G[i + 5, j + 5]);
                CHECK(value_t(rdot(bs[i], bs[j])) == Gr[i + 5, j + 5]);
            }
        }
        std::array<trivec2dc, 4> const ts{e314_2dc, e324_2dc, e124_2dc, e321_2dc};
        for (size_t i = 0; i < 4; ++i) {
            for (size_t j = 0; j < 4; ++j) {
                CHECK(value_t(dot(ts[i], ts[j])) == G[i + 11, j + 11]);
                CHECK(value_t(rdot(ts[i], ts[j])) == Gr[i + 11, j + 11]);
            }
        }
        CHECK(value_t(dot(I_2dc, I_2dc)) == G[15, 15]);
        CHECK(value_t(rdot(I_2dc, I_2dc)) == Gr[15, 15]);
    }

    TEST_CASE("cga2dc: fmt printing")
    {
        fmt::println("cga2dc: fmt printing");
        vec2dc v(1.0, 2.0, 3.0, 4.0);
        auto const s = fmt::format("{}", v);
        CHECK(s.size() > 0);
        fmt::println("   vec2dc: {}", v);
        fmt::println("");
    }

    TEST_CASE("MVec2dc: +/- closure over every type pair")
    {
        fmt::println("MVec2dc: +/- closure over every type pair");

        // Every pair of cga2dc types must add and subtract, and the result must
        // equal the same sum carried out in the full multivector. The operators
        // themselves keep the NARROWEST type that holds the grade union; widening
        // here is only so one reference expression can check them all.

        auto const Scalar2dc_ = scalar2dc(2.0);
        auto const Vec2dc_ = vec2dc(3.0, -4.0, 5.0, -6.0);
        auto const BiVec2dc_ = bivec2dc(1.0, -2.0, 3.0, -4.0, 5.0, -6.0);
        auto const TriVec2dc_ = trivec2dc(-7.0, 8.0, -9.0, 10.0);
        auto const PScalar2dc_ = pscalar2dc(-11.0);
        auto const MVec2dc_E_ = mvec2dc_e(
            scalar2dc(1.5), bivec2dc(2.0, -3.0, 4.0, -5.0, 6.0, -7.0), pscalar2dc(8.5));
        auto const MVec2dc_U_ =
            mvec2dc_u(vec2dc(-1.0, 2.0, -3.0, 4.0), trivec2dc(5.0, -6.0, 7.0, -8.0));
        auto const MVec2dc_ =
            mvec2dc(scalar2dc(0.5), vec2dc(1.0, 2.0, 3.0, 4.0),
                    bivec2dc(5.0, 6.0, 7.0, 8.0, 9.0, 10.0),
                    trivec2dc(11.0, 12.0, 13.0, 14.0), pscalar2dc(15.0));

        CHECK(mvec2dc(Scalar2dc_ + Scalar2dc_) ==
              mvec2dc(Scalar2dc_) + mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(Scalar2dc_ - Scalar2dc_) ==
              mvec2dc(Scalar2dc_) - mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(Scalar2dc_ + Vec2dc_) == mvec2dc(Scalar2dc_) + mvec2dc(Vec2dc_));
        CHECK(mvec2dc(Scalar2dc_ - Vec2dc_) == mvec2dc(Scalar2dc_) - mvec2dc(Vec2dc_));
        CHECK(mvec2dc(Scalar2dc_ + BiVec2dc_) ==
              mvec2dc(Scalar2dc_) + mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(Scalar2dc_ - BiVec2dc_) ==
              mvec2dc(Scalar2dc_) - mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(Scalar2dc_ + TriVec2dc_) ==
              mvec2dc(Scalar2dc_) + mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(Scalar2dc_ - TriVec2dc_) ==
              mvec2dc(Scalar2dc_) - mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(Scalar2dc_ + PScalar2dc_) ==
              mvec2dc(Scalar2dc_) + mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(Scalar2dc_ - PScalar2dc_) ==
              mvec2dc(Scalar2dc_) - mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(Scalar2dc_ + MVec2dc_E_) ==
              mvec2dc(Scalar2dc_) + mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(Scalar2dc_ - MVec2dc_E_) ==
              mvec2dc(Scalar2dc_) - mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(Scalar2dc_ + MVec2dc_U_) ==
              mvec2dc(Scalar2dc_) + mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(Scalar2dc_ - MVec2dc_U_) ==
              mvec2dc(Scalar2dc_) - mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(Scalar2dc_ + MVec2dc_) == mvec2dc(Scalar2dc_) + mvec2dc(MVec2dc_));
        CHECK(mvec2dc(Scalar2dc_ - MVec2dc_) == mvec2dc(Scalar2dc_) - mvec2dc(MVec2dc_));
        CHECK(mvec2dc(Vec2dc_ + Scalar2dc_) == mvec2dc(Vec2dc_) + mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(Vec2dc_ - Scalar2dc_) == mvec2dc(Vec2dc_) - mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(Vec2dc_ + Vec2dc_) == mvec2dc(Vec2dc_) + mvec2dc(Vec2dc_));
        CHECK(mvec2dc(Vec2dc_ - Vec2dc_) == mvec2dc(Vec2dc_) - mvec2dc(Vec2dc_));
        CHECK(mvec2dc(Vec2dc_ + BiVec2dc_) == mvec2dc(Vec2dc_) + mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(Vec2dc_ - BiVec2dc_) == mvec2dc(Vec2dc_) - mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(Vec2dc_ + TriVec2dc_) == mvec2dc(Vec2dc_) + mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(Vec2dc_ - TriVec2dc_) == mvec2dc(Vec2dc_) - mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(Vec2dc_ + PScalar2dc_) == mvec2dc(Vec2dc_) + mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(Vec2dc_ - PScalar2dc_) == mvec2dc(Vec2dc_) - mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(Vec2dc_ + MVec2dc_E_) == mvec2dc(Vec2dc_) + mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(Vec2dc_ - MVec2dc_E_) == mvec2dc(Vec2dc_) - mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(Vec2dc_ + MVec2dc_U_) == mvec2dc(Vec2dc_) + mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(Vec2dc_ - MVec2dc_U_) == mvec2dc(Vec2dc_) - mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(Vec2dc_ + MVec2dc_) == mvec2dc(Vec2dc_) + mvec2dc(MVec2dc_));
        CHECK(mvec2dc(Vec2dc_ - MVec2dc_) == mvec2dc(Vec2dc_) - mvec2dc(MVec2dc_));
        CHECK(mvec2dc(BiVec2dc_ + Scalar2dc_) ==
              mvec2dc(BiVec2dc_) + mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(BiVec2dc_ - Scalar2dc_) ==
              mvec2dc(BiVec2dc_) - mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(BiVec2dc_ + Vec2dc_) == mvec2dc(BiVec2dc_) + mvec2dc(Vec2dc_));
        CHECK(mvec2dc(BiVec2dc_ - Vec2dc_) == mvec2dc(BiVec2dc_) - mvec2dc(Vec2dc_));
        CHECK(mvec2dc(BiVec2dc_ + BiVec2dc_) == mvec2dc(BiVec2dc_) + mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(BiVec2dc_ - BiVec2dc_) == mvec2dc(BiVec2dc_) - mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(BiVec2dc_ + TriVec2dc_) ==
              mvec2dc(BiVec2dc_) + mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(BiVec2dc_ - TriVec2dc_) ==
              mvec2dc(BiVec2dc_) - mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(BiVec2dc_ + PScalar2dc_) ==
              mvec2dc(BiVec2dc_) + mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(BiVec2dc_ - PScalar2dc_) ==
              mvec2dc(BiVec2dc_) - mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(BiVec2dc_ + MVec2dc_E_) ==
              mvec2dc(BiVec2dc_) + mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(BiVec2dc_ - MVec2dc_E_) ==
              mvec2dc(BiVec2dc_) - mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(BiVec2dc_ + MVec2dc_U_) ==
              mvec2dc(BiVec2dc_) + mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(BiVec2dc_ - MVec2dc_U_) ==
              mvec2dc(BiVec2dc_) - mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(BiVec2dc_ + MVec2dc_) == mvec2dc(BiVec2dc_) + mvec2dc(MVec2dc_));
        CHECK(mvec2dc(BiVec2dc_ - MVec2dc_) == mvec2dc(BiVec2dc_) - mvec2dc(MVec2dc_));
        CHECK(mvec2dc(TriVec2dc_ + Scalar2dc_) ==
              mvec2dc(TriVec2dc_) + mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(TriVec2dc_ - Scalar2dc_) ==
              mvec2dc(TriVec2dc_) - mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(TriVec2dc_ + Vec2dc_) == mvec2dc(TriVec2dc_) + mvec2dc(Vec2dc_));
        CHECK(mvec2dc(TriVec2dc_ - Vec2dc_) == mvec2dc(TriVec2dc_) - mvec2dc(Vec2dc_));
        CHECK(mvec2dc(TriVec2dc_ + BiVec2dc_) ==
              mvec2dc(TriVec2dc_) + mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(TriVec2dc_ - BiVec2dc_) ==
              mvec2dc(TriVec2dc_) - mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(TriVec2dc_ + TriVec2dc_) ==
              mvec2dc(TriVec2dc_) + mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(TriVec2dc_ - TriVec2dc_) ==
              mvec2dc(TriVec2dc_) - mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(TriVec2dc_ + PScalar2dc_) ==
              mvec2dc(TriVec2dc_) + mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(TriVec2dc_ - PScalar2dc_) ==
              mvec2dc(TriVec2dc_) - mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(TriVec2dc_ + MVec2dc_E_) ==
              mvec2dc(TriVec2dc_) + mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(TriVec2dc_ - MVec2dc_E_) ==
              mvec2dc(TriVec2dc_) - mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(TriVec2dc_ + MVec2dc_U_) ==
              mvec2dc(TriVec2dc_) + mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(TriVec2dc_ - MVec2dc_U_) ==
              mvec2dc(TriVec2dc_) - mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(TriVec2dc_ + MVec2dc_) == mvec2dc(TriVec2dc_) + mvec2dc(MVec2dc_));
        CHECK(mvec2dc(TriVec2dc_ - MVec2dc_) == mvec2dc(TriVec2dc_) - mvec2dc(MVec2dc_));
        CHECK(mvec2dc(PScalar2dc_ + Scalar2dc_) ==
              mvec2dc(PScalar2dc_) + mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(PScalar2dc_ - Scalar2dc_) ==
              mvec2dc(PScalar2dc_) - mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(PScalar2dc_ + Vec2dc_) == mvec2dc(PScalar2dc_) + mvec2dc(Vec2dc_));
        CHECK(mvec2dc(PScalar2dc_ - Vec2dc_) == mvec2dc(PScalar2dc_) - mvec2dc(Vec2dc_));
        CHECK(mvec2dc(PScalar2dc_ + BiVec2dc_) ==
              mvec2dc(PScalar2dc_) + mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(PScalar2dc_ - BiVec2dc_) ==
              mvec2dc(PScalar2dc_) - mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(PScalar2dc_ + TriVec2dc_) ==
              mvec2dc(PScalar2dc_) + mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(PScalar2dc_ - TriVec2dc_) ==
              mvec2dc(PScalar2dc_) - mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(PScalar2dc_ + PScalar2dc_) ==
              mvec2dc(PScalar2dc_) + mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(PScalar2dc_ - PScalar2dc_) ==
              mvec2dc(PScalar2dc_) - mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(PScalar2dc_ + MVec2dc_E_) ==
              mvec2dc(PScalar2dc_) + mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(PScalar2dc_ - MVec2dc_E_) ==
              mvec2dc(PScalar2dc_) - mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(PScalar2dc_ + MVec2dc_U_) ==
              mvec2dc(PScalar2dc_) + mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(PScalar2dc_ - MVec2dc_U_) ==
              mvec2dc(PScalar2dc_) - mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(PScalar2dc_ + MVec2dc_) ==
              mvec2dc(PScalar2dc_) + mvec2dc(MVec2dc_));
        CHECK(mvec2dc(PScalar2dc_ - MVec2dc_) ==
              mvec2dc(PScalar2dc_) - mvec2dc(MVec2dc_));
        CHECK(mvec2dc(MVec2dc_E_ + Scalar2dc_) ==
              mvec2dc(MVec2dc_E_) + mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(MVec2dc_E_ - Scalar2dc_) ==
              mvec2dc(MVec2dc_E_) - mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(MVec2dc_E_ + Vec2dc_) == mvec2dc(MVec2dc_E_) + mvec2dc(Vec2dc_));
        CHECK(mvec2dc(MVec2dc_E_ - Vec2dc_) == mvec2dc(MVec2dc_E_) - mvec2dc(Vec2dc_));
        CHECK(mvec2dc(MVec2dc_E_ + BiVec2dc_) ==
              mvec2dc(MVec2dc_E_) + mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(MVec2dc_E_ - BiVec2dc_) ==
              mvec2dc(MVec2dc_E_) - mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(MVec2dc_E_ + TriVec2dc_) ==
              mvec2dc(MVec2dc_E_) + mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(MVec2dc_E_ - TriVec2dc_) ==
              mvec2dc(MVec2dc_E_) - mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(MVec2dc_E_ + PScalar2dc_) ==
              mvec2dc(MVec2dc_E_) + mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(MVec2dc_E_ - PScalar2dc_) ==
              mvec2dc(MVec2dc_E_) - mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(MVec2dc_E_ + MVec2dc_E_) ==
              mvec2dc(MVec2dc_E_) + mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(MVec2dc_E_ - MVec2dc_E_) ==
              mvec2dc(MVec2dc_E_) - mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(MVec2dc_E_ + MVec2dc_U_) ==
              mvec2dc(MVec2dc_E_) + mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(MVec2dc_E_ - MVec2dc_U_) ==
              mvec2dc(MVec2dc_E_) - mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(MVec2dc_E_ + MVec2dc_) == mvec2dc(MVec2dc_E_) + mvec2dc(MVec2dc_));
        CHECK(mvec2dc(MVec2dc_E_ - MVec2dc_) == mvec2dc(MVec2dc_E_) - mvec2dc(MVec2dc_));
        CHECK(mvec2dc(MVec2dc_U_ + Scalar2dc_) ==
              mvec2dc(MVec2dc_U_) + mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(MVec2dc_U_ - Scalar2dc_) ==
              mvec2dc(MVec2dc_U_) - mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(MVec2dc_U_ + Vec2dc_) == mvec2dc(MVec2dc_U_) + mvec2dc(Vec2dc_));
        CHECK(mvec2dc(MVec2dc_U_ - Vec2dc_) == mvec2dc(MVec2dc_U_) - mvec2dc(Vec2dc_));
        CHECK(mvec2dc(MVec2dc_U_ + BiVec2dc_) ==
              mvec2dc(MVec2dc_U_) + mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(MVec2dc_U_ - BiVec2dc_) ==
              mvec2dc(MVec2dc_U_) - mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(MVec2dc_U_ + TriVec2dc_) ==
              mvec2dc(MVec2dc_U_) + mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(MVec2dc_U_ - TriVec2dc_) ==
              mvec2dc(MVec2dc_U_) - mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(MVec2dc_U_ + PScalar2dc_) ==
              mvec2dc(MVec2dc_U_) + mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(MVec2dc_U_ - PScalar2dc_) ==
              mvec2dc(MVec2dc_U_) - mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(MVec2dc_U_ + MVec2dc_E_) ==
              mvec2dc(MVec2dc_U_) + mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(MVec2dc_U_ - MVec2dc_E_) ==
              mvec2dc(MVec2dc_U_) - mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(MVec2dc_U_ + MVec2dc_U_) ==
              mvec2dc(MVec2dc_U_) + mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(MVec2dc_U_ - MVec2dc_U_) ==
              mvec2dc(MVec2dc_U_) - mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(MVec2dc_U_ + MVec2dc_) == mvec2dc(MVec2dc_U_) + mvec2dc(MVec2dc_));
        CHECK(mvec2dc(MVec2dc_U_ - MVec2dc_) == mvec2dc(MVec2dc_U_) - mvec2dc(MVec2dc_));
        CHECK(mvec2dc(MVec2dc_ + Scalar2dc_) == mvec2dc(MVec2dc_) + mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(MVec2dc_ - Scalar2dc_) == mvec2dc(MVec2dc_) - mvec2dc(Scalar2dc_));
        CHECK(mvec2dc(MVec2dc_ + Vec2dc_) == mvec2dc(MVec2dc_) + mvec2dc(Vec2dc_));
        CHECK(mvec2dc(MVec2dc_ - Vec2dc_) == mvec2dc(MVec2dc_) - mvec2dc(Vec2dc_));
        CHECK(mvec2dc(MVec2dc_ + BiVec2dc_) == mvec2dc(MVec2dc_) + mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(MVec2dc_ - BiVec2dc_) == mvec2dc(MVec2dc_) - mvec2dc(BiVec2dc_));
        CHECK(mvec2dc(MVec2dc_ + TriVec2dc_) == mvec2dc(MVec2dc_) + mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(MVec2dc_ - TriVec2dc_) == mvec2dc(MVec2dc_) - mvec2dc(TriVec2dc_));
        CHECK(mvec2dc(MVec2dc_ + PScalar2dc_) ==
              mvec2dc(MVec2dc_) + mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(MVec2dc_ - PScalar2dc_) ==
              mvec2dc(MVec2dc_) - mvec2dc(PScalar2dc_));
        CHECK(mvec2dc(MVec2dc_ + MVec2dc_E_) == mvec2dc(MVec2dc_) + mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(MVec2dc_ - MVec2dc_E_) == mvec2dc(MVec2dc_) - mvec2dc(MVec2dc_E_));
        CHECK(mvec2dc(MVec2dc_ + MVec2dc_U_) == mvec2dc(MVec2dc_) + mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(MVec2dc_ - MVec2dc_U_) == mvec2dc(MVec2dc_) - mvec2dc(MVec2dc_U_));
        CHECK(mvec2dc(MVec2dc_ + MVec2dc_) == mvec2dc(MVec2dc_) + mvec2dc(MVec2dc_));
        CHECK(mvec2dc(MVec2dc_ - MVec2dc_) == mvec2dc(MVec2dc_) - mvec2dc(MVec2dc_));
    }

    TEST_CASE("cga2dc: the un-dual inverts the dual of the same handedness")
    {
        fmt::println("cga2dc: the un-dual inverts the dual of the same handedness");

        auto const s = scalar2dc(1.5);
        auto const v = vec2dc(-1.0, 2.0, -3.0, 4.0);
        auto const B = bivec2dc(1.0, -2.0, 3.0, -4.0, 5.0, -6.0);
        auto const t = trivec2dc(5.0, -6.0, 7.0, -8.0);
        auto const ps = pscalar2dc(-2.5);
        auto const Me = mvec2dc_e(s, B, ps);
        auto const Mu = mvec2dc_u(v, t);
        auto const M = mvec2dc(s, v, B, t, ps);

        // the round trip, for every typed overload and the full multivector
        CHECK(l_undual(l_dual(s)) == s);
        CHECK(r_undual(r_dual(s)) == s);
        CHECK(l_undual(l_dual(v)) == v);
        CHECK(r_undual(r_dual(v)) == v);
        CHECK(l_undual(l_dual(B)) == B);
        CHECK(r_undual(r_dual(B)) == B);
        CHECK(l_undual(l_dual(t)) == t);
        CHECK(r_undual(r_dual(t)) == t);
        CHECK(l_undual(l_dual(ps)) == ps);
        CHECK(r_undual(r_dual(ps)) == ps);
        CHECK(l_undual(l_dual(Me)) == Me);
        CHECK(r_undual(r_dual(Me)) == Me);
        CHECK(l_undual(l_dual(Mu)) == Mu);
        CHECK(r_undual(r_dual(Mu)) == Mu);
        CHECK(l_undual(l_dual(M)) == M);
        CHECK(r_undual(r_dual(M)) == M);

        // the relation behind it: the composition of complements and dual, which
        // with det = -1 equals the NEGATED dual of the opposite handedness
        CHECK(l_undual(M) == r_cmpl(l_dual(r_cmpl(M))));
        CHECK(r_undual(M) == l_cmpl(r_dual(l_cmpl(M))));
        CHECK(l_undual(M) == -r_dual(M));
        CHECK(r_undual(M) == -l_dual(M));

        // falsification: the plain dual of the opposite handedness returns -A, and the
        // un-dual of the other handedness the grade involution
        CHECK(r_dual(l_dual(M)) == -M);
        CHECK(l_dual(r_dual(M)) == -M);
        CHECK(r_undual(l_dual(M)) == gr_inv(M));
        CHECK(r_undual(l_dual(v)) != v);
    }

    TEST_CASE("cga2dc: the wedge and the regressive wedge through each other")
    {
        fmt::println("cga2dc: the wedge and the regressive wedge through each other");

        // on every pair of basis blades, with either complement; the equations are in
        // ga_test_de_morgan.hpp
        auto const c = de_morgan::mismatches<mvec2dc, 4>(
            [](mvec2dc const& x) { return l_cmpl(x); },
            [](mvec2dc const& x) { return r_cmpl(x); },
            [](mvec2dc const& x, mvec2dc const& y) { return wdg(x, y); },
            [](mvec2dc const& x, mvec2dc const& y) { return rwdg(x, y); });
        de_morgan::check_identities(c, 81);

        // falsifier: the right complement on both sides has the wrong sign where the
        // result has an odd grade, on 40 of the 256 pairs
        CHECK(c.meet_one_sided == 40);
        CHECK(c.join_one_sided == 40);
    }

    TEST_CASE("cga2dc: the duals as products with the reverse")
    {
        fmt::println("cga2dc: the duals as products with the reverse");

        // on every basis blade; the equations are in ga_test_dual_products.hpp

        // the dual, with the pseudoscalar
        auto const c = dual_products::mismatches<mvec2dc, 4>(
            mvec2dc(I_2dc), [](mvec2dc const& x) { return l_dual(x); },
            [](mvec2dc const& x) { return r_dual(x); },
            [](mvec2dc const& x) { return rev(x); },
            [](mvec2dc const& x, mvec2dc const& y) { return x * y; });
        dual_products::check_identities(c, 16);
        CHECK(c.no_reverse == 10);
        CHECK(c.wrong_side == 8);

        // the antidual, with the scalar 1
        auto const w = dual_products::mismatches<mvec2dc, 4>(
            mvec2dc(one_2dc), [](mvec2dc const& x) { return l_antidual(x); },
            [](mvec2dc const& x) { return r_antidual(x); },
            [](mvec2dc const& x) { return rrev(x); },
            [](mvec2dc const& x, mvec2dc const& y) { return rgpr(x, y); });
        dual_products::check_identities(w, 16);
        CHECK(w.no_reverse == 10);
        CHECK(w.wrong_side == 8);
    }

    TEST_CASE("cga2dc: the duals link the wedge products and the dot products")
    {
        fmt::println("cga2dc: the duals link the wedge products and the dot products");

        // on every pair of basis blades; the equations are in
        // ga_test_dual_identities.hpp

        // the dual, with the dot product and the pseudoscalar
        auto const c = dual_identities::mismatches<mvec2dc, 4>(
            mvec2dc(I_2dc), [](mvec2dc const& x) { return l_dual(x); },
            [](mvec2dc const& x) { return r_dual(x); },
            [](mvec2dc const& x, mvec2dc const& y) { return wdg(x, y); },
            [](mvec2dc const& x, mvec2dc const& y) { return rwdg(x, y); },
            [](mvec2dc const& x, mvec2dc const& y) { return dot(x, y); });
        dual_identities::check_identities(c, 81, 16);
        CHECK(c.left_dual == 40);
        CHECK(c.first_unequal == 65);
        CHECK(c.second_unequal == 65);

        // the antidual, with the regressive dot product and the scalar 1
        auto const w = dual_identities::mismatches<mvec2dc, 4>(
            mvec2dc(one_2dc), [](mvec2dc const& x) { return l_antidual(x); },
            [](mvec2dc const& x) { return r_antidual(x); },
            [](mvec2dc const& x, mvec2dc const& y) { return rwdg(x, y); },
            [](mvec2dc const& x, mvec2dc const& y) { return wdg(x, y); },
            [](mvec2dc const& x, mvec2dc const& y) { return rdot(x, y); });
        dual_identities::check_identities(w, 81, 16);
        CHECK(w.left_dual == 40);
        CHECK(w.first_unequal == 65);
        CHECK(w.second_unequal == 65);
    }

    // cga2dc for the checks of ga_test_foundations.hpp: the documented basis and the
    // metric of its vectors, and the operations on the full multivector
    struct cga2dc_algebra {

        using M = mvec2dc;
        static constexpr std::size_t n = 4;
        static constexpr int det = -1;
        static constexpr std::array<std::string_view, 16> names{
            "",   "1",  "2",  "3",   "4",   "31",  "32",  "12",
            "14", "24", "34", "314", "324", "124", "321", "1234"};
        // e3 and e4 square to zero, e3 . e4 = -1
        static constexpr int g(int i, int j)
        {
            return i < 2 ? (i == j ? 1 : 0) : (i + j == 5 && i != j ? -1 : 0);
        }

        static std::array<M, 16> constants()
        {
            return {M(one_2dc),  M(e1_2dc),   M(e2_2dc),   M(e3_2dc),
                    M(e4_2dc),   M(e31_2dc),  M(e32_2dc),  M(e12_2dc),
                    M(e14_2dc),  M(e24_2dc),  M(e34_2dc),  M(e314_2dc),
                    M(e324_2dc), M(e124_2dc), M(e321_2dc), M(I_2dc)};
        }
        static M parts()
        {
            return mvec2dc(scalar2dc(1.0), vec2dc(2.0, 3.0, 4.0, 5.0),
                           bivec2dc(6.0, 7.0, 8.0, 9.0, 10.0, 11.0),
                           trivec2dc(12.0, 13.0, 14.0, 15.0), pscalar2dc(16.0));
        }
        static auto graded()
        {
            return std::tuple(scalar2dc(3.0), vec2dc(2.0, -5.0, 7.0, 3.0),
                              bivec2dc(4.0, 3.0, -2.0, 5.0, -1.0, 6.0),
                              trivec2dc(-3.0, 2.0, 5.0, 7.0), pscalar2dc(-4.0));
        }
        static auto G() { return cga2dc_metric_view(); }
        static constexpr auto vec_g() { return cga2dc_vec_metric_view(); }
        static auto rG() { return cga2dc_rmetric_view(); }
        static M one() { return M(one_2dc); }
        static M I() { return M(I_2dc); }

        static M lc(M const& u) { return M(cga::l_cmpl(u)); }
        static M rc(M const& u) { return M(cga::r_cmpl(u)); }
        static M ld(M const& u) { return M(cga::l_dual(u)); }
        static M rd(M const& u) { return M(cga::r_dual(u)); }
        static M lwd(M const& u) { return M(cga::l_antidual(u)); }
        static M rwd(M const& u) { return M(cga::r_antidual(u)); }
        static M gi(M const& u) { return M(cga::gr_inv(u)); }
        static M rev(M const& u) { return M(cga::rev(u)); }
        static M conj(M const& u) { return M(cga::conj(u)); }
        static M rrev(M const& u) { return M(cga::rrev(u)); }

        static M w(M const& a, M const& b) { return M(cga::wdg(a, b)); }
        static M rw(M const& a, M const& b) { return M(cga::rwdg(a, b)); }
        static M dot(M const& a, M const& b) { return M(cga::dot(a, b)); }
        static M rdot(M const& a, M const& b) { return M(cga::rdot(a, b)); }
        static M rgp(M const& a, M const& b) { return M(cga::rgpr(a, b)); }
        static M gp(M const& a, M const& b) { return M(a * b); }
        static M lcon(M const& a, M const& b) { return M(a << b); }
        static M rcon(M const& b, M const& a) { return M(b >> a); }

        // the typed overloads, where a pair of types has one
        static constexpr auto twdg1 = [](auto const& a, auto const& b)
            requires requires { cga::twdg1(a, b); }
        { return M(cga::twdg1(a, b)); };
        static constexpr auto rtwdg1 = [](auto const& a, auto const& b)
            requires requires { cga::rtwdg1(a, b); }
        { return M(cga::rtwdg1(a, b)); };
    };

    TEST_CASE("cga2dc: the basis blades, their order and their squares")
    {
        fmt::println("cga2dc: the basis blades, their order and their squares");

        foundations::check_basis<cga2dc_algebra>(-1);
    }

    TEST_CASE("cga2dc: the complements on every basis blade")
    {
        fmt::println("cga2dc: the complements on every basis blade");

        foundations::check_complements<cga2dc_algebra>();
    }

    TEST_CASE("cga2dc: the extended metric is built from the vectors' metric")
    {
        fmt::println("cga2dc: the extended metric is built from the vectors' metric");

        foundations::check_metric<cga2dc_algebra>();
    }

    TEST_CASE("cga2dc: a dual is the complement of the metric's image")
    {
        fmt::println("cga2dc: a dual is the complement of the metric's image");

        foundations::check_duals<cga2dc_algebra>();
    }

    TEST_CASE("cga2dc: the reverses on every basis blade")
    {
        fmt::println("cga2dc: the reverses on every basis blade");

        foundations::check_reverses<cga2dc_algebra>();
    }

    TEST_CASE("cga2dc: the products on every pair of basis blades")
    {
        fmt::println("cga2dc: the products on every pair of basis blades");

        foundations::check_products<cga2dc_algebra>();
        foundations::check_contractions<cga2dc_algebra>();
    }

    TEST_CASE("cga2dc: the transwedge products of every order")
    {
        fmt::println("cga2dc: the transwedge products of every order");

        foundations::check_transwedge<cga2dc_algebra>();
    }

    TEST_CASE("cga2dc: the objects from a center and a radius")
    {
        fmt::println("cga2dc: the objects from a center and a radius");

        // center (3, -2) and radius 2: p^2 = 13
        auto const embedded = point2dc(3.0, -2.0);
        CHECK(embedded == vec2dc(3.0, -2.0, 1.0, 6.5));
        CHECK(embedded * embedded == mvec2dc_e(scalar2dc(0.0)));
        CHECK(point2dc(0.0, 0.0) == e3_2dc);
        CHECK(round_point2dc(3.0, -2.0, 2.0) == vec2dc(3.0, -2.0, 1.0, 8.5));

        // the circle is the dual of the vector with -r^2 in the place of r^2
        auto const C = circle2dc(3.0, -2.0, 2.0);
        CHECK(C == trivec2dc(-2.0, -3.0, -4.5, -1.0));
        CHECK(C == r_dual(vec2dc(3.0, -2.0, 1.0, 4.5)));
        for (auto const& on : {point2dc(5.0, -2.0), point2dc(3.0, 0.0)}) {
            CHECK(wdg(on, C) == pscalar2dc(0.0));
        }
        CHECK(wdg(embedded, C) != pscalar2dc(0.0));

        // the flat point is the projective point joined to infinity
        CHECK(flat_point2dc(3.0, -2.0) == bivec2dc(0.0, 0.0, 0.0, 3.0, -2.0, 1.0));
        CHECK(flat_point2dc(3.0, -2.0) == wdg(vec2dc(3.0, -2.0, 1.0, 0.0), e4_2dc));

        // of a dipole's components the first three are the line through its two points,
        // with the coefficients that line has in pga2dp
        auto const D = wdg(point2dc(1.0, 2.0), point2dc(4.0, -3.0));
        CHECK(D.vx == 3.0);
        CHECK(D.vy == -5.0);
        CHECK(D.vz == -11.0);

        // the product of the origin and infinity has two parts
        CHECK(e3_2dc * e4_2dc == mvec2dc_e(scalar2dc(-1.0), e34_2dc, pscalar2dc(0.0)));
    }

    TEST_CASE("cga2dc: the four parts by the basis blades")
    {
        fmt::println("cga2dc: the four parts by the basis blades");

        // a component is flat when its blade contains the point at infinity e4 and
        // belongs to the weight when it contains the origin e3
        using A = cga2dc_algebra;
        using M = mvec2dc;
        auto const part = [](M const& u, bool infinity, bool origin) {
            auto c = foundations::coefficients<A>(u);
            for (std::size_t i = 0; i < c.size(); ++i) {
                if (A::names[i].contains('4') != infinity ||
                    A::names[i].contains('3') != origin)
                    c[i] = value_t(0.0);
            }
            return std::bit_cast<M>(c);
        };
        auto const check = [&part](auto const& t) {
            M const u(t);
            CHECK(M(round_bulk(t)) == part(u, false, false));
            CHECK(M(round_weight(t)) == part(u, false, true));
            CHECK(M(flat_bulk(t)) == part(u, true, false));
            CHECK(M(flat_weight(t)) == part(u, true, true));
        };
        std::apply(
            [&check](auto const&, auto const&... t) {
                auto const graded = [&check]([[maybe_unused]] auto const& x) {
                    if constexpr (requires { round_bulk(x); }) check(x);
                };
                (graded(t), ...);
            },
            A::graded());
    }

} // TEST_SUITE("CGA 2dc Tests")
