// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <type_traits>
#include <vector>

#include "doctest/doctest.h"

#include "ga/ga_pga.hpp"

#include "ga_test_arith_check.hpp"
#include "ga_test_crosscheck.hpp" // xcheck::rng, rnd
#include "ga_test_equivariance.hpp"
#include "ga_test_matrix_views.hpp"
#include "ga_test_op_count.hpp"
#include "ga_test_sandwich_forms.hpp"
#include "ga_test_tolerance.hpp" // scaled_tol, per_precision, value_t_is_double
#include "ga_test_transwedge.hpp"

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)

/////////////////////////////////////////////////////////////////////////////////////////
// PGA contracts: the arithmetic of every value type (dual numbers included), the scalar
// type's operators, and the operations of ga_pga{2,3}dp_ops*.hpp that the topical tests
// did not reach -- each pinned against an independently known answer or a documented
// identity
/////////////////////////////////////////////////////////////////////////////////////////

// what the overloads for a matrix in foreign memory accept, asked of the compiler
template <typename View>
concept motor_from_view = requires(View const v) { get_motor_from_matrix(v); };

TEST_SUITE("PGA contracts")
{
    TEST_CASE("pga2dp / pga3dp: arithmetic contract of every value type")
    {
        arith_check::check<scalar2dp>("scalar2dp");
        arith_check::check<vec2dp>("vec2dp");
        arith_check::check<bivec2dp>("bivec2dp");
        arith_check::check<pscalar2dp>("pscalar2dp");
        arith_check::check<mvec2dp_e>("mvec2dp_e");
        arith_check::check<mvec2dp_u>("mvec2dp_u");
        arith_check::check<mvec2dp>("mvec2dp");
        arith_check::check<dualnum2dp>("dualnum2dp");

        arith_check::check<scalar3dp>("scalar3dp");
        arith_check::check<vec3dp>("vec3dp");
        arith_check::check<bivec3dp>("bivec3dp");
        arith_check::check<trivec3dp>("trivec3dp");
        arith_check::check<pscalar3dp>("pscalar3dp");
        arith_check::check<mvec3dp_e>("mvec3dp_e");
        arith_check::check<mvec3dp_u>("mvec3dp_u");
        arith_check::check<mvec3dp>("mvec3dp");
        arith_check::check<dualnum3dp>("dualnum3dp");
    }

    TEST_CASE("Scalar_t: comparisons and arithmetic with raw numbers")
    {
        scalar2dp const s(2.5);

        // a Scalar_t orders against a raw number from either side
        CHECK(s < 3.0);
        CHECK(s <= 2.5);
        CHECK(s > 2.0);
        CHECK(s >= 2.5);
        CHECK_FALSE(s < 2.5);
        CHECK(2.0 < s);
        CHECK(2.5 <= s);
        CHECK(3.0 > s);
        CHECK(2.5 >= s);
        CHECK(3.0 != s);
        CHECK_FALSE(2.5 != s);

        // ... and between two Scalar_t
        CHECK(scalar2dp(1.0) < s);
        CHECK(scalar2dp(2.5) <= s);
        CHECK(scalar2dp(3.0) > s);
        CHECK(scalar2dp(2.5) >= s);

        // raw numbers add and subtract from either side, keeping the scalar's type
        CHECK(s + 1.0 == scalar2dp(3.5));
        CHECK(1.0 + s == scalar2dp(3.5));
        CHECK(s - 1.0 == scalar2dp(1.5));
        CHECK(1.0 - s == scalar2dp(-1.5));

        // abs and sqrt accept the raw type and the Scalar_t alike
        CHECK(hd::ga::abs(-2.5) == 2.5);
        CHECK(hd::ga::abs(scalar2dp(-2.5)) == 2.5);
        CHECK(hd::ga::sqrt(6.25) == 2.5);
        CHECK(hd::ga::sqrt(scalar2dp(6.25)) == 2.5);
    }

    TEST_CASE("pga2dp / pga3dp: a dual number sums grade by grade")
    {
        // every +/- involving a dual number is the sum of the operands' grade parts --
        // pinned by lifting both sides into the full multivector (a dual number lifts
        // through its two grades)
        auto const lift2 = [](dualnum2dp const& d) {
            return mvec2dp(scalar2dp(gr0(d))) + mvec2dp(pscalar2dp(gr3(d)));
        };
        scalar2dp const s2(1.5);
        pscalar2dp const p2(-2.0);
        dualnum2dp const d2(0.5, 3.0);
        vec2dp const v2(1.0, -1.0, 2.0);
        bivec2dp const b2(0.25, 0.5, -0.75);
        mvec2dp_e const e2(1.0, 2.0, 3.0, 4.0);
        mvec2dp_u const u2(-1.0, 0.5, 2.0, -3.0);
        mvec2dp const m2(1, 2, 3, 4, 5, 6, 7, 8);

        CHECK(s2 + p2 == dualnum2dp(1.5, -2.0));
        CHECK(p2 + s2 == dualnum2dp(1.5, -2.0));
        CHECK(s2 - p2 == dualnum2dp(1.5, 2.0));
        CHECK(p2 - s2 == dualnum2dp(-1.5, -2.0));
        CHECK(s2 + d2 == dualnum2dp(2.0, 3.0));
        CHECK(d2 + s2 == dualnum2dp(2.0, 3.0));
        CHECK(s2 - d2 == dualnum2dp(1.0, -3.0));
        CHECK(d2 - s2 == dualnum2dp(-1.0, 3.0));
        CHECK(p2 + d2 == dualnum2dp(0.5, 1.0));
        CHECK(d2 + p2 == dualnum2dp(0.5, 1.0));
        CHECK(p2 - d2 == dualnum2dp(-0.5, -5.0));
        CHECK(d2 - p2 == dualnum2dp(0.5, 5.0));

        CHECK(d2 + v2 == lift2(d2) + mvec2dp(v2));
        CHECK(v2 + d2 == lift2(d2) + mvec2dp(v2));
        CHECK(d2 - v2 == lift2(d2) - mvec2dp(v2));
        CHECK(v2 - d2 == mvec2dp(v2) - lift2(d2));
        CHECK(d2 + b2 == lift2(d2) + mvec2dp(b2));
        CHECK(b2 + d2 == lift2(d2) + mvec2dp(b2));
        CHECK(d2 - b2 == lift2(d2) - mvec2dp(b2));
        CHECK(b2 - d2 == mvec2dp(b2) - lift2(d2));
        CHECK(d2 + e2 == lift2(d2) + mvec2dp(e2));
        CHECK(e2 + d2 == lift2(d2) + mvec2dp(e2));
        CHECK(d2 - e2 == lift2(d2) - mvec2dp(e2));
        CHECK(e2 - d2 == mvec2dp(e2) - lift2(d2));
        CHECK(d2 + u2 == lift2(d2) + mvec2dp(u2));
        CHECK(u2 + d2 == lift2(d2) + mvec2dp(u2));
        CHECK(d2 - u2 == lift2(d2) - mvec2dp(u2));
        CHECK(u2 - d2 == mvec2dp(u2) - lift2(d2));
        CHECK(d2 + m2 == lift2(d2) + m2);
        CHECK(m2 + d2 == lift2(d2) + m2);
        CHECK(d2 - m2 == lift2(d2) - m2);
        CHECK(m2 - d2 == m2 - lift2(d2));

        auto const lift3 = [](dualnum3dp const& d) {
            return mvec3dp(scalar3dp(gr0(d))) + mvec3dp(pscalar3dp(gr4(d)));
        };
        scalar3dp const s3(1.5);
        pscalar3dp const p3(-2.0);
        dualnum3dp const d3(0.5, 3.0);
        vec3dp const v3(1.0, -1.0, 2.0, 0.5);
        bivec3dp const b3(0.25, 0.5, -0.75, 1.0, 2.0, -1.0);
        trivec3dp const t3(2.0, 0.0, -1.0, 3.0);
        mvec3dp_e const e3(1, 2, 3, 4, 5, 6, 7, 8);
        mvec3dp const m3(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16);

        CHECK(s3 + p3 == dualnum3dp(1.5, -2.0));
        CHECK(p3 + s3 == dualnum3dp(1.5, -2.0));
        CHECK(s3 - p3 == dualnum3dp(1.5, 2.0));
        CHECK(p3 - s3 == dualnum3dp(-1.5, -2.0));
        CHECK(s3 + d3 == dualnum3dp(2.0, 3.0));
        CHECK(d3 + s3 == dualnum3dp(2.0, 3.0));
        CHECK(s3 - d3 == dualnum3dp(1.0, -3.0));
        CHECK(d3 - s3 == dualnum3dp(-1.0, 3.0));
        CHECK(p3 + d3 == dualnum3dp(0.5, 1.0));
        CHECK(d3 + p3 == dualnum3dp(0.5, 1.0));
        CHECK(p3 - d3 == dualnum3dp(-0.5, -5.0));
        CHECK(d3 - p3 == dualnum3dp(0.5, 5.0));

        // in 3dp a dual number is even: with a bivector or an even multivector it stays
        // even, with an odd part it needs the full multivector
        CHECK(mvec3dp(d3 + b3) == lift3(d3) + mvec3dp(b3));
        CHECK(mvec3dp(b3 + d3) == lift3(d3) + mvec3dp(b3));
        CHECK(mvec3dp(d3 - b3) == lift3(d3) - mvec3dp(b3));
        CHECK(mvec3dp(b3 - d3) == mvec3dp(b3) - lift3(d3));
        CHECK(mvec3dp(d3 + e3) == lift3(d3) + mvec3dp(e3));
        CHECK(mvec3dp(e3 + d3) == lift3(d3) + mvec3dp(e3));
        CHECK(mvec3dp(d3 - e3) == lift3(d3) - mvec3dp(e3));
        CHECK(mvec3dp(e3 - d3) == mvec3dp(e3) - lift3(d3));
        CHECK(d3 + v3 == lift3(d3) + mvec3dp(v3));
        CHECK(v3 + d3 == lift3(d3) + mvec3dp(v3));
        CHECK(d3 - v3 == lift3(d3) - mvec3dp(v3));
        CHECK(v3 - d3 == mvec3dp(v3) - lift3(d3));
        CHECK(d3 + t3 == lift3(d3) + mvec3dp(t3));
        CHECK(t3 + d3 == lift3(d3) + mvec3dp(t3));
        CHECK(d3 - t3 == lift3(d3) - mvec3dp(t3));
        CHECK(t3 - d3 == mvec3dp(t3) - lift3(d3));
        mvec3dp_u const u3(1, -2, 3, -4, 5, -6, 7, -8);
        CHECK(d3 + u3 == lift3(d3) + mvec3dp(u3));
        CHECK(u3 + d3 == lift3(d3) + mvec3dp(u3));
        CHECK(d3 - u3 == lift3(d3) - mvec3dp(u3));
        CHECK(u3 - d3 == mvec3dp(u3) - lift3(d3));
        CHECK(d3 + m3 == lift3(d3) + m3);
        CHECK(m3 + d3 == lift3(d3) + m3);
        CHECK(d3 - m3 == lift3(d3) - m3);
        CHECK(m3 - d3 == m3 - lift3(d3));
    }

    TEST_CASE("pga2dp / pga3dp: a dual number is built from (scalar, pseudoscalar) only")
    {
        // the right parts in the right order construct it ...
        static_assert(std::is_constructible_v<dualnum2dp, scalar2dp, pscalar2dp>);
        static_assert(std::is_constructible_v<dualnum3dp, scalar3dp, pscalar3dp>);
        CHECK(dualnum2dp(scalar2dp(1.0), pscalar2dp(2.0)) == dualnum2dp(1.0, 2.0));
        CHECK(dualnum3dp(scalar3dp(1.0), pscalar3dp(2.0)) == dualnum3dp(1.0, 2.0));
        // ... while swapped parts, or parts of another algebra, do not compile (they
        // used to, silently: the swapped call put the pseudoscalar into the scalar slot)
        static_assert(!std::is_constructible_v<dualnum2dp, pscalar2dp, scalar2dp>);
        static_assert(!std::is_constructible_v<dualnum3dp, pscalar3dp, scalar3dp>);
        static_assert(!std::is_constructible_v<dualnum2dp, scalar3dp, pscalar3dp>);
        static_assert(!std::is_constructible_v<dualnum3dp, scalar2dp, pscalar2dp>);
    }

    TEST_CASE("pga2dp / pga3dp: the angle between two vectors lies in [0, pi]")
    {
        // unsigned: never negative, the same in both argument orders, pi when
        // antiparallel
        CHECK(angle(vec2dp(1.0, 0.0, 0.0), vec2dp(-1.0, 0.0, 0.0)) ==
              doctest::Approx(pi));
        CHECK(angle(vec2dp(0.0, 1.0, 0.0), vec2dp(1.0, 0.0, 0.0)) ==
              doctest::Approx(pi / 2));
        CHECK(angle(vec2dp(1.0, 0.0, 0.0), vec2dp(0.0, 1.0, 0.0)) ==
              doctest::Approx(pi / 2));
        CHECK(angle(vec3dp(1.0, 0.0, 0.0, 0.0), vec3dp(-1.0, 0.0, 0.0, 0.0)) ==
              doctest::Approx(pi));
        CHECK(angle(vec3dp(0.0, 1.0, 0.0, 0.0), vec3dp(1.0, 0.0, 0.0, 0.0)) ==
              doctest::Approx(pi / 2));
    }

    TEST_CASE("pga2dp / pga3dp: an angle is read to rounding at every size")
    {
        // Two directions in a plane in general position, t apart, of lengths 3 and 0.2.
        // At t = sqrt(eps) / 10 the cosine rounds to 1: read off the cosine alone the
        // angle was 0 or some 1e-8, and lost digits like eps / t above that (the forms
        // before 2026-12-24, kept here as the falsifier). Every error is absolute.
        value_t const eps1 = std::numeric_limits<value_t>::epsilon();
        value_t const tiny = value_t(0.1) * std::sqrt(eps1);
        value_t const tol = value_t(8.0) * eps1;
        auto const acos_form = [](value_t c) {
            return std::acos(std::clamp(c, value_t(-1.0), value_t(1.0)));
        };
        auto const R = ega::get_rotor(bivec3d{0.3, -0.5, 0.8}, value_t(1.1));
        vec3d const f1 = ega::rotate(vec3d{1.0, 0.0, 0.0}, R),
                    f2 = ega::rotate(vec3d{0.0, 1.0, 0.0}, R);
        value_t const a0 = 0.3;
        for (value_t const t : {tiny, value_t(1.0e-3), value_t(0.7), value_t(pi / 2.0),
                                value_t(2.5), value_t(pi) - tiny}) {
            CAPTURE(t);
            vec3d const u = value_t(3.0) * f1;
            vec3d const v = value_t(0.2) * (std::cos(t) * f1 + std::sin(t) * f2);
            // directions; a point's weight does not enter
            CHECK(std::abs(angle(vec3dp(u, 0.0), vec3dp(v, 0.0)) - t) < tol);
            CHECK(std::abs(angle(vec3dp(u, 2.0), vec3dp(v, 0.0)) - t) < tol);
            // lines through different points, and planes with those normals
            auto const l1 = wdg(vec3dp{1.0, 2.0, 0.5, 1.0}, vec3dp(u, 0.0));
            auto const l2 = wdg(vec3dp{-1.0, 0.0, 2.0, 1.0}, vec3dp(v, 0.0));
            CHECK(std::abs(angle(l1, l2) - t) < tol);
            CHECK(std::abs(angle(trivec3dp{u.x, u.y, u.z, 0.7},
                                 trivec3dp{v.x, v.y, v.z, -1.5}) -
                           t) < tol);
            // the plane: directions and lines
            vec2dp const p{std::cos(a0), std::sin(a0), 0.0};
            vec2dp const q{value_t(0.2) * std::cos(a0 + t),
                           value_t(0.2) * std::sin(a0 + t), 0.0};
            CHECK(std::abs(angle(p, q) - t) < tol);
            CHECK(std::abs(angle(wdg(vec2dp{1.0, 2.0, 1.0}, p),
                                 wdg(vec2dp{-1.0, 0.5, 1.0}, q)) -
                           t) < tol);
        }
        for (value_t const t : {tiny, value_t(pi) - tiny}) {
            vec3d const v = std::cos(t) * f1 + std::sin(t) * f2;
            CHECK(std::abs(
                      acos_form(value_t(ega::dot(f1, v)) / (ega::nrm(f1) * ega::nrm(v))) -
                      t) > value_t(10.0) * tol);
        }
    }

    TEST_CASE("pga3dp: the angle between a line and a plane is signed, in [-pi/2, pi/2]")
    {
        // 0 in the plane, +pi/2 along its normal, -pi/2 against it; the same in both
        // argument orders; reversing the line or the plane flips the sign
        value_t const a = deg2rad(30.0);
        trivec3dp const pl(0.0, 0.0, 1.0, -3.0); // z == 3, normal +z
        vec3dp const u(std::cos(a), 0.0, std::sin(a), 0.0);
        bivec3dp const L = wdg(vec3dp(1.0, 2.0, 5.0, 1.0), u); // above the plane
        CHECK(angle(L, pl) == doctest::Approx(a));
        CHECK(angle(pl, L) == doctest::Approx(a));
        CHECK(angle(-L, pl) == doctest::Approx(-a));
        CHECK(angle(pl, -L) == doctest::Approx(-a));
        CHECK(angle(L, -pl) == doctest::Approx(-a));
        CHECK(angle(wdg(O_3dp, e3_3dp), pl) == doctest::Approx(pi / 2));
        CHECK(angle(wdg(O_3dp, -e3_3dp), pl) == doctest::Approx(-pi / 2));
        CHECK(angle(wdg(O_3dp, e1_3dp), pl) == doctest::Approx(0.0));

        // only directions enter: the same direction below the plane gives the same
        // angle, and the weights of line and plane divide out
        CHECK(angle(wdg(vec3dp(-4.0, 0.5, -2.0, 1.0), u), pl) == doctest::Approx(a));
        CHECK(angle(7.0 * L, 0.5 * pl) == doctest::Approx(a));

        // pi/2 minus the angle between the line's direction and the plane's normal
        bivec3dp const L2 =
            wdg(vec3dp(0.3, -1.2, 0.7, 1.0), vec3dp(-0.4, 1.3, -0.9, 0.0));
        trivec3dp const pl2(0.6, -0.2, 0.8, 1.5);
        // (both lifted back as ideal vectors, i.e. directions)
        vec3dp const n2(to_vec3d(pl2), 0.0);
        CHECK(angle(L2, pl2) ==
              doctest::Approx(pi / 2 - angle(vec3dp(to_vec3d(L2), 0.0), n2)));
        CHECK(angle(-L2, pl2) ==
              doctest::Approx(pi / 2 - angle(vec3dp(to_vec3d(-L2), 0.0), n2)));
    }

    TEST_CASE("pga2dp / pga3dp: the regressive grade complements the grade")
    {
        // rgr(x) = n - gr(x): the grade of the complement
        CHECK(rgr(scalar2dp{}) == 3);
        CHECK(rgr(vec2dp{}) == 2);
        CHECK(rgr(bivec2dp{}) == 1);
        CHECK(rgr(pscalar2dp{}) == 0);
        CHECK(rgr(scalar3dp{}) == 4);
        CHECK(rgr(vec3dp{}) == 3);
        CHECK(rgr(bivec3dp{}) == 2);
        CHECK(rgr(trivec3dp{}) == 1);
        CHECK(rgr(pscalar3dp{}) == 0);
        CHECK(gr(bivec3dp{}) + rgr(bivec3dp{}) == 4);
    }

    TEST_CASE("pga2dp / pga3dp: the exported metric arrays are the live dot and rdot")
    {
        // G[i, j] == dot(e_i, e_j) and Gr[i, j] == rdot(e_i, e_j) over every pair of
        // basis blades (in the order the arrays document), each blade the full
        // multivector with a single unit coefficient
        auto check = [](auto zero, auto G, auto Gr) {
            using M = decltype(zero);
            constexpr size_t n = sizeof(M) / sizeof(value_t);
            auto blade = [](size_t i) {
                std::array<value_t, n> c{};
                c[i] = 1.0;
                return std::bit_cast<M>(c);
            };
            for (size_t i = 0; i < n; ++i) {
                for (size_t j = 0; j < n; ++j) {
                    CHECK(value_t(dot(blade(i), blade(j))) == G[i, j]);
                    CHECK(value_t(rdot(blade(i), blade(j))) == Gr[i, j]);
                }
            }
        };
        check(mvec2dp{}, pga2dp_metric_view(), pga2dp_rmetric_view());
        check(mvec3dp{}, pga3dp_metric_view(), pga3dp_rmetric_view());
    }

    TEST_CASE("pga2dp: a Euclidean vector lifts with its third component")
    {
        // the EGA -> PGA lift: vec2dp(v, 1) is the point at v, vec2dp(v, 0) the direction
        CHECK(vec2dp(vec2d(1.5, -2.0), 1.0) == vec2dp(1.5, -2.0, 1.0));
        CHECK(vec2dp(vec2d(1.5, -2.0), 0.0) == vec2dp(1.5, -2.0, 0.0));
    }

    TEST_CASE("pga3dp: the geometric objects' constructors")
    {
        // a Euclidean point lifts with w = 1, from a Point3d or straight from a vec3d
        CHECK(point3d(vec3d(1.0, 2.0, 3.0)) == point3d(1.0, 2.0, 3.0));
        CHECK(point3dp(point3d(1.0, 2.0, 3.0)) == vec3dp(1.0, 2.0, 3.0, 1.0));
        CHECK(point3dp(vec3d(1.0, 2.0, 3.0)) == vec3dp(1.0, 2.0, 3.0, 1.0));

        // a line from its direction and moment is the bivector of those parts, and it is
        // a line: the moment is perpendicular to the direction
        vec3d const dir(0.0, 0.0, 1.0);
        bivec3d const mom = hd::ga::ega::wdg(vec3d(1.0, 2.0, 0.0), dir); // via (1, 2, *)
        line3d const L(dir, mom);
        CHECK(L == bivec3dp(dir, mom));
        CHECK(is_congruent(L,
                           join(vec3dp(1.0, 2.0, 0.0, 1.0), vec3dp(1.0, 2.0, 5.0, 1.0))));

        // a plane from a line and a point off it is their join
        plane3d const P(L, point3d(4.0, 2.0, 0.0));
        CHECK(P == join(L, vec3dp(4.0, 2.0, 0.0, 1.0)));
        CHECK(is_congruent(P, trivec3dp(0.0, 1.0, 0.0, -2.0))); // the plane y = 2
    }

    TEST_CASE("pga2dp / pga3dp: att is the meet with the horizon, for every overload")
    {
        // documented: att(u) = rwdg(u, H) with H the horizon
        vec2dp const v2(1.0, 2.0, 3.0);
        CHECK(att(v2) == rwdg(v2, H_2dp));
        CHECK(att(point2dp(v2)) == rwdg(v2, H_2dp));
        CHECK(att(bivec2dp(1.0, 2.0, 3.0)) == rwdg(bivec2dp(1.0, 2.0, 3.0), H_2dp));
        CHECK(att(line2d(1.0, 2.0, 3.0)) == rwdg(bivec2dp(1.0, 2.0, 3.0), H_2dp));
        CHECK(att(pscalar2dp(2.0)) == rwdg(pscalar2dp(2.0), H_2dp));

        vec3dp const v3(1.0, 2.0, 3.0, 4.0);
        CHECK(att(v3) == rwdg(v3, H_3dp));
        CHECK(att(point3dp(v3)) == rwdg(v3, H_3dp));
        bivec3dp const b3(1.0, 2.0, 3.0, 4.0, 5.0, 6.0);
        CHECK(att(b3) == rwdg(b3, H_3dp));
        trivec3dp const t3(1.0, 2.0, 3.0, 4.0);
        CHECK(att(t3) == rwdg(t3, H_3dp));
        CHECK(att(plane3d(t3)) == rwdg(t3, H_3dp));
        CHECK(att(pscalar3dp(2.0)) == rwdg(pscalar3dp(2.0), H_3dp));
    }

    TEST_CASE("pga2dp / pga3dp: a plane or a line from its normal, and the normal back")
    {
        fmt::println("pga2dp / pga3dp: a plane or a line from its normal, and the normal "
                     "back");

        // known answers: the plane z = 2, and the line y = 2, whose normal e2 makes it
        // run towards -x (a line's normal lies to the right of its direction)
        CHECK(plane_from_normal(e3_3dp, vec3dp(0.0, 0.0, 2.0, 1.0)) ==
              trivec3dp(0.0, 0.0, 1.0, -2.0));
        CHECK(plane_from_normal(e3_3dp) == trivec3dp(0.0, 0.0, 1.0, 0.0));
        CHECK(normal_from_plane(trivec3dp(0.0, 0.0, 1.0, -2.0)) == e3_3dp);
        CHECK(sup(trivec3dp(0.0, 0.0, 1.0, -2.0)) == vec3dp(0.0, 0.0, 2.0, 1.0));
        CHECK(line_from_normal(e2_2dp, vec2dp(0.0, 2.0, 1.0)) ==
              bivec2dp(-1.0, 0.0, 2.0));
        CHECK(line_from_normal(e2_2dp) == bivec2dp(-1.0, 0.0, 0.0));
        CHECK(normal_from_line(bivec2dp(-1.0, 0.0, 2.0)) == e2_2dp);
        CHECK(normal_from_line(bivec2dp(1.0, 0.0, -2.0)) == value_t(-1.0) * e2_2dp);
        CHECK(sup(bivec2dp(-1.0, 0.0, 2.0)) == vec2dp(0.0, 2.0, 1.0));

        // (nx, ny, nz) of any length, a point (px, py, pz) of any weight
        for (auto const& [nx, ny, nz, px, py, pz] :
             {std::array{2.0, -1.0, 2.0, 0.5, 1.5, -0.7},
              std::array{-0.3, 0.4, 0.1, 3.0, -2.0, 1.0},
              std::array{0.0, -5.0, 0.0, -1.2, 0.8, 2.5},
              std::array{1.0e-3, 2.0e-3, -4.0e-3, 0.0, 0.0, 0.0}}) {
            CAPTURE(nx);
            {
                vec3dp const n(nx, ny, nz, 0.0);
                vec3dp const P(px, py, pz, 1.0);
                vec3dp const nu =
                    value_t(1.0 / std::sqrt(nx * nx + ny * ny + nz * nz)) * n;
                value_t const h = nu.x * P.x + nu.y * P.y + nu.z * P.z;
                trivec3dp const t = plane_from_normal(n, P);
                // the unit normal's components and the negated distance from the origin
                CHECK(is_close(t, trivec3dp(nu.x, nu.y, nu.z, -h)));
                CHECK(
                    is_close(plane_from_normal(value_t(7.0) * n, value_t(-2.5) * P), t));
                CHECK(std::abs(double(wdg(P, t))) < scaled_tol(1.0e-14));
                // one step along the normal is one unit on the positive side
                CHECK(double(wdg(P + nu, t)) == doctest::Approx(1.0));
                // the normal back, from a plane of any positive weight; the negated plane
                // has the negated normal
                CHECK(is_close(normal_from_plane(value_t(3.0) * t), nu));
                CHECK(is_close(normal_from_plane(value_t(-3.0) * t), value_t(-1.0) * nu));
                // the point nearest to the origin lies at the distance h along the
                // normal, and with the normal it gives the plane back
                CHECK(is_close(sup(t), vec3dp(h * nu.x, h * nu.y, h * nu.z, 1.0)));
                CHECK(is_close(plane_from_normal(normal_from_plane(t), sup(t)), t));
                // a motion carries the plane and its normal alike
                auto const M = rgpr(
                    get_motor(vec3dp(0.4, -1.1, 0.3, 0.0)),
                    get_motor(wdg(vec3dp(1.0, 2.0, 0.0, 1.0), e3_3dp), value_t(0.8)));
                CHECK(is_close(normal_from_plane(move3dp(t, M)), move3dp(nu, M)));
                // the right weight dual, the likely slip, is the negated normal
                CHECK(is_close(r_weight_dual(t), value_t(-1.0) * nu));
                // Euclidean arguments, alone and beside a projective one: the normal is
                // read as a direction, the point as a point
                vec3d const ne(nx, ny, nz);
                vec3d const Pe(px, py, pz);
                CHECK(plane_from_normal(ne, Pe) == t);
                CHECK(plane_from_normal(n, Pe) == t);
                CHECK(plane_from_normal(ne, P) == t);
                CHECK(plane_from_normal(vector3d(ne), point3d(Pe)) == t);
                CHECK(plane_from_normal(n, point3d(Pe)) == t);
                CHECK(plane_from_normal(vector3d(ne), point3dp(P)) == t);
                CHECK(plane_from_normal(ne) == plane_from_normal(n));
                CHECK(is_close(vec3dp(to_vec3d(normal_from_plane(t)), 0.0), nu));
            }
            {
                vec2dp const n(nx, ny, 0.0);
                vec2dp const P(px, py, 1.0);
                vec2dp const nu = value_t(1.0 / std::sqrt(nx * nx + ny * ny)) * n;
                value_t const h = nu.x * P.x + nu.y * P.y;
                bivec2dp const l = line_from_normal(n, P);
                CHECK(is_close(l, bivec2dp(-nu.y, nu.x, h)));
                CHECK(is_close(line_from_normal(value_t(7.0) * n, value_t(-2.5) * P), l));
                CHECK(std::abs(double(wdg(P, l))) < scaled_tol(1.0e-14));
                CHECK(double(wdg(P + nu, l)) == doctest::Approx(1.0));
                CHECK(is_close(normal_from_line(value_t(3.0) * l), nu));
                CHECK(is_close(normal_from_line(value_t(-3.0) * l), value_t(-1.0) * nu));
                CHECK(is_close(sup(l), vec2dp(h * nu.x, h * nu.y, 1.0)));
                CHECK(is_close(line_from_normal(normal_from_line(l), sup(l)), l));
                auto const M = rgpr(get_motor(vec2dp(0.4, -1.1, 0.0)),
                                    get_motor(vec2dp(1.0, 2.0, 1.0), value_t(0.8)));
                CHECK(is_close(normal_from_line(move2dp(l, M)), move2dp(nu, M)));
                vec2d const ne(nx, ny);
                vec2d const Pe(px, py);
                CHECK(line_from_normal(ne, Pe) == l);
                CHECK(line_from_normal(n, Pe) == l);
                CHECK(line_from_normal(ne, P) == l);
                CHECK(line_from_normal(vector2d(ne), point2d(Pe)) == l);
                CHECK(line_from_normal(n, point2d(Pe)) == l);
                CHECK(line_from_normal(vector2d(ne), point2dp(P)) == l);
                CHECK(line_from_normal(ne) == line_from_normal(n));
                CHECK(is_close(vec2dp(to_vec2d(normal_from_line(l)), 0.0), nu));
            }
        }
    }

    TEST_CASE("pga2dp / pga3dp: a translation motor from a Vector moves a point by it")
    {
        auto const M2 = get_motor(vector2d(vec2d(1.5, -2.0)));
        CHECK(move2dp(vec2dp(1.0, 2.0, 1.0), M2) == vec2dp(2.5, 0.0, 1.0));
        // a direction (ideal point) is not translated
        CHECK(move2dp(vec2dp(1.0, 2.0, 0.0), M2) == vec2dp(1.0, 2.0, 0.0));

        auto const M3 = get_motor(vector3d(vec3d(1.5, -2.0, 0.5)));
        CHECK(move3dp(vec3dp(1.0, 2.0, 3.0, 1.0), M3) == vec3dp(2.5, 0.0, 3.5, 1.0));
        CHECK(move3dp(vec3dp(1.0, 2.0, 3.0, 0.0), M3) == vec3dp(1.0, 2.0, 3.0, 0.0));
    }

    TEST_CASE("pga2dp: moving a motor is the change of frame")
    {
        // M acts on the motor M0 so that the moved motor does in the moved frame what M0
        // did in the old one:  move(move(P, M0), M) == move(move(P, M), move(M0, M))
        auto const M0 = get_motor(vec2dp(1.0, 0.5, 1.0), deg2rad(40.0));
        auto const M = rgpr(get_motor(vec2dp(-1.0, 2.0, 1.0), deg2rad(-75.0)),
                            get_motor(vector2d(vec2d(0.3, 0.7))));
        for (vec2dp const P :
             {vec2dp(0.0, 0.0, 1.0), vec2dp(2.0, -1.0, 1.0), vec2dp(-0.5, 3.0, 1.0)}) {
            CHECK(move2dp(move2dp(P, M0), M) == move2dp(move2dp(P, M), move2dp(M0, M)));
        }
    }

    TEST_CASE("pga2dp / pga3dp: every form of a motion is the sandwich, exactly")
    {
        // for any even (in 2D odd) element, no motor: the numbers of a motor satisfy one
        // equation more, which a form could use and then fail for a motor that rounding
        // has moved off it
        sandwich_forms::draws d;
        auto const r = [&] { return d.integer(); };
        auto const sandwich = [](auto const& x, auto const& M) {
            return rgpr(rgpr(M, x), rrev(M));
        };
        auto const into = [](auto in, auto const& M, auto out) {
            if constexpr (requires { move2dp(in, M, out); }) move2dp(in, M, out);
            else move3dp(in, M, out);
        };
        auto const one = [](auto const& x, auto const& M) {
            if constexpr (requires { move2dp(x, M); }) return move2dp(x, M);
            else return move3dp(x, M);
        };
        auto const list = one;

        auto const motor2 = [&] {
            return mvec2dp_u(vec2dp(r(), r(), r()), pscalar2dp(r()));
        };
        auto const motor3 = [&] {
            return mvec3dp_e(scalar3dp(r()), bivec3dp(r(), r(), r(), r(), r(), r()),
                             pscalar3dp(r()));
        };
        CHECK(sandwich_forms::exact(
                  motor2, [&] { return vec2dp(r(), r(), r()); },
                  [&](auto const& x, auto const& M) { return gr1(sandwich(x, M)); }, one,
                  list, into)
                  .none());
        CHECK(sandwich_forms::exact(
                  motor2, [&] { return bivec2dp(r(), r(), r()); },
                  [&](auto const& x, auto const& M) { return gr2(sandwich(x, M)); }, one,
                  list, into)
                  .none());
        CHECK(sandwich_forms::exact(
                  motor3, [&] { return vec3dp(r(), r(), r(), r()); },
                  [&](auto const& x, auto const& M) { return gr1(sandwich(x, M)); }, one,
                  list, into)
                  .none());
        CHECK(sandwich_forms::exact(
                  motor3, [&] { return bivec3dp(r(), r(), r(), r(), r(), r()); },
                  [&](auto const& x, auto const& M) { return gr2(sandwich(x, M)); }, one,
                  list, into)
                  .none());
        CHECK(sandwich_forms::exact(
                  motor3, [&] { return trivec3dp(r(), r(), r(), r()); },
                  [&](auto const& x, auto const& M) { return gr3(sandwich(x, M)); }, one,
                  list, into)
                  .none());

        // a motor and a full multivector move grade by grade
        std::size_t off = 0;
        for (int k = 0; k < 200; ++k) {
            mvec2dp_u const M2 = motor2(), N2 = motor2();
            mvec2dp const X2(r(), r(), r(), r(), r(), r(), r(), r());
            off += !sandwich_forms::same_numbers(move2dp(N2, M2),
                                                 mvec2dp_u(sandwich(N2, M2)));
            off +=
                !sandwich_forms::same_numbers(move2dp(X2, M2), mvec2dp(sandwich(X2, M2)));
            mvec3dp_e const M3 = motor3(), N3 = motor3();
            mvec3dp const X3(scalar3dp(r()), vec3dp(r(), r(), r(), r()),
                             bivec3dp(r(), r(), r(), r(), r(), r()),
                             trivec3dp(r(), r(), r(), r()), pscalar3dp(r()));
            off += !sandwich_forms::same_numbers(move3dp(N3, M3),
                                                 mvec3dp_e(sandwich(N3, M3)));
            off +=
                !sandwich_forms::same_numbers(move3dp(X3, M3), mvec3dp(sandwich(X3, M3)));
        }
        CHECK(off == 0);
    }

    TEST_CASE("pga2dp / pga3dp: one product of a motion can take the whole translation")
    {
        // split the motor into its weight, which turns, and its bulk, which the
        // translation adds. Two bulks give nothing together, and the two products with
        // one bulk are the same, each the other's reverse. So in the grade of X, for any
        // numbers in M, the first product or the second takes the bulk, doubled:
        //
        //     M ⟇ X ⟇ rrev(M) = (weight(M) + 2 bulk(M)) ⟇ X ⟇ rrev(weight(M))
        //                     = weight(M) ⟇ X ⟇ rrev(weight(M) + 2 bulk(M))
        //
        sandwich_forms::draws d;
        auto const r = [&] { return d.integer(); };
        auto const product = [](auto const& A, auto const& x, auto const& B) {
            return rgpr(rgpr(A, x), rrev(B));
        };
        std::size_t off = 0, bulks = 0, single = 0;
        auto const compare = [&](auto const& M, auto const& x, auto grade) {
            auto const turn = weight(M);
            auto const shift = bulk(M);
            auto const both = turn + value_t(2.0) * shift;
            auto const want = grade(product(M, x, M));
            using X = std::remove_cvref_t<decltype(want)>;
            using sandwich_forms::same_numbers;
            off += !same_numbers(X(grade(product(both, x, turn))), want);
            off += !same_numbers(X(grade(product(turn, x, both))), want);
            // the falsifiers: the bulk not doubled; and two bulks do vanish
            single += !same_numbers(X(grade(product(M, x, turn))), want);
            bulks += !same_numbers(X(grade(product(shift, x, shift))), X{});
        };
        auto const g1 = [](auto const& m) { return gr1(m); };
        auto const g2 = [](auto const& m) { return gr2(m); };
        auto const g3 = [](auto const& m) { return gr3(m); };
        for (int k = 0; k < 200; ++k) {
            mvec2dp_u const M2(vec2dp(r(), r(), r()), pscalar2dp(r()));
            compare(M2, vec2dp(r(), r(), r()), g1);
            compare(M2, bivec2dp(r(), r(), r()), g2);
            mvec3dp_e const M3(scalar3dp(r()), bivec3dp(r(), r(), r(), r(), r(), r()),
                               pscalar3dp(r()));
            compare(M3, vec3dp(r(), r(), r(), r()), g1);
            compare(M3, bivec3dp(r(), r(), r(), r(), r(), r()), g2);
            compare(M3, trivec3dp(r(), r(), r(), r()), g3);
        }
        CHECK(off == 0);
        CHECK(bulks == 0);
        CHECK(single > 900);
    }

    TEST_CASE("pga2dp / pga3dp: a join is the wedge product, exactly")
    {
        // on integers, for any weights, zero and negative ones included: every form of
        // the moment and of a plane's offset has an exact quotient there
        sandwich_forms::draws d;
        auto const r = [&] { return d.integer(); };
        auto const w = [&] {
            return value_t(int(double(d.integer()) / 3.0));
        }; // -3 ... 3
        std::size_t off = 0;
        for (int k = 0; k < 3000; ++k) {
            vec2dp const A(r(), r(), w()), B(r(), r(), w());
            off += !sandwich_forms::same_numbers(join(A, B), wdg(A, B));
            point2d const a(r(), r()), b(r(), r());
            off +=
                !sandwich_forms::same_numbers(bivec2dp(join(a, b)), bivec2dp(wdg(a, b)));
            off += !sandwich_forms::same_numbers(bivec2dp(line2d(a, b)),
                                                 bivec2dp(wdg(a, b)));

            vec3dp const P(r(), r(), r(), w()), Q(r(), r(), r(), w());
            vec3dp const R(r(), r(), r(), w());
            bivec3dp const L = wdg(P, Q);
            off += !sandwich_forms::same_numbers(join(P, Q), L);
            off += !sandwich_forms::same_numbers(join(L, R), wdg(L, R));
            off += !sandwich_forms::same_numbers(join(R, L), wdg(R, L));
            off += !sandwich_forms::same_numbers(join(P, Q, R), wdg(L, R));
            point3d const p(r(), r(), r()), q(r(), r(), r()), s(r(), r(), r());
            line3d const l = wdg(p, q);
            off += !sandwich_forms::same_numbers(bivec3dp(join(p, q)), bivec3dp(l));
            off += !sandwich_forms::same_numbers(trivec3dp(join(l, s)),
                                                 trivec3dp(wdg(l, s)));
            off += !sandwich_forms::same_numbers(trivec3dp(join(s, l)),
                                                 trivec3dp(wdg(s, l)));
            off += !sandwich_forms::same_numbers(trivec3dp(plane3d(p, q, s)),
                                                 trivec3dp(wdg(l, s)));
            off += !sandwich_forms::same_numbers(trivec3dp(join(p, q, s)),
                                                 trivec3dp(wdg(l, s)));
        }
        CHECK(off == 0);
    }

    TEST_CASE("pga2dp / pga3dp: the join of points close together, far from the origin")
    {
        // How far the line runs beside its points, and the plane beside its three, in
        // units of rounding times the distance from the origin: 1 is what the points'
        // own coordinates are rounded by. The wedge product as it stands misses them by
        // the square of the distance. Each point gets a weight of its own: 1, two that
        // differ in the last digit, as the points of two bodies moved by two motors
        // have, and any
        double const eps_v = double(std::numeric_limits<value_t>::epsilon());
        sandwich_forms::draws d;
        auto const u = [&] { return d.real(); };

        struct number3 {
            double x, y, z;
        };
        auto const at = [](vec3dp const& P) {
            double const a = double(P.w);
            return number3{double(P.x) / a, double(P.y) / a, double(P.z) / a};
        };
        auto const beside_line = [&](bivec3dp const& L, vec3dp const& P) {
            number3 const p = at(P);
            double const vx = double(L.vx), vy = double(L.vy), vz = double(L.vz);
            double const x = double(L.mx) - (p.y * vz - p.z * vy);
            double const y = double(L.my) - (p.z * vx - p.x * vz);
            double const z = double(L.mz) - (p.x * vy - p.y * vx);
            return std::sqrt((x * x + y * y + z * z) / (vx * vx + vy * vy + vz * vz));
        };
        auto const beside_plane = [&](trivec3dp const& t, vec3dp const& P) {
            number3 const p = at(P);
            double const x = double(t.x), y = double(t.y), z = double(t.z);
            return std::abs(x * p.x + y * p.y + z * p.z + double(t.w)) /
                   std::sqrt(x * x + y * y + z * z);
        };
        auto const beside_line2d = [](bivec2dp const& L, vec2dp const& P) {
            double const vx = double(L.x), vy = double(L.y);
            double const px = double(P.x) / double(P.z), py = double(P.y) / double(P.z);
            return std::abs(double(L.z) - (px * vy - py * vx)) /
                   std::sqrt(vx * vx + vy * vy);
        };

        for (double const dist : {1.0e2, 1.0e3, double(per_precision(1.0e6, 1.0e4))}) {
            for (int const weights : {0, 1, 2}) {
                CAPTURE(dist);
                CAPTURE(weights);
                auto const weight = [&] {
                    return weights == 0   ? value_t(1.0)
                           : weights == 1 ? value_t(1.0 + 2.0 * eps_v * u())
                                          : value_t(1.25 + 0.75 * u());
                };
                double line = 0.0, line_wdg = 0.0, plane = 0.0, plane_wdg = 0.0;
                double line2 = 0.0, line2_wdg = 0.0, three = 0.0, tilt = 0.0;
                for (int k = 0; k < 200; ++k) {
                    // three points about 1 apart that are not nearly on one line
                    double const o[3] = {dist * u(), dist * u(), dist * u()};
                    auto const point = [&](double x, double y, double z) {
                        value_t const a = weight();
                        return vec3dp(value_t(o[0] + x + 0.2 * u()) * a,
                                      value_t(o[1] + y + 0.2 * u()) * a,
                                      value_t(o[2] + z + 0.2 * u()) * a, a);
                    };
                    vec3dp const A = point(1.0, 0.0, 0.0), B = point(0.0, 1.0, 0.0),
                                 C = point(0.0, 0.0, 1.0);
                    auto const L = join(A, B);
                    auto const t = join(L, C);
                    for (vec3dp const& P : {A, B}) {
                        line = std::max(line, beside_line(L, P));
                        line_wdg = std::max(line_wdg, beside_line(wdg(A, B), P));
                    }
                    for (vec3dp const& P : {A, B, C}) {
                        plane = std::max(plane, beside_plane(t, P));
                        plane_wdg =
                            std::max(plane_wdg, beside_plane(wdg(wdg(A, B), C), P));
                    }
                    // through three points at once: the normal too, for weights of one,
                    // where the points' differences are exact
                    auto const t3 = join(A, B, C);
                    for (vec3dp const& P : {A, B, C})
                        three = std::max(three, beside_plane(t3, P));
                    number3 const a = at(A), b = at(B), c = at(C);
                    number3 const ab{b.x - a.x, b.y - a.y, b.z - a.z};
                    number3 const ac{c.x - a.x, c.y - a.y, c.z - a.z};
                    number3 const n{ab.y * ac.z - ab.z * ac.y, ab.z * ac.x - ab.x * ac.z,
                                    ab.x * ac.y - ab.y * ac.x};
                    double const dx = double(t3.x) / double(A.w * B.w * C.w) - n.x;
                    double const dy = double(t3.y) / double(A.w * B.w * C.w) - n.y;
                    double const dz = double(t3.z) / double(A.w * B.w * C.w) - n.z;
                    tilt = std::max(tilt, std::sqrt((dx * dx + dy * dy + dz * dz) /
                                                    (n.x * n.x + n.y * n.y + n.z * n.z)));
                    vec2dp const A2(A.x, A.y, A.w), B2(B.x, B.y, B.w);
                    for (vec2dp const& P : {A2, B2}) {
                        line2 = std::max(line2, beside_line2d(join(A2, B2), P));
                        line2_wdg = std::max(line2_wdg, beside_line2d(wdg(A2, B2), P));
                    }
                }
                double const unit = eps_v * dist;
                INFO("line " << line / unit << " (wdg " << line_wdg / unit << "), plane "
                             << plane / unit << " (wdg " << plane_wdg / unit
                             << "), 2D line " << line2 / unit << " (wdg "
                             << line2_wdg / unit << "), plane of three " << three / unit
                             << ", its normal off by " << tilt / eps_v << " eps");
                CHECK(three < 5.0 * unit);
                if (weights == 0) CHECK(tilt < 10.0 * eps_v);
                CHECK(line < 5.0 * unit);
                CHECK(plane < 10.0 * unit);
                CHECK(line2 < 5.0 * unit);
                CHECK(line_wdg > 0.1 * dist * unit);
                CHECK(plane_wdg > 0.1 * dist * unit);
                CHECK(line2_wdg > 0.1 * dist * unit);
            }
        }

        // the types with an implied weight, and the constructors, take the same way
        value_t const away = value_t(per_precision(1.0e6, 1.0e4));
        point3d const p(away + value_t(1.0), away, away),
            q(away, away + value_t(1.0), away), s(away, away, away + value_t(1.0));
        CHECK(bivec3dp(join(p, q)) == join(point3dp(p), point3dp(q)));
        CHECK(trivec3dp(plane3d(p, q, s)) == join(point3dp(p), point3dp(q), point3dp(s)));
        CHECK(trivec3dp(join(p, q, s)) == join(point3dp(p), point3dp(q), point3dp(s)));
        point2d const a(away + value_t(1.0), away), b(away, away + value_t(1.0));
        CHECK(bivec2dp(line2d(a, b)) == join(point2dp(a), point2dp(b)));
        CHECK(bivec2dp(join(a, b)) == join(point2dp(a), point2dp(b)));
    }

    TEST_CASE("pga2dp / pga3dp: what the forms of a motion lose to rounding")
    {
        // in units of float's epsilon, root mean square, translations of the order of
        // one: two products / one object / a list of them
        sandwich_forms::draws d;
        auto const r = [&] { return d.real(); };
        auto const sandwich = [](auto const& x, auto const& M) {
            return rgpr(rgpr(M, x), rrev(M));
        };
        auto const report = [](char const* object, sandwich_forms::losses const& l) {
            INFO(object << ": rms " << l.two.rms() << " " << l.one.rms() << " "
                        << l.list.rms() << ", largest " << l.two.worst << " "
                        << l.one.worst << " " << l.list.worst);
            CHECK(l.one.rms() < 1.2 * l.two.rms());
            CHECK(l.list.rms() < 1.2 * l.two.rms());
            CHECK(l.one.worst < 8.0);
            CHECK(l.list.worst < 8.0);
        };
        auto const motor2 = [&] {
            return MVec2dp_U<float>(rexp(Vec2dp<double>(r(), r(), r())));
        };
        auto const motor3 = [&] {
            return MVec3dp_E<float>(rexp(BiVec3dp<double>(r(), r(), r(), r(), r(), r())));
        };
        auto const f = [&] { return float(r()); };
        auto const g1 = [&](auto const& x, auto const& M) { return gr1(sandwich(x, M)); };
        auto const g2 = [&](auto const& x, auto const& M) { return gr2(sandwich(x, M)); };
        auto const g3 = [&](auto const& x, auto const& M) { return gr3(sandwich(x, M)); };
        auto const one2 = [](auto const& x, auto const& M) { return move2dp(x, M); };
        auto const one3 = [](auto const& x, auto const& M) { return move3dp(x, M); };

        report("2D point", sandwich_forms::rounding<MVec2dp_U<double>, Vec2dp<double>>(
                               motor2, [&] { return Vec2dp<float>(f(), f(), 1.0f); }, g1,
                               one2, one2));
        report("2D line", sandwich_forms::rounding<MVec2dp_U<double>, BiVec2dp<double>>(
                              motor2, [&] { return BiVec2dp<float>(f(), f(), f()); }, g2,
                              one2, one2));
        report("3D point", sandwich_forms::rounding<MVec3dp_E<double>, Vec3dp<double>>(
                               motor3, [&] { return Vec3dp<float>(f(), f(), f(), 1.0f); },
                               g1, one3, one3));
        report("3D line",
               sandwich_forms::rounding<MVec3dp_E<double>, BiVec3dp<double>>(
                   motor3, [&] { return BiVec3dp<float>(f(), f(), f(), f(), f(), f()); },
                   g2, one3, one3));
        report("3D plane",
               sandwich_forms::rounding<MVec3dp_E<double>, TriVec3dp<double>>(
                   motor3, [&] { return TriVec3dp<float>(f(), f(), f(), f()); }, g3, one3,
                   one3));
    }

    TEST_CASE("pga2dp / pga3dp: many objects moved into existing memory")
    {
        mvec3dp_e const M = rexp(bivec3dp(0.3, -0.2, 0.5, 1.0, 0.4, -0.7));
        std::vector<vec3dp> const p{O_3dp, vec3dp(1.0, 2.0, 3.0, 1.0), x_dir_3dp};
        std::vector<vec3dp> out(3);
        move3dp(p, M, out);
        std::array<bivec3dp, 2> lines{x_axis_3dp, bivec3dp(1, 2, 3, 4, 5, 6)};
        std::array<bivec3dp, 2> const before = lines;
        move3dp(lines, M, lines); // in place
        for (size_t k = 0; k < p.size(); ++k)
            CHECK(out[k] == move3dp(p[k], M));
        for (size_t k = 0; k < lines.size(); ++k)
            CHECK(lines[k] == move3dp(before[k], M));

        // nothing to move is no error, memory of another size is
        std::vector<vec3dp> none;
        CHECK_NOTHROW(move3dp(none, M, none));
        CHECK_THROWS_WITH_AS(move3dp(p, M, none),
                             doctest::Contains("move3dp: the memory for the results"),
                             std::invalid_argument);
        std::vector<vec2dp> two(2);
        CHECK_THROWS_WITH_AS(
            move2dp(std::vector<vec2dp>(3), rexp(vec2dp(0.1, 0.2, 0.3)), two),
            doctest::Contains("move2dp: the memory for the results"),
            std::invalid_argument);
    }

    TEST_CASE("pga2dp / pga3dp: a list of objects moves as each of them")
    {
        auto const M2 = rgpr(get_motor(vec2dp(1.0, 0.5, 1.0), deg2rad(40.0)),
                             get_motor(vector2d(vec2d(0.3, 0.7))));
        std::vector<bivec2dp> const B2{bivec2dp(1.0, 2.0, 3.0), bivec2dp(-1.0, 0.5, 0.0),
                                       e12_2dp};
        auto const moved2 = move2dp(B2, M2);
        REQUIRE(moved2.size() == B2.size());
        for (size_t i = 0; i < B2.size(); ++i) {
            CHECK(moved2[i] == move2dp(B2[i], M2));
        }

        auto const M3 =
            rgpr(get_motor(join(vec3dp(1.0, 0.0, 0.0, 1.0), vec3dp(1.0, 1.0, 1.0, 1.0)),
                           deg2rad(35.0)),
                 get_motor(vector3d(vec3d(0.3, -0.7, 0.2))));
        std::vector<bivec3dp> const B3{bivec3dp(1, 2, 3, 4, 5, 6),
                                       bivec3dp(0, 0, 1, 1, 0, 0)};
        std::vector<trivec3dp> const T3{trivec3dp(1, 2, 3, 4), trivec3dp(0, 0, 1, -3)};
        auto const movedB = move3dp(B3, M3);
        auto const movedT = move3dp(T3, M3);
        REQUIRE(movedB.size() == B3.size());
        REQUIRE(movedT.size() == T3.size());
        for (size_t i = 0; i < B3.size(); ++i) {
            CHECK(movedB[i] == move3dp(B3[i], M3));
        }
        for (size_t i = 0; i < T3.size(); ++i) {
            CHECK(movedT[i] == move3dp(T3[i], M3));
        }

        // a moved plane keeps the moved point: incidence survives the motion
        vec3dp const on_plane(1.0, 2.0, 3.0, 1.0); // on z = 3
        trivec3dp const plane(0.0, 0.0, 1.0, -3.0);
        REQUIRE(value_t(wdg(on_plane, plane)) == doctest::Approx(0.0));
        CHECK(value_t(wdg(move3dp(on_plane, M3), move3dp(plane, M3))) ==
              doctest::Approx(0.0).epsilon(scaled_tol(1.0e-12)));

        // a motion of a full multivector moves each grade (a unit motor leaves the scalar
        // and the pseudoscalar parts unchanged)
        mvec3dp const X(mvec3dp(scalar3dp(2.0)) + mvec3dp(B3[0]) + mvec3dp(T3[0]) +
                        mvec3dp(vec3dp(1.0, -1.0, 0.5, 1.0)) + mvec3dp(pscalar3dp(3.0)));
        CHECK(move3dp(X, M3) == mvec3dp(scalar3dp(2.0)) + mvec3dp(move3dp(B3[0], M3)) +
                                    mvec3dp(move3dp(T3[0], M3)) +
                                    mvec3dp(move3dp(vec3dp(1.0, -1.0, 0.5, 1.0), M3)) +
                                    mvec3dp(pscalar3dp(3.0)));
    }

    TEST_CASE("pga3dp: expand builds the perpendicular object through the given one")
    {
        // the line through a point, perpendicular to a plane
        auto const L =
            expand(point3d(1.0, 2.0, 3.0), plane3d(trivec3dp(0.0, 0.0, 1.0, 0.0)));
        CHECK(is_congruent(L,
                           join(vec3dp(1.0, 2.0, 3.0, 1.0), vec3dp(1.0, 2.0, 4.0, 1.0))));

        // the plane through a point, perpendicular to a line: the z axis -> z = 3
        auto const z_axis = line3d(join(O_3dp, vec3dp(0.0, 0.0, 1.0, 1.0)));
        CHECK(is_congruent(expand(point3d(1.0, 2.0, 3.0), z_axis),
                           trivec3dp(0.0, 0.0, 1.0, -3.0)));

        // the plane through a line, perpendicular to a plane: the line along x at z = 1,
        // against z = 0 -> the plane y = 0
        auto const x_line =
            line3d(join(vec3dp(0.0, 0.0, 1.0, 1.0), vec3dp(1.0, 0.0, 1.0, 1.0)));
        CHECK(is_congruent(expand(x_line, plane3d(trivec3dp(0.0, 0.0, 1.0, 0.0))),
                           trivec3dp(0.0, 1.0, 0.0, 0.0)));
    }

    TEST_CASE("pga2dp / pga3dp: is_close on scalars, pseudoscalars and motors")
    {
        CHECK(is_close(scalar2dp(3.0), scalar2dp(3.0 + 3.0e-14)));
        CHECK_FALSE(is_close(scalar2dp(3.0), scalar2dp(3.1)));
        CHECK(is_close(pscalar2dp(-2.0e6), pscalar2dp(-2.0e6 * (1.0 + 1.0e-14))));
        CHECK_FALSE(is_close(pscalar2dp(1.0), pscalar2dp(-1.0)));
        auto const M2 = get_motor(vec2dp(1.0, 0.5, 1.0), deg2rad(40.0));
        CHECK(is_close(M2, M2 * (1.0 + 1.0e-14)));
        CHECK_FALSE(is_close(M2, -M2)); // the same motion, not the same value

        CHECK(is_close(scalar3dp(3.0), scalar3dp(3.0 + 3.0e-14)));
        CHECK_FALSE(is_close(scalar3dp(3.0), scalar3dp(3.1)));
        CHECK(is_close(pscalar3dp(0.5), pscalar3dp(0.5 + 1.0e-15)));
        CHECK_FALSE(is_close(pscalar3dp(0.5), pscalar3dp(0.6)));
        auto const M3 = get_motor(join(O_3dp, vec3dp(0.0, 0.0, 1.0, 1.0)), deg2rad(40.0));
        CHECK(is_close(M3, M3 * (1.0 + 1.0e-14)));
        CHECK_FALSE(is_close(M3, -M3));
    }

    TEST_CASE("pga2dp / pga3dp: unitize divides a single-coefficient weight out signed")
    {
        // where the weight is ONE coefficient (a point, a pseudoscalar, a dual number)
        // unitize() divides by it signed, so the result has weight +1 whatever the sign
        // it came with. A multivector's weight has several coefficients in general, so
        // its unitize() divides by the unsigned weight norm and keeps a negative weight's
        // sign: the same point unitizes differently held as a multivector.
        vec2dp const p2(2.0, 4.0, -2.0);
        CHECK(unitize(p2) == vec2dp(-1.0, -2.0, 1.0));
        CHECK(unitize(point2dp(p2)) == vec2dp(-1.0, -2.0, 1.0));
        CHECK(unitize(mvec2dp(p2)) == mvec2dp(vec2dp(1.0, 2.0, -1.0)));
        // with a positive weight all three agree
        CHECK(mvec2dp(unitize(-p2)) == unitize(mvec2dp(-p2)));

        vec3dp const p3(2.0, 4.0, 6.0, -2.0);
        CHECK(unitize(p3) == vec3dp(-1.0, -2.0, -3.0, 1.0));
        CHECK(unitize(point3dp(p3)) == vec3dp(-1.0, -2.0, -3.0, 1.0));
        CHECK(unitize(mvec3dp(p3)) == mvec3dp(vec3dp(1.0, 2.0, 3.0, -1.0)));

        // a pseudoscalar's weight is the pseudoscalar itself
        CHECK(unitize(pscalar2dp(-3.0)) == pscalar2dp(1.0));
        CHECK(unitize(pscalar2dp(0.25)) == pscalar2dp(1.0));
        CHECK(unitize(pscalar3dp(-3.0)) == pscalar3dp(1.0));
        CHECK(unitize(pscalar3dp(0.25)) == pscalar3dp(1.0));
        CHECK(unitize(mvec2dp(pscalar2dp(-3.0))) == mvec2dp(pscalar2dp(-1.0)));

        // a dual number's weight is its pseudoscalar part, and it is divided out signed
        CHECK(unitize(dualnum2dp(2.0, 4.0)) == dualnum2dp(0.5, 1.0));
        CHECK(unitize(dualnum2dp(1.0, -2.0)) == dualnum2dp(-0.5, 1.0));
        CHECK(unitize(dualnum3dp(3.0, -1.5)) == dualnum3dp(-2.0, 1.0));
#if defined(_HD_GA_EXTENDED_TEST_DIV_BY_ZERO)
        CHECK_THROWS_AS((void)unitize(dualnum2dp(1.0, 0.0)), std::runtime_error);
        CHECK_THROWS_AS((void)unitize(dualnum3dp(1.0, 0.0)), std::runtime_error);
#endif
    }

    TEST_CASE("pga2dp / pga3dp: try_unitize unitizes what has weight, reports the rest")
    {
        bool unitized = false;
        CHECK(try_unitize(vec2dp(2.0, 4.0, 2.0), &unitized) == vec2dp(1.0, 2.0, 1.0));
        CHECK(unitized);
        // an ideal point has no weight: returned unchanged and reported
        CHECK(try_unitize(vec2dp(2.0, 4.0, 0.0), &unitized) == vec2dp(2.0, 4.0, 0.0));
        CHECK_FALSE(unitized);
        CHECK(try_unitize(point2dp(vec2dp(2.0, 4.0, 2.0)), &unitized) ==
              vec2dp(1.0, 2.0, 1.0));
        CHECK(unitized);
        // a weight of -1 is not yet +1: it is unitized too (the test is on the signed
        // weight, not on its square)
        CHECK(try_unitize(vec2dp(2.0, 4.0, -1.0), &unitized) == vec2dp(-2.0, -4.0, 1.0));
        CHECK(unitized);
        CHECK(try_unitize(point2dp(vec2dp(2.0, 4.0, -1.0))) == vec2dp(-2.0, -4.0, 1.0));
        CHECK(try_unitize(vec3dp(1.0, 2.0, 3.0, -1.0), &unitized) ==
              vec3dp(-1.0, -2.0, -3.0, 1.0));
        CHECK(unitized);
        CHECK(try_unitize(point3dp(vec3dp(1.0, 2.0, 3.0, -1.0))) ==
              vec3dp(-1.0, -2.0, -3.0, 1.0));

        bivec2dp const B(3.0, 4.0, 10.0); // weight norm 5
        CHECK(try_unitize(B, &unitized) == unitize(B));
        CHECK(unitized);
        CHECK(try_unitize(line2d(B), &unitized) == unitize(B));
        CHECK(unitized);
        CHECK(try_unitize(bivec2dp(0.0, 0.0, 3.0), &unitized) == bivec2dp(0.0, 0.0, 3.0));
        CHECK_FALSE(unitized);
        // the out-parameter is optional
        CHECK(try_unitize(B) == unitize(B));

        trivec3dp const t(0.0, 3.0, 4.0, 10.0);
        CHECK(try_unitize(t, &unitized) == unitize(t));
        CHECK(unitized);
        CHECK(try_unitize(trivec3dp(0.0, 0.0, 0.0, 2.0), &unitized) ==
              trivec3dp(0.0, 0.0, 0.0, 2.0));
        CHECK_FALSE(unitized);
    }

    TEST_CASE(
        "pga2dp / pga3dp: try_unitize leaves an ideal point, line or plane as it is")
    {
        bool unitized = true;
        CHECK(try_unitize(point2dp(vec2dp(2.0, 4.0, 0.0)), &unitized) ==
              vec2dp(2.0, 4.0, 0.0));
        CHECK_FALSE(unitized);
        CHECK(try_unitize(line2d(0.0, 0.0, 3.0), &unitized) == bivec2dp(0.0, 0.0, 3.0));
        CHECK_FALSE(unitized);
        CHECK(try_unitize(point3dp(vec3dp(1.0, 2.0, 3.0, 0.0)), &unitized) ==
              vec3dp(1.0, 2.0, 3.0, 0.0));
        CHECK_FALSE(unitized);
        CHECK(try_unitize(line3d(0.0, 0.0, 0.0, 1.0, 2.0, 3.0), &unitized) ==
              bivec3dp(0.0, 0.0, 0.0, 1.0, 2.0, 3.0));
        CHECK_FALSE(unitized);
        CHECK(try_unitize(plane3d(trivec3dp(0.0, 0.0, 0.0, 2.0)), &unitized) ==
              trivec3dp(0.0, 0.0, 0.0, 2.0));
        CHECK_FALSE(unitized);
    }

    TEST_CASE("pga3dp: get_motor_from_lines carries l1 onto l2, whatever their scale")
    {
        // documented: the motor that moves line l1 to line l2. It used to unitize copies
        // of its arguments and then use the originals, so only unit lines worked.
        bivec3dp const l1 =
            unitize(join(vec3dp(0.0, 0.0, 0.0, 1.0), vec3dp(1.0, 0.0, 0.0, 1.0)));
        bivec3dp const l2 =
            unitize(join(vec3dp(0.0, 1.0, 1.0, 1.0), vec3dp(0.0, 1.0, 2.0, 1.0)));
        auto const M = get_motor_from_lines(l1, l2);
        CHECK(is_close(unitize(move3dp(l1, M)), l2));
        for (value_t const k1 : {2.0, 0.25})
            for (value_t const k2 : {3.0, 0.5})
                CHECK(is_same_motion(get_motor_from_lines(k1 * l1, k2 * l2), M));
    }

    TEST_CASE("pga2dp: get_motor_from_lines is the product of the two reflections")
    {
        // documented: reflect across B1, then across B2 -- a rotation about their
        // intersection by TWICE the angle between them. The x axis and the 45 deg line
        // through (0, 1) meet at (-1, 0): a point on the x axis turns by 90 deg there.
        bivec2dp const m1 = unitize(join(vec2dp(0.0, 0.0, 1.0), vec2dp(1.0, 0.0, 1.0)));
        bivec2dp const m2 = unitize(join(vec2dp(0.0, 1.0, 1.0), vec2dp(1.0, 2.0, 1.0)));
        auto const M = get_motor_from_lines(m1, m2);
        CHECK(unitize(move2dp(vec2dp(0.5, 0.0, 1.0), M)) == vec2dp(-1.0, 1.5, 1.0));
        CHECK(unitize(move2dp(vec2dp(-1.0, 0.0, 1.0), M)) ==
              vec2dp(-1.0, 0.0, 1.0)); // fixed
        // scaled lines give the same motion
        CHECK(is_same_motion(get_motor_from_lines(2.0 * m1, 0.5 * m2), M));
    }

    TEST_CASE(
        "pga3dp: a reflection has one minus sign per plane that meets in the object")
    {
        // A plane is reflected by -p q p, its normal like a vector. A line is the product
        // of two orthogonal planes and a point that of three, so reflecting the planes
        // gives the sandwich with the sign (-1)^(number of planes).
        trivec3dp const p = unitize(trivec3dp(0.3, -0.7, 0.5, 0.4)); // the mirror
        auto const M = get_motor(unitize(bivec3dp(join(vec3dp(1.0, -0.5, 0.2, 1.0),
                                                       vec3dp(0.3, 0.8, 1.1, 1.0)))),
                                 value_t(0.9));
        trivec3dp const q1 = move3dp(e423_3dp, M); // three orthogonal planes
        trivec3dp const q2 = move3dp(e431_3dp, M);
        trivec3dp const q3 = move3dp(e412_3dp, M);
        bivec3dp const L = rwdg(q1, q2);
        vec3dp const P = rwdg(L, q3);
        CHECK(is_close(rgpr(q1, q2), mvec3dp_e(scalar3dp(0.0), L, pscalar3dp(0.0))));
        CHECK(is_close(rgpr(rgpr(q1, q2), q3), mvec3dp_u(P, trivec3dp{})));

        auto const sandwich = [&p](auto const& X) { return rgpr(rgpr(p, X), rrev(p)); };
        auto const mirrored = [&](trivec3dp const& q) {
            return trivec3dp(-gr3(sandwich(q)));
        };
        trivec3dp const r1 = mirrored(q1);
        trivec3dp const r2 = mirrored(q2);
        trivec3dp const r3 = mirrored(q3);
        vec3dp const n = vec3dp(to_vec3d(p), 0.0);
        vec3dp const n1 = vec3dp(to_vec3d(q1), 0.0);
        CHECK(is_close(vec3dp(to_vec3d(r1), 0.0), n1 - 2.0 * value_t(dot(n1, n)) * n));
        CHECK(is_close(rwdg(r1, r2), bivec3dp(gr2(sandwich(L)))));          // two planes
        CHECK(is_close(rwdg(rwdg(r1, r2), r3), vec3dp(-gr1(sandwich(P))))); // three

        // the weight of the point, the determinant of the three normals, changes its sign
        CHECK(std::abs(P.w - 1.0) < eps_congruent);
        CHECK(std::abs(rwdg(rwdg(r1, r2), r3).w + 1.0) < eps_congruent);

        // reflect_on keeps the weight, so for points and lines it has the opposite sign
        // and reflects a join by reflecting the points; a plane keeps the sign above, and
        // the join of three reflected points is its negative
        vec3dp const A(1.0, 2.0, 3.0, 1.0);
        vec3dp const B(-1.0, 0.5, 2.0, 1.0);
        vec3dp const C(0.2, -1.0, 1.3, 1.0);
        vec3dp const Ar = reflect_on(A, p);
        vec3dp const Br = reflect_on(B, p);
        vec3dp const Cr = reflect_on(C, p);
        CHECK(is_close(reflect_on(P, p), vec3dp(gr1(sandwich(P)))));
        CHECK(is_close(reflect_on(L, p), bivec3dp(-gr2(sandwich(L)))));
        CHECK(is_close(reflect_on(q1, p), r1));
        CHECK(std::abs(Ar.w - 1.0) < eps_congruent);
        CHECK(is_close(join(Ar, Br), reflect_on(join(A, B), p)));
        CHECK(is_close(join(join(Ar, Br), Cr), -reflect_on(join(join(A, B), C), p)));
    }

    TEST_CASE("pga2dp: a reflection has one minus sign per line that meets in the object")
    {
        // as in pga3dp, with lines in the place of planes: a point is the product of two
        bivec2dp const g = unitize(bivec2dp(0.3, -0.7, 0.5)); // the mirror
        auto const M = get_motor(vec2dp(0.4, -1.2, 1.0), value_t(0.9));
        bivec2dp const l1 = move2dp(x_axis_2dp, M); // two orthogonal lines
        bivec2dp const l2 = move2dp(y_axis_2dp, M);
        vec2dp const P = rwdg(l1, l2);
        CHECK(is_close(rgpr(l1, l2), mvec2dp_u(P, pscalar2dp(0.0))));

        auto const sandwich = [&g](auto const& X) { return rgpr(rgpr(g, X), rrev(g)); };
        bivec2dp const r1 = -gr2(sandwich(l1));
        bivec2dp const r2 = -gr2(sandwich(l2));
        vec2dp const n = normal_from_line(g);
        vec2dp const n1 = normal_from_line(l1);
        CHECK(is_close(normal_from_line(r1), n1 - 2.0 * value_t(dot(n1, n)) * n));
        CHECK(is_close(rwdg(r1, r2), vec2dp(gr1(sandwich(P)))));
        CHECK(std::abs(rwdg(r1, r2).z + P.z) <
              eps_congruent); // the weight's sign changes

        // reflect_on: the opposite sign for both, so that the weight is kept and a join
        // is reflected by reflecting its points
        vec2dp const A(1.0, 2.0, 1.0);
        vec2dp const B(-1.0, 0.5, 1.0);
        CHECK(is_close(reflect_on(P, g), vec2dp(-gr1(sandwich(P)))));
        CHECK(is_close(reflect_on(l1, g), -r1));
        CHECK(std::abs(reflect_on(A, g).z - 1.0) < eps_congruent);
        CHECK(is_close(join(reflect_on(A, g), reflect_on(B, g)),
                       reflect_on(join(A, B), g)));
    }

    TEST_CASE("pga2dp / pga3dp: the regressive sandwich is the geometric one in the dual")
    {
        // The geometric product gives the Euclidean isometries in the dual space, where a
        // plane is a vector. The regressive product is the way there by the complement,
        // the sandwich there, and the way back.
        trivec3dp const p(0.6, -0.8, 1.5, 0.7); // not unitized
        vec3dp const v = r_cmpl(p);
        CHECK(is_close(v, vec3dp(-0.6, 0.8, -1.5, -0.7)));
        auto const same = [&](auto const& X) {
            return is_close(l_cmpl(v * r_cmpl(X) * rev(v)), rgpr(rgpr(p, X), rrev(p)));
        };
        vec3dp const P(2.0, 1.0, 0.5, 1.0);
        CHECK(same(P));
        CHECK(same(join(P, vec3dp(-1.0, 0.3, 2.0, 1.0))));
        CHECK(same(trivec3dp(1.0, -0.2, 0.7, 2.0)));

        // the square of a plane: its offset here, its normal in the dual
        CHECK(is_close(p * rev(p), mvec3dp_e(scalar3dp(0.49), bivec3dp{}, pscalar3dp{})));
        CHECK(is_close(v * rev(v), mvec3dp_e(scalar3dp(3.25), bivec3dp{}, pscalar3dp{})));
        CHECK(is_close(rgpr(p, rrev(p)),
                       mvec3dp_e(scalar3dp{}, bivec3dp{}, pscalar3dp(3.25))));

        // two mirrors, x = 1 and then x = 2: the geometric product keeps the origin where
        // it is, the regressive one moves it by twice their distance
        trivec3dp const p1(1.0, 0.0, 0.0, -1.0);
        trivec3dp const p2(1.0, 0.0, 0.0, -2.0);
        auto const G = p2 * p1;
        CHECK(is_close(vec3dp(gr1(G * O_3dp * rev(G))), 4.0 * O_3dp));
        CHECK(is_close(move3dp(O_3dp, rgpr(p2, p1)), vec3dp(2.0, 0.0, 0.0, 1.0)));
        // the same for two mirrors that meet away from the origin
        auto const H = p * p2;
        CHECK(is_close(vec3dp(gr1(H * O_3dp * rev(H))), value_t(0.49 * 4.0) * O_3dp));

        bivec2dp const l(0.6, -0.8, 1.5);
        vec2dp const w = cmpl(l);
        vec2dp const Q(2.0, 1.0, 1.0);
        bivec2dp const k(1.0, -0.2, 2.0);
        CHECK(is_close(cmpl(w * cmpl(Q) * rev(w)), rgpr(rgpr(l, Q), rrev(l))));
        CHECK(is_close(cmpl(w * cmpl(k) * rev(w)), rgpr(rgpr(l, k), rrev(l))));
    }

    TEST_CASE("pga2dp: rlog on the far sheet -- two half turns make a translation")
    {
        // Two half turns, about (0, 0) and then about (1, 0), are a translation by
        // (2, 0), and their product lies on the FAR sheet of the double cover
        // (pseudoscalar -1). Until 2026-10-27 the 2D rlog returned that translation
        // negated: rexp(rlog(M)) moved the origin to (-2, 0), and screw_axis said so too.
        auto const M = rgpr(get_motor(vec2dp{1.0, 0.0, 1.0}, pi),
                            get_motor(vec2dp{0.0, 0.0, 1.0}, pi));
        REQUIRE(M.c3 < -0.99);
        CHECK(is_close(unitize(move2dp(O_2dp, M)), vec2dp{2.0, 0.0, 1.0}));
        CHECK(is_same_motion(rexp(rlog(M)), M));
        CHECK(is_close(unitize(move2dp(O_2dp, rexp(rlog(M)))), vec2dp{2.0, 0.0, 1.0}));
        auto const sa = screw_axis(M);
        CHECK(std::abs(sa.translation.x - 2.0) < 1.0e-12);
        CHECK(std::abs(sa.translation.y) < 1.0e-12);
    }

    TEST_CASE("pga2dp / pga3dp: the motor builders unitize a SMALL weight, not just a "
              "large one")
    {
        // "Carries weight" is detail::has_weight, the predicate unitize() uses. Until
        // 2026-10-27 the motor builders tested the squared weight against eps, so an
        // input of weight below ~3e-8 -- the meet of two nearly parallel lines, a line
        // through two close points -- was used as it stood: a 90 deg turn of (2, 2)
        // about the point (1, 2) at weight 1e-9 returned (2, 2), and get_motor(L, theta)
        // refused a line unitize() accepts.
        //
        // The weights are 1e-9 and 1e-8 in double; float's floor (5 eps, ~6e-7) refuses
        // those as ideal by design, so there the small weights are 1e-5 and 1e-4.
        value_t const w = per_precision(1.0e-9, 1.0e-5);
        vec2dp const P{w, 2 * w, w};
        CHECK(is_same_motion(get_motor(P, pi / 2), get_motor(unitize(P), pi / 2)));
        CHECK(is_close(unitize(move2dp(vec2dp{2.0, 2.0, 1.0}, get_motor(P, pi / 2))),
                       vec2dp{1.0, 3.0, 1.0}));

        bivec3dp const shortx =
            join(vec3dp{0.0, 0.0, 0.0, 1.0},
                 vec3dp{per_precision(1.0e-8, 1.0e-4), 0.0, 0.0, 1.0});
        bivec3dp const y_axis =
            join(vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 1.0});
        CHECK(is_same_motion(get_motor_from_lines(shortx, y_axis),
                             get_motor_from_lines(unitize(shortx), y_axis)));
        CHECK(is_same_motion(get_motor(shortx, 0.7), get_motor(unitize(shortx), 0.7)));
        CHECK(is_same_motion(get_motor(shortx, 0.7, 0.2),
                             get_motor(unitize(shortx), 0.7, 0.2)));

        // ... and an IDEAL line has no axis: refused by both forms of get_motor
        bivec3dp const ideal{0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
        CHECK_THROWS_AS(get_motor(ideal, 0.7), std::invalid_argument);
        CHECK_THROWS_AS(get_motor(ideal, 0.7, 0.2), std::invalid_argument);
    }

    TEST_CASE("pga2dp / pga3dp: rlog round-trips on both sheets, through both roots")
    {
        // A versor M and -M are ONE transformation (the double cover). exp(log(M)) must
        // perform M's transformation at every angle -- across pi and 2 pi, where the
        // sine of the half angle passes 0 -- and on BOTH sheets; it is checked by the
        // transformation, not the representation. A systematic check of every
        // algebra's logarithm, made 2026-10-27 after a far-sheet defect in one of them:
        // it found the far sheet wrong in the pga2dp rlog, in sta4ds for boosts and null
        // rotors, and in both cga rlogs, and a screw near a full turn 1e-7 off in pga3dp.
        bivec3dp const L =
            unitize(join(vec3dp{1.0, 2.0, 0.5, 1.0}, vec3dp{1.3, 1.6, 1.4, 1.0}));
        for (double const s : {1.0, -1.0}) {
            CAPTURE(s);
            for (double const a :
                 {0.3, pi - 1.0e-9, pi, pi + 1.0e-9, 2.0 * pi - 1.0e-9, 2.0 * pi,
                  2.0 * pi + 1.0e-9, 2.0 * pi + 0.3, 3.0 * pi, 4.0 * pi - 1.0e-9}) {
                CAPTURE(a);
                auto const M2 = s * get_motor(vec2dp{1.0, 2.0, 1.0}, a);
                CHECK(is_same_motion(rexp(rlog(M2)), M2));
                auto const M3 = s * get_motor(L, a);
                CHECK(is_same_motion(rexp(rlog(M3)), M3));
                auto const S3 = s * get_motor(L, a, 0.7); // a screw
                CHECK(is_same_motion(rexp(rlog(S3)), S3));
            }
            auto const T2 = s * get_motor(vec2dp{0.4, -1.1, 0.0});
            CHECK(is_same_motion(rexp(rlog(T2)), T2));
            auto const T3 = s * get_motor(vec3dp{0.4, -1.1, 0.3, 0.0});
            CHECK(is_same_motion(rexp(rlog(T3)), T3));
            // two half turns about parallel axes: a translation on the far sheet
            auto const H2 = s * rgpr(get_motor(vec2dp{1.0, 0.0, 1.0}, pi),
                                     get_motor(vec2dp{0.0, 0.0, 1.0}, pi));
            CHECK(is_same_motion(rexp(rlog(H2)), H2));
            auto const L1 =
                unitize(join(vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 1.0}));
            auto const L2 =
                unitize(join(vec3dp{1.0, 0.0, 0.0, 1.0}, vec3dp{1.0, 0.0, 1.0, 1.0}));
            auto const H3 = s * rgpr(get_motor(L2, pi), get_motor(L1, pi));
            CHECK(is_same_motion(rexp(rlog(H3)), H3));
        }
    }

    TEST_CASE("pga2dp / pga3dp: a small object inverts and is projected onto")
    {
        // A SMALL object is not a degenerate one (2026-10-27). The storage types'
        // operator/ refused any divisor below 5.5e-16, absolutely, and overruled the
        // relative guards in front of it; the projections, angles and reciprocal frames
        // carried their own absolute floors. Each answer here is the unit-size one,
        // scaled as the contract says, and a ZERO object is still refused.
        bivec3dp const B{0.3, 0.1, -0.2, 0.5, 0.7, -0.4};
        auto const Bs = bivec3dp(1.0e-4 * B);
        auto const P = Bs * inv(Bs);
        CHECK(std::abs(value_t(gr0(P)) - 1.0) < scaled_tol(1.0e-12));
        CHECK(is_close(inv(Bs), bivec3dp(1.0e4 * inv(B))));
        // a projection onto a plane scaled by 1e-8 is the projection onto the plane (by
        // 1e-4 in float, whose floor of 5 eps refuses a weight of 1e-8 as ideal)
        trivec3dp const pl = join(vec3dp{0.0, 0.0, 1.0, 1.0}, vec3dp{1.0, 0.0, 1.0, 1.0},
                                  vec3dp{0.0, 1.0, 1.2, 1.0});
        vec3dp const X{0.4, -0.3, 2.0, 1.0};
        CHECK(is_close(
            unitize(project_onto(X, trivec3dp(per_precision(1.0e-8, 1.0e-4) * pl))),
            unitize(project_onto(X, pl))));
        // angle between small directions
        CHECK(
            std::abs(angle(vec3dp{1.0e-9, 0.0, 0.0, 0.0}, vec3dp{0.0, 1.0e-9, 0.0, 0.0}) -
                     0.5 * pi) < scaled_tol(1.0e-12));
        CHECK(std::abs(angle(vec2dp{1.0e-9, 0.0, 0.0}, vec2dp{0.0, 1.0e-9, 0.0}) -
                       0.5 * pi) < scaled_tol(1.0e-12));
        CHECK_THROWS(angle(vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{1.0, 0.0, 0.0, 0.0}));
    }
    TEST_CASE("pga2dp / pga3dp: reading a motion off a motor -- the shortest motion")
    {
        // rlog() reads the full angle in (-2 pi, 2 pi] and -M a full turn off;
        // rlog_shortest() reads the motion's shortest representative, [-pi, pi], the
        // same for M and -M
        auto yaw = [](value_t a) {
            return rexp(0.5 * bivec3dp{0.0, 0.0, a, 0.0, 0.0, 0.0});
        };
        value_t const deg = pi / 180.0;
        for (auto const& [a, e] :
             {std::pair{90.0, 90.0}, std::pair{270.0, -90.0}, std::pair{359.0, -1.0},
              std::pair{361.0, 1.0}, std::pair{450.0, 90.0}, std::pair{-200.0, 160.0}}) {
            CAPTURE(a);
            auto const Y = yaw(a * deg);
            CHECK(std::abs(2.0 * rlog_shortest(Y).vz - e * deg) < scaled_tol(1.0e-12));
            CHECK(std::abs(2.0 * rlog_shortest(mvec3dp_e(-Y)).vz - e * deg) <
                  scaled_tol(1.0e-12));
            auto const R = get_motor(vec2dp{0.0, 0.0, 1.0}, a * deg);
            CHECK(std::abs(2.0 * rlog_shortest(R).z - e * deg) < scaled_tol(1.0e-12));
            CHECK(std::abs(2.0 * rlog_shortest(mvec2dp_u(-R)).z - e * deg) <
                  scaled_tol(1.0e-12));
        }
        // the shortest generator still generates the motion, a screw included
        bivec3dp const L =
            unitize(join(vec3dp{1.0, 2.0, 0.5, 1.0}, vec3dp{1.3, 1.6, 1.4, 1.0}));
        for (value_t const a : {0.4, 2.0, 3.5, 6.0, 9.0}) {
            auto const S = get_motor(L, a, 0.7);
            CHECK(is_same_motion(rexp(rlog_shortest(S)), S));
            auto const P = get_motor(vec2dp{1.0, 2.0, 1.0}, a);
            CHECK(is_same_motion(rexp(rlog_shortest(P)), P));
        }
    }

    TEST_CASE("pga2dp / pga3dp: reading a motion off a motor -- the error between two")
    {
        fmt::println("pga2dp / pga3dp: motion_error_body / motion_error_world");

        // A roll of 0.01 under a heading psi, M = Y(psi) R(0.01): the error from Y in
        // body axes is the roll, at every heading. The difference of the ABSOLUTE
        // logarithms is not (the falsification): the log of a product is not the sum
        // of the logs, and the roll reads turned by psi / 2 and scaled by
        // (psi / 2) / sin(psi / 2) -- 311 times too large at 359 degrees.
        value_t const deg = pi / 180.0, eps_roll = 0.01;
        auto yaw = [](value_t a) {
            return rexp(0.5 * bivec3dp{0.0, 0.0, a, 0.0, 0.0, 0.0});
        };
        auto const R = rexp(0.5 * bivec3dp{eps_roll, 0.0, 0.0, 0.0, 0.0, 0.0});
        value_t worst_rel = 0.0, worst_abs = 0.0;
        for (value_t const psi : {0.0, 90.0, 180.0, 270.0, 350.0, 359.0, 365.0}) {
            auto const Y = yaw(psi * deg);
            auto const M = rgpr(Y, R);
            bivec3dp const e = motion_error_body(Y, M);
            worst_rel = std::max(
                worst_rel,
                equivariance::max_diff(e, bivec3dp{eps_roll, 0.0, 0.0, 0.0, 0.0, 0.0}));
            bivec3dp const d = 2.0 * rlog(M) - 2.0 * rlog(Y);
            worst_abs = std::max(worst_abs, std::hypot(d.vx, d.vy) / eps_roll);
            // what the errors mean: M = M_ref (x) rexp(e_b / 2) = rexp(e_w / 2) (x) M_ref
            CHECK(is_same_motion(rgpr(Y, rexp(0.5 * e)), M));
            CHECK(is_same_motion(rgpr(rexp(0.5 * motion_error_world(Y, M)), Y), M));
        }
        CHECK(worst_rel < scaled_tol(1.0e-14));
        CHECK(worst_abs > 100.0);
        fmt::println(
            "    the roll from the relative motor: off by {:.1e}; from the absolute "
            "logarithms: up to {:.0f} times the roll",
            worst_rel, worst_abs);

        // THE EQUIVARIANCE PATTERN (ga_test_equivariance.hpp): the whole scene turned by
        // 0, 90, 180, 270, 365 and 719 degrees about a vertical axis off the origin. The
        // body error does not change, the world error turns with the scene; the
        // difference of absolute logarithms does neither.
        bivec3dp const L1 =
            unitize(join(vec3dp{1.0, 2.0, 0.5, 1.0}, vec3dp{1.3, 1.6, 1.4, 1.0}));
        bivec3dp const L2 =
            unitize(join(vec3dp{-0.5, 0.2, 0.0, 1.0}, vec3dp{0.1, 0.9, 0.3, 1.0}));
        std::vector<mvec3dp_e> const scene3{get_motor(L1, 0.8, 0.3),
                                            get_motor(L2, 2.6, -0.4)};
        auto body3 = [](std::vector<mvec3dp_e> const& m) {
            return motion_error_body(m[0], m[1]);
        };
        auto world3 = [](std::vector<mvec3dp_e> const& m) {
            return motion_error_world(m[0], m[1]);
        };
        auto absolute3 = [](std::vector<mvec3dp_e> const& m) {
            return bivec3dp(2.0 * rlog(m[1]) - 2.0 * rlog(m[0]));
        };
        CHECK(equivariance::body_invariance3dp(body3, scene3) < scaled_tol(1.0e-12));
        CHECK(equivariance::world_covariance3dp(world3, scene3) < scaled_tol(1.0e-12));
        CHECK(equivariance::body_invariance3dp(absolute3, scene3) > 0.1);
        CHECK(equivariance::world_covariance3dp(absolute3, scene3) > 0.1);
        std::vector<mvec2dp_u> const scene2{get_motor(vec2dp{1.0, 2.0, 1.0}, 0.8),
                                            get_motor(vec2dp{-0.5, 0.3, 1.0}, 2.6)};
        auto body2 = [](std::vector<mvec2dp_u> const& m) {
            return motion_error_body(m[0], m[1]);
        };
        auto world2 = [](std::vector<mvec2dp_u> const& m) {
            return motion_error_world(m[0], m[1]);
        };
        auto absolute2 = [](std::vector<mvec2dp_u> const& m) {
            return vec2dp(2.0 * rlog(m[1]) - 2.0 * rlog(m[0]));
        };
        CHECK(equivariance::body_invariance2dp(body2, scene2) < scaled_tol(1.0e-12));
        CHECK(equivariance::world_covariance2dp(world2, scene2) < scaled_tol(1.0e-12));
        CHECK(equivariance::body_invariance2dp(absolute2, scene2) > 0.1);
        CHECK(equivariance::world_covariance2dp(absolute2, scene2) > 0.1);
        fmt::println(
            "    turned scenes: body error invariant to {:.1e}, world error covariant "
            "to {:.1e}; absolute logs off by {:.2f}",
            equivariance::body_invariance3dp(body3, scene3),
            equivariance::world_covariance3dp(world3, scene3),
            equivariance::body_invariance3dp(absolute3, scene3));
        fmt::println("");
    }

    TEST_CASE("pga2dp / pga3dp: reading a motion off a motor -- following the turns")
    {
        fmt::println(
            "pga2dp / pga3dp: rlog_continued follows a heading through four turns");

        // A heading growing by 37 degrees per read, about 4 turns, and one falling by 23
        // per read: rlog_continued, fed its own previous value, reads the accumulated
        // angle; rlog alone wraps (the falsification). A screw keeps its axis and pitch.
        value_t const deg = pi / 180.0;
        bivec3dp const Lz =
            unitize(join(vec3dp{0.7, -0.4, 0.0, 1.0}, vec3dp{0.7, -0.4, 1.0, 1.0}));
        for (value_t const step : {37.0, -23.0}) {
            CAPTURE(step);
            bivec3dp L3{};
            vec2dp L2{};
            value_t worst = 0.0, worst_plain = 0.0;
            for (int k = 1; k <= 40; ++k) {
                value_t const psi = k * step * deg;
                auto const S =
                    get_motor(Lz, psi, value_t(0.25)); // a screw about a vertical axis
                L3 = rlog_continued(S, L3);
                CHECK(is_same_motion(rexp(L3), S));
                auto const P = get_motor(vec2dp{1.0, 2.0, 1.0}, psi);
                L2 = rlog_continued(P, L2);
                CHECK(is_same_motion(rexp(L2), P));
                worst = std::max(
                    {worst, std::abs(2 * L3.vz - psi), std::abs(2 * L2.z - psi)});
                worst_plain = std::max(worst_plain, std::abs(2 * rlog(S).vz - psi));
            }
            CHECK(worst < scaled_tol(1.0e-12));
            CHECK(worst_plain > 6.0); // whole turns lost
            fmt::println(
                "    {:+.0f} deg per read, 40 reads: the continued angle off by {:.1e} "
                "rad, rlog alone by up to {:.1f}",
                step, worst, worst_plain);
        }
        // exactly at whole turns (a read every 90 degrees) the motor is +-identity and
        // has no axis; the turns continue along the previous axis. Exact for a rotation
        // and for a screw, whose translation runs along the axis
        bivec3dp L3{};
        vec2dp L2{};
        for (int k = 1; k <= 41; ++k) {
            auto const S = get_motor(Lz, k * 90 * deg, value_t(0.25));
            L3 = rlog_continued(S, L3);
            CHECK(is_same_motion(rexp(L3), S));
            auto const P = get_motor(vec2dp{1.0, 2.0, 1.0}, k * 90 * deg);
            L2 = rlog_continued(P, L2);
            CHECK(is_same_motion(rexp(L2), P));
        }
        CHECK(std::abs(2.0 * L3.vz - 41 * 90.0 * deg) < scaled_tol(1.0e-12));
        CHECK(std::abs(2.0 * L2.z - 41 * 90.0 * deg) < scaled_tol(1.0e-12));
        // a translation, with no turns behind it, is rlog's
        auto const T = get_motor(vec3dp{0.4, -1.1, 0.3, 0.0});
        CHECK(rlog_continued(T, bivec3dp{}) == rlog(T));
        auto const T2 = get_motor(vec2dp{0.4, -1.1, 0.0});
        CHECK(rlog_continued(T2, vec2dp{}) == rlog(T2));
        fmt::println("");
    }

    TEST_CASE("pga3dp: the turn of a motor about a direction (swing and twist)")
    {
        fmt::println("pga3dp: the turn of a motor about a direction (swing and twist)");
        // A motor BUILT as a twist about the body's own axis a, then a swing about an
        // axis perpendicular to a, then a translation: turn_about reads the twist back,
        // and the carried axis is where the swing alone puts it.
        vec3dp const a{0.0, 0.0, 1.0, 0.0};
        auto axis_line = [](vec3dp const& dir) {
            return unitize(join(O_3dp, O_3dp + dir));
        };
        value_t worst = 0.0, worst_swing = 0.0;
        for (value_t twist : {-3.0, -1.7, -0.4, 0.0, 0.3, 1.2, 2.9})
            for (value_t swing : {0.0, 0.5, 1.4, 2.6})
                for (value_t dir : {0.0, 1.1, 4.0}) {
                    vec3dp const perp{std::cos(dir), std::sin(dir), 0.0, 0.0};
                    auto const W = get_motor(axis_line(a), twist);
                    auto const S = get_motor(axis_line(perp), swing);
                    auto const T = get_motor(vec3dp{0.3, -0.7, 0.2, 0.0});
                    auto const M = rgpr(T, rgpr(S, W));
                    worst = std::max(worst, std::abs(turn_about(M, a) - twist));
                    // the other sheet and a scaled axis read alike
                    worst =
                        std::max(worst, std::abs(turn_about(mvec3dp_e(-M), a) - twist));
                    worst = std::max(
                        worst,
                        std::abs(turn_about(M, vec3dp{0.0, 0.0, 2.5, 0.0}) - twist));
                    // about the opposite direction the turn is the opposite one
                    worst = std::max(
                        worst,
                        std::abs(turn_about(M, vec3dp{0.0, 0.0, -1.0, 0.0}) + twist));
                    vec3dp const d = move3dp(a, M), d_s = move3dp(a, S);
                    worst_swing =
                        std::max({worst_swing, std::abs(d.x - d_s.x),
                                  std::abs(d.y - d_s.y), std::abs(d.z - d_s.z)});
                }
        fmt::println("    84 motors, twist then swing then a translation: the twist "
                     "read back to {:.1e} rad, the carried axis where the swing puts it "
                     "to {:.1e}",
                     worst, worst_swing);
        CHECK(worst < scaled_tol(1.0e-13));
        CHECK(worst_swing < scaled_tol(1.0e-14));

        // A pure rotation about the direction reads its own angle, reduced to the
        // shortest: 3.5 rad about a is -(2 pi - 3.5)
        CHECK(turn_about(get_motor(axis_line(a), value_t(3.5)), a) ==
              doctest::Approx(3.5 - 2.0 * pi).epsilon(scaled_tol(1.0e-13)));
        // ...and one about a perpendicular axis has no turn about a at all
        CHECK(std::abs(turn_about(
                  get_motor(axis_line(vec3dp{1.0, 0.0, 0.0, 0.0}), value_t(1.3)), a)) <
              scaled_tol(1.0e-15));
        // a direction is asked for
        CHECK_THROWS((void)turn_about(get_motor(axis_line(a), value_t(0.4)),
                                      vec3dp{0.0, 0.0, 0.0, 1.0}));

        // THE EQUIVARIANCE PATTERN: the turn of the motor from frame 0 to frame 1 about
        // frame 0's own axis is a body-frame reading and does not change when the
        // whole scene is turned; the turn of the absolute motor does.
        bivec3dp const L1 =
            unitize(join(vec3dp{1.0, 2.0, 0.5, 1.0}, vec3dp{1.3, 1.6, 1.4, 1.0}));
        bivec3dp const L2 =
            unitize(join(vec3dp{-0.5, 0.2, 0.0, 1.0}, vec3dp{0.1, 0.9, 0.3, 1.0}));
        std::vector<mvec3dp_e> const scene{get_motor(L1, 0.8, 0.3),
                                           get_motor(L2, 2.6, -0.4)};
        auto relative = [&](std::vector<mvec3dp_e> const& m) {
            return bivec3dp{
                turn_about(rgpr(rrev(m[0]), m[1]), a), 0.0, 0.0, 0.0, 0.0, 0.0};
        };
        auto absolute = [&](std::vector<mvec3dp_e> const& m) {
            return bivec3dp{turn_about(m[1], a), 0.0, 0.0, 0.0, 0.0, 0.0};
        };
        CHECK(equivariance::body_invariance3dp(relative, scene) < scaled_tol(1.0e-12));
        CHECK(equivariance::body_invariance3dp(absolute, scene) > 0.1);
        fmt::println("");
    }

    TEST_CASE("pga2dp / pga3dp: screw_axis reads the motion, not the motor's sheet")
    {
        fmt::println("pga2dp / pga3dp: screw_axis of a motor and of its negative");

        // M and -M are one motion: the sandwich is quadratic in M. FAILING: the screw
        // read through rlog(), what screw_axis() did until 2026-10-28, gives a quarter
        // turn about l for M and three quarters about -l for -M. WORKING: screw_axis()
        // reads the shortest representative and gives one answer for the one motion.
        value_t const deg = pi / 180.0;
        bivec3dp const l =
            unitize(wdg(vec3dp{0.3, -0.2, 0.5, 1.0}, vec3dp{0.6, 0.8, 0.0, 0.0}));
        mvec3dp_e const M = get_motor(l, 90.0 * deg, 0.35);
        mvec3dp_e const Mn{-M};
        REQUIRE(is_same_motion(M, Mn));
        auto const old_p = screw_axis(bivec3dp(2.0 * rlog(M)));
        auto const old_n = screw_axis(bivec3dp(2.0 * rlog(Mn)));
        CHECK(std::abs(old_p.angle - 90.0 * deg) < scaled_tol(1.0e-12));
        CHECK(std::abs(old_n.angle - 270.0 * deg) < scaled_tol(1.0e-12));
        CHECK(is_close(old_n.axis, bivec3dp(-old_p.axis)));
        auto const sp = screw_axis(M), sn = screw_axis(Mn);
        CHECK(std::abs(sp.angle - 90.0 * deg) < scaled_tol(1.0e-12));
        CHECK(std::abs(sn.angle - sp.angle) < scaled_tol(1.0e-12));
        CHECK(std::abs(sn.dist - sp.dist) < scaled_tol(1.0e-12));
        CHECK(std::abs(sp.dist - 0.35) < scaled_tol(1.0e-12));
        CHECK(is_close(sn.axis, sp.axis));
        CHECK(is_same_motion(get_motor(sn.axis, sn.angle, sn.dist), M));
        // a screw built past a half turn comes back as its complement about the reversed
        // axis, with the translation along that axis: the same motion
        auto const s270 = screw_axis(get_motor(l, 270.0 * deg, 0.35));
        CHECK(std::abs(s270.angle - 90.0 * deg) < scaled_tol(1.0e-12));
        CHECK(is_close(s270.axis, bivec3dp(-l)));
        CHECK(std::abs(s270.dist + 0.35) < scaled_tol(1.0e-12));
        CHECK(is_same_motion(get_motor(s270.axis, s270.angle, s270.dist),
                             get_motor(l, 270.0 * deg, 0.35)));
        // the same in the plane
        mvec2dp_u const P = get_motor(vec2dp{1.0, 2.0, 1.0}, 90.0 * deg);
        mvec2dp_u const Pn{-P};
        auto const old2 = screw_axis(vec2dp(2.0 * rlog(Pn)));
        CHECK(std::abs(old2.angle + 270.0 * deg) < scaled_tol(1.0e-12));
        auto const s2 = screw_axis(P), s2n = screw_axis(Pn);
        CHECK(std::abs(s2.angle - 90.0 * deg) < scaled_tol(1.0e-12));
        CHECK(std::abs(s2n.angle - 90.0 * deg) < scaled_tol(1.0e-12));
        CHECK(is_close(s2n.centre, vec2dp{1.0, 2.0, 1.0}));
        fmt::println(
            "    failing (rlog):       M reads {:.0f} deg, -M {:.0f} deg about the "
            "reversed axis; plane {:.0f} / {:.0f} deg",
            old_p.angle / deg, old_n.angle / deg,
            screw_axis(vec2dp(2.0 * rlog(P))).angle / deg, old2.angle / deg);
        fmt::println("    working (screw_axis): M and -M read {:.0f} / {:.0f} deg; plane "
                     "{:.0f} / {:.0f} deg",
                     sp.angle / deg, sn.angle / deg, s2.angle / deg, s2n.angle / deg);
        fmt::println("");
    }

    TEST_CASE("pga2dp / pga3dp: the rate of a motor and the rate of its generator")
    {
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the rates are central differences at "
                    "h = 1e-6, below float's resolution");
            return;
        }
        fmt::println("pga2dp / pga3dp: the rate of a motor against the rate of its "
                     "generator");

        // M(t) = rexp(1/2 B(t)) (x) M_0 in the world frame, M_0 (x) rexp(1/2 B(t)) in the
        // body frame, with B(t) = B_0 + t B_1 (ga_docu.pdf, "Motion in PGA"). The rate of
        // the motor is DEFINED by Mdot = 1/2 Omega_w (x) M = 1/2 M (x) Omega_b, and it is
        // the rate of the generator, Bdot = B_1, only where B and Bdot commute: a FIXED
        // SCREW AXIS (rotation about and translation along one line), or translations in
        // any directions. Otherwise, to first order in B,
        //
        //     Omega_w = Bdot + 1/2 rcmt(B, Bdot) + ...
        //     Omega_b = Bdot - 1/2 rcmt(B, Bdot) + ...
        //
        // -- opposite signs, since the exponential stands on opposite sides of M_0. Here
        // the rates are taken from the motor itself, by central differences, Omega_w =
        // 2 Mdot rrev(M) and Omega_b = 2 rrev(M) Mdot. Each formula is checked by its
        // ORDER: halving B_0 must cut its residual by ~4 (second order); the uncorrected
        // Bdot and the wrong sign stay first order (~2).
        value_t const h = 1.0e-6;
        mvec3dp_e const M0 = get_motor(
            unitize(wdg(vec3dp{0.2, 0.1, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0})), 0.7);
        auto n3 = [](bivec3dp const& b) {
            return std::sqrt(value_t(bulk_nrm_sq(b) + weight_nrm_sq(b)));
        };
        // the four residuals of one (B_0, B_1): world against Bdot and against the
        // corrected form, body likewise
        auto residuals3 = [&](bivec3dp const& B0, bivec3dp const& B1) {
            auto Mw = [&](value_t t) { return rgpr(rexp(0.5 * (B0 + t * B1)), M0); };
            auto Mb = [&](value_t t) { return rgpr(M0, rexp(0.5 * (B0 + t * B1))); };
            mvec3dp_e const dMw = (0.5 / h) * (Mw(h) - Mw(-h));
            mvec3dp_e const dMb = (0.5 / h) * (Mb(h) - Mb(-h));
            bivec3dp const Ow = gr2(2.0 * rgpr(dMw, rrev(Mw(0.0))));
            bivec3dp const Ob = gr2(2.0 * rgpr(rrev(Mb(0.0)), dMb));
            bivec3dp const c = rcmt(B0, B1);
            return std::array<value_t, 6>{n3(Ow - B1),           n3(Ow - B1 - 0.5 * c),
                                          n3(Ow - B1 + 0.5 * c), n3(Ob - B1),
                                          n3(Ob - B1 + 0.5 * c), n3(Ob - B1 - 0.5 * c)};
        };
        bivec3dp const l =
            unitize(wdg(vec3dp{0.3, -0.2, 0.0, 1.0}, vec3dp{0.6, 0.8, 0.0, 0.0}));
        bivec3dp const z0 = unitize(wdg(O_3dp, vec3dp{0.0, 0.0, 1.0, 0.0}));
        bivec3dp const z1 =
            unitize(wdg(vec3dp{0.5, 0.0, 0.0, 1.0}, vec3dp{0.0, 0.0, 1.0, 0.0}));
        struct case3 {
            char const* name;
            bivec3dp B0, B1;
            bool commute;
        };
        std::vector<case3> const cases{
            {"one screw axis, two pitches", 2.0 * rlog(get_motor(l, 0.4, 0.3)),
             2.0 * rlog(get_motor(l, 1.2, -0.5)), true},
            {"translations in two directions",
             2.0 * rlog(get_motor(vec3dp{0.4, -1.1, 0.3, 0.0})),
             2.0 * rlog(get_motor(vec3dp{-0.2, 0.5, 0.7, 0.0})), true},
            {"rotations about two parallel axes", 0.4 * z0, 1.2 * z1, false},
            {"a general screw and rate", bivec3dp{0.36, 0.16, -0.12, 0.08, -0.2, 0.24},
             bivec3dp{0.3, -0.2, 0.5, 0.1, 0.4, -0.2}, false}};
        fmt::println("    3D, |B_0| as given; residual of each formula (and its ratio on "
                     "halving B_0)");
        fmt::println("    {:38s} {:>9s}  {:>17s}  {:>17s}  {:>17s}  {:>17s}", "motion",
                     "rcmt", "Omega_w - Bdot", "... - 1/2 rcmt", "Omega_b - Bdot",
                     "... + 1/2 rcmt");
        for (auto const& k : cases) {
            CAPTURE(k.name);
            auto const r1 = residuals3(k.B0, k.B1);
            auto const r2 = residuals3(0.5 * k.B0, k.B1);
            value_t const c = n3(rcmt(k.B0, k.B1));
            if (k.commute) {
                // B and Bdot commute: the rate of the motor IS the rate of the generator
                CHECK(c < 1.0e-15);
                for (value_t const r : r1)
                    CHECK(r < 1.0e-8);
            }
            else {
                CHECK(c > 0.05);
                CHECK(r1[0] / r2[0] < 2.5); // Omega_w = Bdot: first order
                CHECK(r1[1] / r2[1] > 3.5); // Omega_w = Bdot + 1/2 rcmt: second order
                CHECK(r1[2] / r2[2] < 2.5); // the wrong sign: first order
                CHECK(r1[3] / r2[3] < 2.5); // Omega_b = Bdot: first order
                CHECK(r1[4] / r2[4] > 3.5); // Omega_b = Bdot - 1/2 rcmt: second order
                CHECK(r1[5] / r2[5] < 2.5); // the wrong sign: first order
            }
            fmt::println(
                "    {:38s} {:9.2e}  {:9.2e} ({:4.1f})  {:9.2e} ({:4.1f})  {:9.2e} "
                "({:4.1f})  {:9.2e} ({:4.1f})",
                k.name, c, r1[0], r1[0] / r2[0], r1[1], r1[1] / r2[1], r1[3],
                r1[3] / r2[3], r1[4], r1[4] / r2[4]);
        }
        // both rates of ONE motor are one velocity in two frames: Omega_w = M Omega_b
        // rrev(M)
        {
            bivec3dp const B0 = cases[3].B0, B1 = cases[3].B1;
            auto M = [&](value_t t) { return rgpr(rexp(0.5 * (B0 + t * B1)), M0); };
            mvec3dp_e const dM = (0.5 / h) * (M(h) - M(-h));
            bivec3dp const Ow = gr2(2.0 * rgpr(dM, rrev(M(0.0))));
            bivec3dp const Ob = gr2(2.0 * rgpr(rrev(M(0.0)), dM));
            CHECK(n3(Ow - move3dp(Ob, M(0.0))) < 1.0e-8);
        }

        // 2D: the generators are vectors, and se(2) has no screw -- a rotation and a
        // translation never commute; rotations about one point do, and translations
        mvec2dp_u const P0 = get_motor(vec2dp{0.3, 0.2, 1.0}, 0.6);
        auto n2 = [](vec2dp const& v) {
            return std::sqrt(value_t(bulk_nrm_sq(v) + weight_nrm_sq(v)));
        };
        auto residuals2 = [&](vec2dp const& B0, vec2dp const& B1) {
            auto Mw = [&](value_t t) { return rgpr(rexp(0.5 * (B0 + t * B1)), P0); };
            auto Mb = [&](value_t t) { return rgpr(P0, rexp(0.5 * (B0 + t * B1))); };
            mvec2dp_u const dMw = (0.5 / h) * (Mw(h) - Mw(-h));
            mvec2dp_u const dMb = (0.5 / h) * (Mb(h) - Mb(-h));
            vec2dp const Ow = gr1(2.0 * rgpr(dMw, rrev(Mw(0.0))));
            vec2dp const Ob = gr1(2.0 * rgpr(rrev(Mb(0.0)), dMb));
            vec2dp const c = rcmt(B0, B1);
            return std::array<value_t, 4>{n2(Ow - B1), n2(Ow - B1 - 0.5 * c), n2(Ob - B1),
                                          n2(Ob - B1 + 0.5 * c)};
        };
        struct case2 {
            char const* name;
            vec2dp B0, B1;
            bool commute;
        };
        std::vector<case2> const cases2{
            {"rotations about one point", 0.4 * vec2dp{0.5, -0.3, 1.0},
             1.2 * vec2dp{0.5, -0.3, 1.0}, true},
            {"translations in two directions", vec2dp{0.4, -1.1, 0.0},
             vec2dp{-0.2, 0.5, 0.0}, true},
            {"a rotation and a translation", 0.4 * vec2dp{0.5, -0.3, 1.0},
             vec2dp{0.4, 1.0, 0.0}, false},
            {"rotations about two points", 0.4 * vec2dp{0.5, -0.3, 1.0},
             1.2 * vec2dp{-0.2, 0.4, 1.0}, false}};
        fmt::println("    2D (no screw: a rotation and a translation never commute)");
        for (auto const& k : cases2) {
            CAPTURE(k.name);
            auto const r1 = residuals2(k.B0, k.B1);
            auto const r2 = residuals2(0.5 * k.B0, k.B1);
            value_t const c = n2(rcmt(k.B0, k.B1));
            if (k.commute) {
                CHECK(c < 1.0e-15);
                for (value_t const r : r1)
                    CHECK(r < 1.0e-8);
            }
            else {
                CHECK(c > 0.05);
                CHECK(r1[0] / r2[0] < 2.5);
                CHECK(r1[1] / r2[1] > 3.5);
                CHECK(r1[2] / r2[2] < 2.5);
                CHECK(r1[3] / r2[3] > 3.5);
            }
            fmt::println(
                "    {:38s} {:9.2e}  {:9.2e} ({:4.1f})  {:9.2e} ({:4.1f})  {:9.2e} "
                "({:4.1f})  {:9.2e} ({:4.1f})",
                k.name, c, r1[0], r1[0] / r2[0], r1[1], r1[1] / r2[1], r1[2],
                r1[2] / r2[2], r1[3], r1[3] / r2[3]);
        }
        fmt::println("");
    }

    TEST_CASE("pga2dp / pga3dp: rsqrt follows rlog at the far root; anti-parallel lines")
    {
        // rsqrt(M) == rexp(rlog(M) / 2) (the library's contract, since 2026-12-22):
        // within 64 eps of -I -- a full turn, whose centre or axis M does not determine
        // -- the motor -M, the same motion, is rooted, so rsqrt(-I) == I. Until then the
        // far root threw (M + I has no weight to unitize) and a motor 1e-9 rad short of a
        // full turn came back 1e-9 off. The root carries the reading's conditioning, the
        // rounding times phi / sin(phi): ~6e5 at 1e-5 rad short of a full turn.
        if constexpr (!value_t_is_double) {
            MESSAGE(
                "skipped with value_t = float: the band and the tolerances are placed "
                "in double's units");
            return;
        }
        bivec3dp const L =
            unitize(join(vec3dp{1.0, 2.0, 0.5, 1.0}, vec3dp{1.3, 1.6, 1.4, 1.0}));
        vec2dp const P{1.0, 2.0, 1.0};
        for (double const s : {1.0, -1.0}) {
            CAPTURE(s);
            for (auto const& [a, tol] :
                 {std::pair{0.3, 1.0e-12}, std::pair{pi, 1.0e-12},
                  std::pair{2.0 * pi - 1.0e-5, 1.0e-9},
                  std::pair{2.0 * pi - 1.0e-9, 1.0e-12}, std::pair{2.0 * pi, 1.0e-12},
                  std::pair{2.0 * pi + 1.0e-9, 1.0e-12}}) {
                CAPTURE(a);
                auto const M3 = s * get_motor(L, a);
                auto const S3 = rsqrt(M3);
                CHECK(is_same_motion(rgpr(S3, S3), M3, tol));
                CHECK(is_same_motion(S3, rexp(0.5 * rlog(M3)), tol));
                auto const M2 = s * get_motor(P, a);
                auto const S2 = rsqrt(M2);
                CHECK(is_same_motion(rgpr(S2, S2), M2, tol));
                CHECK(is_same_motion(S2, rexp(0.5 * rlog(M2)), tol));
            }
        }
        // FALSIFICATION: pga2dp's closed form without the far-root rule, the
        // pre-2026-12-22 rsqrt: 1e-9 short of a full turn its square misses the motion
        auto const Mo = get_motor(P, 2.0 * pi - 1.0e-9);
        auto const So = unitize(Mo + pscalar2dp(1.0));
        CHECK_FALSE(is_same_motion(rgpr(So, So), Mo));
        // anti-parallel lines: carrying one onto the other takes a half turn about an
        // undetermined axis, refused (until 2026-12-22 by accident, from inside rsqrt)
        CHECK_THROWS_AS(get_motor_from_lines(L, bivec3dp(-L)), std::invalid_argument);
        auto const Ld = bivec3dp(-move3dp(L, get_motor(vec3dp{0.0, 0.0, 1.0, 0.0})));
        CHECK_THROWS_AS(get_motor_from_lines(L, Ld), std::invalid_argument);
        // a line turned by pi - 1e-3, outside the band, is still carried with its
        // orientation
        auto const L1 = move3dp(x_axis_3dp, get_motor(z_axis_3dp, pi - 1.0e-3));
        CHECK(is_close(move3dp(x_axis_3dp, get_motor_from_lines(x_axis_3dp, L1)), L1,
                       1.0e-12));
    }

    TEST_CASE("pga2dp / pga3dp: the root of a motor does not depend on its scale")
    {
        // a multiple of a motor is the same motion, and rlog() reads it so; its root,
        // rexp(rlog(M) / 2), is therefore the unit motor's root. Until 2026-12-24 the
        // closed form of the near sheet took M as it came: of 1.001 M the root was 9e-5
        // off, of 2 M 6e-2
        auto const off = [](auto const& a, auto const& b) {
            using M = std::decay_t<decltype(b)>;
            return std::sqrt(double(value_t(hd::ga::detail::coeff_sq(M(a - b)))));
        };
        double const tol = 100.0 * double(eps);
        auto const check = [&](auto const& gen, auto const& unit) {
            for (double const half : {0.0, 1.0e-3, 0.4, 1.2, 2.0}) {
                auto const M = gen(half);
                auto const S = rsqrt(M);
                CAPTURE(half);
                CHECK(off(rgpr(S, S), M) < tol);
                for (double const k : {1.0e-6, 0.1, 1.001, 2.0, 1.0e6}) {
                    CAPTURE(k);
                    auto const Sk = rsqrt(value_t(k) * M);
                    CHECK(off(Sk, S) < tol);
                    CHECK(std::abs(unit(Sk) - 1.0) < tol);
                    // near a full turn the far sheet amplifies the motor's rounding
                    double const far_tol = (half == 1.0e-3) ? 1.0e3 * tol : tol;
                    CHECK(off(rsqrt(value_t(-k) * M), rsqrt(value_t(-1.0) * M)) <
                          far_tol);
                    CHECK(off(Sk, rexp(value_t(0.5) * rlog(value_t(k) * M))) < tol);
                }
            }
        };
        // a screw 3dp, a translation at half == 0, and its plane twin
        check(
            [](double half) {
                value_t const a = value_t(half);
                return rexp(bivec3dp{a * value_t(0.36), a * value_t(0.48),
                                     a * value_t(0.8), 0.4, -0.1, 0.2});
            },
            [](mvec3dp_e const& M) { return double(value_t(weight_nrm(M))); });
        check([](double half) { return rexp(vec2dp{0.4, -0.2, value_t(half)}); },
              [](mvec2dp_u const& M) { return double(value_t(weight_nrm(M))); });
        // FALSIFICATION: the closed form on 2 M
        auto const M = rexp(vec2dp{0.4, -0.2, 0.4});
        auto const wrong = unitize(value_t(2.0) * M + pscalar2dp(1.0));
        CHECK(off(wrong, rsqrt(M)) > 1.0e-2);
    }

    TEST_CASE("pga3dp: a screw in small steps keeps its scalar part")
    {
        // rexp() of a screw has the scalar part -d sin(phi). Dropped where phi d is small
        // -- until 2026-12-24 below 5 machine epsilons -- it is a rounding error of one
        // step but has the same sign in all of them: a point moved by the product is
        // right, a line's moment is off by twice the sum along its direction, and
        // unitize() does not restore it. In float 4.6e-4 after 1000 steps, now 8e-7
        double const an = std::sqrt(1.0 + 4.0 + 0.25);
        std::array<double, 3> const a{1.0 / an, 2.0 / an, -0.5 / an}, q{0.3, -0.7, 0.4};
        std::array<double, 3> const m{q[1] * a[2] - q[2] * a[1],
                                      q[2] * a[0] - q[0] * a[2],
                                      q[0] * a[1] - q[1] * a[0]};
        auto const gen = [&](double phi, double d) { // half angle, half distance
            return bivec3dp{value_t(phi * a[0]),
                            value_t(phi * a[1]),
                            value_t(phi * a[2]),
                            value_t(phi * m[0] + d * a[0]),
                            value_t(phi * m[1] + d * a[1]),
                            value_t(phi * m[2] + d * a[2])};
        };
        // one call, against the closed form in double, from the logarithm's floor up; the
        // bulk's size is that of the distance
        for (double phi = 1.0e-20; phi < 1.0; phi *= 7.3) {
            for (double d = 1.0e-6; d < 1.0e5; d *= 7.3) {
                CAPTURE(phi);
                CAPTURE(d);
                auto const M = rexp(gen(phi, d));
                double const tol = 10.0 * double(eps);
                if (phi * d > 1.0e-14)
                    CHECK(std::abs(double(M.c0) + d * std::sin(phi)) <
                          tol * (d * std::sin(phi) + phi));
                double const si = std::sin(phi), co = std::cos(phi);
                CHECK(std::abs(double(M.c4) - (m[0] * si + d * co * a[0])) <
                      tol * (d + 1.0));
                CHECK(std::abs(double(M.c5) - (m[1] * si + d * co * a[1])) <
                      tol * (d + 1.0));
                CHECK(std::abs(double(M.c6) - (m[2] * si + d * co * a[2])) <
                      tol * (d + 1.0));
            }
        }
        // the steps
        auto const whole = rexp(gen(0.5, 0.5));
        vec3dp const P{0.5, -0.3, 0.8, 1.0};
        bivec3dp const L = wdg(P, vec3dp{0.6, 0.0, 0.8, 0.0});
        auto const off = [](auto const& x, auto const& y) {
            using X = std::decay_t<decltype(y)>;
            return std::sqrt(double(value_t(hd::ga::detail::coeff_sq(X(x - y)))));
        };
        for (int const n : {1000, 3000}) {
            CAPTURE(n);
            auto const step = rexp(gen(0.5 / n, 0.5 / n));
            mvec3dp_e M(scalar3dp(0.0), bivec3dp{}, pscalar3dp(1.0));
            for (int i = 0; i < n; ++i)
                M = rgpr(step, M);
            M = unitize(M);
            CHECK(off(move3dp(P, M), move3dp(P, whole)) < per_precision(1.0e-12, 1.0e-5));
            CHECK(off(move3dp(L, M), move3dp(L, whole)) < per_precision(1.0e-12, 1.0e-5));
        }
    }

    TEST_CASE("pga2dp / pga3dp: rlog and rsqrt over angles, pitches and distances")
    {
        // rexp(rlog(M)) and rsqrt(M)^2 against M (or -M, the same motion), relative to
        // M's size: screws (3dp) and planar motions (2dp) with half angles from 0 to the
        // far root, translations 1e-3 .. 1e3, each built exactly and as a product of
        // seven pieces (which carries rounding), on both sheets. Three regions by the
        // motor's unitized identity part c: the far root's band (1 + c <= 64 eps), near
        // it (1 + c < 1e-5, a full turn within 9e-3 rad) and away. Away and in the band
        // both round trips hold to rounding (measured at most 2.2e-14). Near the far root
        // the logarithm on the far sheet amplifies the motor's rounding (see rlog():
        // measured 3.7e-8 in 3dp, 3.6e-16 in 2dp); rsqrt() roots the far sheet through
        // it. Until 2026-12-22 rsqrt used its closed form there too, and its square came
        // back 1.9e-3 (3dp) and 3.9e-8 (2dp) off.
        if constexpr (!value_t_is_double) {
            MESSAGE(
                "skipped with value_t = float: the band and the tolerances are placed "
                "in double's units");
            return;
        }
        auto rel = [](auto const& a, auto const& b) {
            using M = std::decay_t<decltype(b)>;
            return std::sqrt(value_t(hd::ga::detail::coeff_sq(M(a - b))) /
                             value_t(hd::ga::detail::coeff_sq(b)));
        };
        auto pm = [&rel](auto const& a, auto const& b) {
            using M = std::decay_t<decltype(b)>;
            return std::min(rel(a, b), rel(a, M(-b)));
        };
        auto region_tol = [](value_t c, value_t near_tol) {
            if (1.0 + c <= 64.0 * eps) return 1.0e-12; // the band
            return (1.0 + c < 1.0e-5) ? near_tol : 1.0e-12;
        };
        double const un = std::sqrt(0.36 * 0.36 + 0.48 * 0.48 + 0.8 * 0.8);
        double const wn = std::sqrt(0.7 * 0.7 + 0.2 * 0.2 + 0.5 * 0.5);
        for (double const phi : {0.0, 1.0e-12, 1.0e-8, 1.0e-4, 0.3, 1.5, 3.0, pi - 1.0e-4,
                                 pi - 1.0e-8, pi - 1.0e-12}) {
            CAPTURE(phi);
            for (double const T : {0.0, 1.0e-3, 1.0, 1.0e3}) {
                CAPTURE(T);
                // 3dp: a generic screw, weight phi u, bulk T w
                bivec3dp const B(phi * 0.36 / un, phi * 0.48 / un, phi * 0.8 / un,
                                 T * 0.7 / wn, -T * 0.2 / wn, T * 0.5 / wn);
                mvec3dp_e const P3 = rexp(bivec3dp((1.0 / 7.0) * B));
                mvec3dp_e Q3 = P3;
                for (int k = 1; k < 7; ++k)
                    Q3 = mvec3dp_e(rgpr(Q3, P3));
                // 2dp: angle phi, translation T w
                vec2dp const a(T * 0.6, -T * 0.8, phi);
                mvec2dp_u const P2 = rexp(vec2dp((1.0 / 7.0) * a));
                mvec2dp_u Q2 = P2;
                for (int k = 1; k < 7; ++k)
                    Q2 = mvec2dp_u(rgpr(Q2, P2));
                for (double const s : {1.0, -1.0}) {
                    CAPTURE(s);
                    for (mvec3dp_e const M :
                         {mvec3dp_e(s * rexp(B)), mvec3dp_e(s * Q3)}) {
                        value_t const tol = region_tol(unitize(M).c7, 1.0e-6);
                        auto const S = rsqrt(M);
                        CHECK(pm(rexp(rlog(M)), M) < tol);
                        CHECK(pm(mvec3dp_e(rgpr(S, S)), M) < tol);
                    }
                    for (mvec2dp_u const M :
                         {mvec2dp_u(s * rexp(a)), mvec2dp_u(s * Q2)}) {
                        value_t const tol = region_tol(unitize(M).c3, 1.0e-11);
                        auto const S = rsqrt(M);
                        CHECK(pm(rexp(rlog(M)), M) < tol);
                        CHECK(pm(mvec2dp_u(rgpr(S, S)), M) < tol);
                    }
                }
            }
        }
        // FALSIFICATION: the closed forms rsqrt used on the far sheet until 2026-12-22,
        // on a motion 1e-4 rad (half angle) short of the far root with a translation of
        // 1e3: their squares miss the motion by more than the tolerances above
        {
            bivec3dp const B(0.36 / un * (pi - 1.0e-4), 0.48 / un * (pi - 1.0e-4),
                             0.8 / un * (pi - 1.0e-4), 1.0e3 * 0.7 / wn,
                             -1.0e3 * 0.2 / wn, 1.0e3 * 0.5 / wn);
            mvec3dp_e const M = rexp(B);
            value_t const d = 2.0 + 2.0 * M.c7;
            mvec3dp_e const A = (M + pscalar3dp(1.0)) / std::sqrt(d);
            mvec3dp_e const old = A - rgpr(A, scalar3dp(M.c0 / d));
            CHECK(pm(mvec3dp_e(rgpr(old, old)), M) > 1.0e-6); // measured 1.1e-4
            mvec2dp_u const M2 = rexp(vec2dp(600.0, -800.0, pi - 1.0e-4));
            mvec2dp_u const old2 = unitize(M2 + pscalar2dp(1.0));
            CHECK(pm(mvec2dp_u(rgpr(old2, old2)), M2) > 1.0e-11); // measured 1.7e-10
        }
    }

    TEST_CASE("pga2dp / pga3dp: rlog keeps a small rotation in float and double")
    {
        // A small rotation is a small number, not no rotation: rlog() of a motor near the
        // identity returns its generator to a few units of the last place, in the build's
        // own value_t, and rexp() of it gives the motor back -- for rotations,
        // translations and screws built by get_motor(), and for generators through
        // rexp() -- down to 5 machine epsilons of DOUBLE, 1.1e-15 rad, in every
        // precision. Below that threshold a rotation reads as none, as it always did in
        // double: so small a rotation is indistinguishable from the rounding of a
        // double-precision motor, and reading it as none keeps double results bit for
        // bit. A translation of any size is kept. Until 2026-12-23 a float build read
        // every rotation below 5 machine epsilons of FLOAT, 6.0e-7, as none, so a
        // rotation rexp() had kept was lost on the way back; pose3dp_from_motor() did the
        // same. Runs in the float build, which it is about: there 1e-7 .. 2e-15 below is
        // the fix.
        //
        // The screw's scalar part, -dist sin(phi), is second order in the motion. rexp()
        // computes it only where the generator's two parts have a product above eps, so
        // below that the round trip leaves it out: at most eps, and the point moved is
        // the same to rounding (it is not checked component-wise below).
        double const ulp = std::numeric_limits<value_t>::epsilon();
        // got within n units of the last place of ref (a zero ref asks for an exact 0)
        auto within_ulps = [ulp](double got, double ref, double n) {
            return std::abs(got - ref) <= n * ulp * std::abs(ref);
        };
        auto same6 = [&](bivec3dp const& a, bivec3dp const& b) {
            return within_ulps(a.vx, b.vx, 4.0) && within_ulps(a.vy, b.vy, 4.0) &&
                   within_ulps(a.vz, b.vz, 4.0) && within_ulps(a.mx, b.mx, 4.0) &&
                   within_ulps(a.my, b.my, 4.0) && within_ulps(a.mz, b.mz, 4.0);
        };
        // the threshold is absolute: the same number in a float and in a double build
        CHECK(hd::ga::detail::rotation_floor ==
              5.0 * std::numeric_limits<double>::epsilon());
        // the line through (1, 2, 3) along e3, and the point (1, 2)
        bivec3dp const L =
            unitize(join(vec3dp{1.0, 2.0, 3.0, 1.0}, vec3dp{1.0, 2.0, 4.0, 1.0}));
        vec2dp const P{1.0, 2.0, 1.0};

        // AT AND ABOVE THE THRESHOLD every rotation is kept, in float as in double
        for (double const xd : {1e-3, 1e-5, 6e-7, 1e-7, 1e-9, 1e-12, 1e-14, 2e-15}) {
            CAPTURE(xd);
            value_t const x = value_t(xd);
            double const xx = x; // the argument as the build represents it

            // pga2dp: a rotation by 2x about P
            auto const G2 = get_motor(P, value_t(2.0) * x);
            auto const L2 = rlog(G2);
            CHECK(within_ulps(L2.x, xx, 4.0));
            CHECK(within_ulps(L2.y, 2.0 * xx, 4.0));
            CHECK(within_ulps(L2.z, xx, 4.0));
            auto const GG2 = rexp(L2);
            CHECK(within_ulps(GG2.c0, G2.c0, 4.0));
            CHECK(within_ulps(GG2.c1, G2.c1, 4.0));
            CHECK(within_ulps(GG2.c2, G2.c2, 4.0));
            CHECK(std::abs(GG2.c3 - G2.c3) <= ulp);
            vec2dp const A2{x, value_t(2.0) * x, x};
            auto const AA2 = rlog(rexp(A2));
            CHECK(within_ulps(AA2.x, A2.x, 4.0));
            CHECK(within_ulps(AA2.y, A2.y, 4.0));
            CHECK(within_ulps(AA2.z, A2.z, 4.0));
            auto const T2 = rlog(get_motor(vec2dp{value_t(2.0) * x, 0.0, 0.0}));
            CHECK(within_ulps(T2.y, xx, 4.0));

            // pga3dp: a rotation by 2x about L, a translation by 2x, a screw (both)
            auto const G3 = get_motor(L, value_t(2.0) * x);
            CHECK(same6(rlog(G3), x * L));
            CHECK(same6(rlog(rexp(x * L)), x * L));
            auto const GG3 = rexp(rlog(G3));
            CHECK(same6(gr2(GG3), gr2(G3)));
            CHECK(std::abs(value_t(gr4(GG3)) - value_t(gr4(G3))) <= ulp);
            CHECK(value_t(gr0(GG3)) == 0.0);
            auto const T3 = get_motor(vec3dp{value_t(2.0) * x, 0.0, 0.0, 0.0});
            CHECK(same6(rlog(T3), bivec3dp{0.0, 0.0, 0.0, x, 0.0, 0.0}));
            auto const S3 = get_motor(L, value_t(2.0) * x, value_t(2.0) * x);
            bivec3dp const BS = x * L + x * bivec3dp{0.0, 0.0, 0.0, L.vx, L.vy, L.vz};
            CHECK(same6(rlog(S3), BS));
            auto const SS3 = rexp(rlog(S3));
            CHECK(same6(gr2(SS3), gr2(S3)));
            CHECK(std::abs(value_t(gr0(SS3)) - value_t(gr0(S3))) <= 5.0 * ulp);

            // pose3dp_from_motor reads the rotation too (the full angle, 2x about e3)
            auto const pose = pose3dp_from_motor(G3);
            CHECK(within_ulps(pose.rot.z, 2.0 * xx * L.vz, 4.0));
        }

        // BELOW THE THRESHOLD a rotation reads as none, in float as in double: the
        // generator is the motor's translation part as it stands, exactly; a translation
        // is kept at any size
        for (double const xd : {5e-16, 1e-16, 1e-20}) {
            CAPTURE(xd);
            value_t const x = value_t(xd);
            double const xx = x;

            auto const G2 = get_motor(P, value_t(2.0) * x);
            auto const L2 = rlog(G2);
            CHECK(L2.z == 0.0);
            CHECK(L2.x == G2.c0);
            CHECK(L2.y == G2.c1);
            auto const T2 = rlog(get_motor(vec2dp{value_t(2.0) * x, 0.0, 0.0}));
            CHECK(within_ulps(T2.y, xx, 4.0));

            auto const G3 = get_motor(L, value_t(2.0) * x);
            auto const R3 = rlog(G3);
            CHECK((R3.vx == 0.0 && R3.vy == 0.0 && R3.vz == 0.0));
            CHECK((R3.mx == gr2(G3).mx && R3.my == gr2(G3).my && R3.mz == gr2(G3).mz));
            auto const T3 = get_motor(vec3dp{value_t(2.0) * x, 0.0, 0.0, 0.0});
            CHECK(same6(rlog(T3), bivec3dp{0.0, 0.0, 0.0, x, 0.0, 0.0}));
            auto const S3 = get_motor(L, value_t(2.0) * x, value_t(2.0) * x);
            auto const RS = rlog(S3);
            CHECK((RS.vx == 0.0 && RS.vy == 0.0 && RS.vz == 0.0));
            CHECK((RS.mx == gr2(S3).mx && RS.my == gr2(S3).my && RS.mz == gr2(S3).mz));

            auto const pose = pose3dp_from_motor(G3);
            CHECK((pose.rot.x == 0.0 && pose.rot.y == 0.0 && pose.rot.z == 0.0));
        }

        // whole turns follow a rotation below the threshold without amplifying it:
        // rlog() reads it as none, so rlog_continued() continues the turns about
        // L_prev's axis (else the pivot, the moment / phi, runs off to infinity)
        for (double const xd : {5e-16, 1e-20}) {
            CAPTURE(xd);
            auto const Tr =
                rgpr(get_motor(vec3dp{0.4, -1.1, 0.3, 0.0}), get_motor(L, value_t(xd)));
            auto const Lc = rlog_continued(Tr, value_t(pi) * L);
            bivec3dp const d3 = Lc - (rlog(Tr) + value_t(pi) * L);
            CHECK(std::max({std::abs(d3.vx), std::abs(d3.vy), std::abs(d3.vz),
                            std::abs(d3.mx), std::abs(d3.my), std::abs(d3.mz)}) <
                  scaled_tol(1.0e-12));
            auto const Tr2 =
                rgpr(get_motor(vec2dp{0.4, -1.1, 0.0}), get_motor(P, value_t(xd)));
            auto const Lc2 = rlog_continued(Tr2, value_t(pi) * P);
            vec2dp const d2 = Lc2 - (rlog(Tr2) + value_t(pi) * P);
            CHECK(std::max({std::abs(d2.x), std::abs(d2.y), std::abs(d2.z)}) <
                  scaled_tol(1.0e-12));
        }
    }

    TEST_CASE(
        "pga3dp: the meet as a product with the pseudoscalar vanishes; rwdg gives the "
        "line")
    {
        // Hestenes & Sobczyk write the meet as A v B = (dual A ^ dual B) . I with the
        // dual by a product with the pseudoscalar, A I^dagger ((1-2.26), (1-2.28)). In a
        // degenerate metric that product discards the weight the meet needs: the planes x
        // = 0 and y = 0 meet in the ZERO bivector this way (planes off the origin too),
        // while the antiwedge gives their line, the z axis. In the non-degenerate ega3d
        // the same construction gives the meet (the falsification).
        trivec3dp const P1(1.0, 0.0, 0.0, 0.0);  // x = 0
        trivec3dp const P2(0.0, 1.0, 0.0, 0.0);  // y = 0
        trivec3dp const P3(1.0, 0.0, 0.0, -1.0); // x = 1
        trivec3dp const P4(0.0, 1.0, 0.0, -2.0); // y = 2
        auto const Ir = rev(I_3dp);
        auto hs_meet = [&Ir](trivec3dp const& A, trivec3dp const& B) {
            return wdg(A * Ir, B * Ir) * I_3dp;
        };
        CHECK(hs_meet(P1, P2) == bivec3dp{});
        CHECK(hs_meet(P3, P4) == bivec3dp{});
        CHECK(is_congruent(rwdg(P1, P2), bivec3dp(0.0, 0.0, 1.0, 0.0, 0.0, 0.0)));
        CHECK(value_t(weight_nrm(rwdg(P3, P4))) == doctest::Approx(1.0));

        // FALSIFICATION: in ega3d the same construction gives the meet of the planes
        // x = 0 and y = 0 (their normals' bivectors e23 and e31): a nonzero z direction
        auto ega_meet = [] {
            using namespace hd::ga::ega;
            mvec3d const I(I_3d);
            mvec3d const Ird(rev(I_3d));
            mvec3d const A(e23_3d), B(e31_3d);
            mvec3d const dA = A * Ird, dB = B * Ird;
            return gr1(mvec3d(wdg(gr1(dA), gr1(dB))) * I);
        };
        vec3d const m = ega_meet();
        CHECK(std::abs(value_t(m.z)) > 0.5);
    }

    TEST_CASE(
        "pga2dp / pga3dp: the product with the pseudoscalar is the bulk dual of the "
        "reverse")
    {
        // The degenerate pseudoscalar has no inverse, but the product with it exists:
        // it is the bulk dual of the reverse, Hestenes & Sobczyk's dual A I^dagger
        // (1-2.26) with the bulk dual in the place of the dual,
        //
        //     A I^dagger = (-1)^(n(n-1)/2) r_bulk_dual(rev(A))
        //
        //     pga3dp: X I_3dp = X rev(I_3dp) = r_bulk_dual(rev(X)), I_3dp X =
        //     l_bulk_dual(rev(X))
        //
        //     pga2dp: X I_2dp = I_2dp X = bulk_dual(rev(X)), X rev(I_2dp) =
        //     -bulk_dual(rev(X))
        //
        // for every grade (the pseudoscalar's product with I is 0). The weight -- every
        // component carrying e4 (pga2dp: e3) -- is lost; the weight duals and the
        // complements keep it.
        mvec3dp const I3(I_3dp), I3r(rev(I_3dp));
        auto check3 = [&](auto const& X) {
            CAPTURE(X);
            mvec3dp const M(X);
            CHECK(M * I3 == mvec3dp(r_bulk_dual(rev(X))));
            CHECK(M * I3r == mvec3dp(r_bulk_dual(rev(X))));
            CHECK(I3 * M == mvec3dp(l_bulk_dual(rev(X))));
        };
        check3(scalar3dp(1.3));
        check3(vec3dp{0.3, -1.2, 0.7, 2.1});
        check3(bivec3dp{0.4, -0.9, 1.3, 0.25, -0.6, 0.8});
        check3(trivec3dp{-0.5, 1.1, 0.35, -0.75});
        check3(pscalar3dp(1.7));

        mvec2dp const I2(I_2dp), I2r(rev(I_2dp));
        auto check2 = [&](auto const& X) {
            CAPTURE(X);
            mvec2dp const M(X);
            CHECK(M * I2 == mvec2dp(bulk_dual(rev(X))));
            CHECK(I2 * M == mvec2dp(bulk_dual(rev(X))));
            CHECK(M * I2r == -mvec2dp(bulk_dual(rev(X))));
        };
        check2(scalar2dp(1.3));
        check2(vec2dp{0.3, -1.2, 0.7});
        check2(bivec2dp{0.4, -0.9, 1.3});
        check2(pscalar2dp(1.7));

        // FALSIFICATION: the weight dual is not the product with the pseudoscalar
        vec3dp const P{0.3, -1.2, 0.7, 2.1};
        CHECK(value_t(hd::ga::detail::coeff_sq(mvec3dp(P) * I3 -
                                               mvec3dp(r_weight_dual(rev(P))))) > 1.0);
        vec2dp const p{0.3, -1.2, 0.7};
        CHECK(value_t(hd::ga::detail::coeff_sq(mvec2dp(p) * I2 -
                                               mvec2dp(weight_dual(rev(p))))) > 1.0);
    }

    TEST_CASE("pga3dp: two coplanar lines meet in the scalar 0; their point is the meet "
              "relative to their plane")
    {
        // rwdg is the meet relative to the whole space. Two lines that intersect lie in
        // one plane, together span no more than it, and meet in the scalar 0, of grade
        // 2 + 2 - 4. Hestenes & Sobczyk take the pseudoscalar of the JOIN for the meet
        // (1-2.33), which gives their point; with rwdg, join one line with a point X off
        // their plane and meet the other with that plane, rwdg(L1, wdg(L2, X)).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        // the lines x = 1 and y = x/2 in z = 0, meeting in (1, 0.5, 0)
        bivec3dp const L1 = join(vec3dp{1.0, 1.0, 0.0, 1.0}, vec3dp{1.0, 0.0, 0.0, 1.0});
        bivec3dp const L2 = join(vec3dp{0.0, 0.0, 0.0, 1.0}, vec3dp{2.0, 1.0, 0.0, 1.0});
        CHECK(rwdg(L1, L2) == scalar3dp(0.0));
        vec3dp const X{0.0, 0.0, 1.0, 1.0};
        vec3dp const S = unitize(rwdg(L1, wdg(L2, X)));
        CHECK(S == vec3dp{1.0, 0.5, 0.0, 1.0});
        CHECK(wdg(S, L1) == trivec3dp{});
        CHECK(wdg(S, L2) == trivec3dp{});

        // two lines off the origin, in a plane through C, meeting in C
        vec3d const C{0.4, -1.2, 2.5};
        vec3d const d1{0.6, 0.3, -0.2}, d2{-0.1, 0.7, 0.5};
        auto point = [](vec3d const& v) { return vec3dp(v, 1.0); };
        bivec3dp const K1 = join(point(C + 0.7 * d1), point(C - 1.3 * d1));
        bivec3dp const K2 = join(point(C + 0.4 * d2), point(C + 2.1 * d2));
        value_t const scale = value_t(weight_nrm(K1)) * value_t(weight_nrm(K2));
        value_t const skew = std::abs(value_t(rwdg(K1, K2))) / scale;
        vec3dp const Y = point(C + ega::cross(d1, d2) + 0.3 * d1);
        vec3dp const SK = unitize(rwdg(K1, wdg(K2, Y)));
        value_t const miss = value_t(ega::nrm(to_vec3d(SK) - C));
        // FALSIFICATION: X in their plane joins L2 into that plane, which contains L1:
        // the meet is zero
        vec3dp const Z = point(C - 0.5 * d1 + 0.9 * d2);
        vec3dp const flat = rwdg(K1, wdg(K2, Z));
        value_t const flat_sz =
            std::sqrt(value_t(hd::ga::detail::coeff_sq(flat))) / scale;
        // measured, with and without fused multiply-add: skew 1.8e-16 / 4.3e-16, miss
        // 6.0e-16 / 1.2e-15, flat 3.4e-16 / 1.4e-15
        CHECK(skew < 1.0e-14);
        CHECK(miss < 1.0e-14);
        CHECK(flat_sz < 1.0e-14);
    }

    TEST_CASE("pga3dp: the motor of a frame, and a motor fitted to point pairs")
    {
        // get_motor_from_frame carries the origin to P and e1, e2, e3 to the frame, at
        // every angle (ega3d's get_rotor_from_frame); fit_motor matches the weighted
        // centroids and fits the turn about them (ega3d's fit_rotor).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        vec3dp const P{1.0, -2.0, 3.0, 1.0};
        for (bivec3d const& Bp : {bivec3d{1.0, 0.0, 0.0}, bivec3d{0.3, -0.4, 0.866}}) {
            for (double const a : {0.0, 1.0, pi - 1.0e-9, pi}) {
                CAPTURE(a);
                auto const R = ega::get_rotor(Bp, a);
                vec3d const f[3] = {ega::rotate(vec3d{1.0, 0.0, 0.0}, R),
                                    ega::rotate(vec3d{0.0, 1.0, 0.0}, R),
                                    ega::rotate(vec3d{0.0, 0.0, 1.0}, R)};
                auto const M = get_motor_from_frame(P, f[0], f[1], f[2]);
                CHECK(is_close(unitize(move3dp(O_3dp, M)), P, 1.0e-14));
                vec3d const e[3] = {vec3d{1.0, 0.0, 0.0}, vec3d{0.0, 1.0, 0.0},
                                    vec3d{0.0, 0.0, 1.0}};
                for (size_t k = 0; k < 3; ++k) {
                    auto const d = move3dp(vec3dp(e[k].x, e[k].y, e[k].z, 0.0), M);
                    CHECK(is_close(d, vec3dp(f[k].x, f[k].y, f[k].z, 0.0), 1.0e-14));
                }
            }
        }
        // a motor fitted to five points (one carried by a screw about a line off the
        // origin and a translation); weights do not change an exact fit
        auto const Mt = rgpr(get_motor(vec3dp{0.5, -1.0, 2.0, 0.0}),
                             get_motor(unitize(join(vec3dp{1.0, 2.0, 0.5, 1.0},
                                                    vec3dp{1.3, 1.6, 1.4, 1.0})),
                                       2.0));
        std::vector<vec3dp> const p{{0.0, 0.0, 0.0, 1.0},
                                    {1.0, 0.0, 0.0, 1.0},
                                    {0.0, 2.0, 0.0, 1.0},
                                    {0.0, 0.0, 3.0, 1.0},
                                    {1.0, 1.0, 1.0, 1.0}};
        std::vector<vec3dp> q;
        for (auto const& x : p)
            q.push_back(unitize(move3dp(x, Mt)));
        CHECK(is_same_motion(fit_motor(p, q), Mt, 1.0e-12));
        CHECK(is_same_motion(fit_motor(p, q, {1.0, 2.0, 0.5, 1.0, 3.0}), Mt, 1.0e-12));
        // the refusals: points on one line fix no turn; a direction is not a point
        std::vector<vec3dp> const col{
            {0.0, 0.0, 0.0, 1.0}, {1.0, 0.0, 0.0, 1.0}, {2.0, 0.0, 0.0, 1.0}};
        std::vector<vec3dp> colq;
        for (auto const& x : col)
            colq.push_back(unitize(move3dp(x, Mt)));
        CHECK_THROWS_WITH_AS(fit_motor(col, colq),
                             doctest::Contains("fit_motor: the points do not fix a turn"),
                             std::invalid_argument);
        std::vector<vec3dp> const same(3,
                                       vec3dp{1.0, 2.0, 3.0, 1.0}); // one point, thrice
        CHECK_THROWS_WITH_AS(fit_motor(same, same),
                             doctest::Contains("fit_motor: the points do not fix a turn"),
                             std::invalid_argument);
        CHECK_THROWS_AS(get_motor_from_frame(vec3dp{1.0, 0.0, 0.0, 0.0},
                                             vec3d{1.0, 0.0, 0.0}, vec3d{0.0, 1.0, 0.0},
                                             vec3d{0.0, 0.0, 1.0}),
                        std::invalid_argument);
    }

    TEST_CASE("pga3dp: a bearing as the incidence of a camera ray and a point")
    {
        // A camera at the point C sees a point P along the ray through C with the unit
        // direction d, the line wdg(C, D), D = vec3dp(d, 0). "P lies on the ray" is the
        // incidence wdg(ray, P) == 0, and the plane wdg(ray, P) is the residual: its
        // normal is the classical d x (p - c), of length |p - c| sin(angle between the
        // ray and the line of sight), and the plane passes through C. A motor moves the
        // ray, the point and their residual alike, so the residual can be formed in the
        // body frame or in the world frame. The landmark's body position
        // Pb = move3dp(L, rrev(M)) responds to a body-frame error,
        // M <- M (x) rexp(1/2 delta), by -rcmt(delta, Pb), the column of its Jacobian for
        // each basis twist; the residual, wdg(ray, Pb), by -wdg(ray, rcmt(delta, Pb)).
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        auto size_of = [](auto const& x) {
            return std::sqrt(value_t(hd::ga::detail::coeff_sq(x)));
        };
        vec3dp const C{0.4, -1.2, 2.0, 1.0};
        vec3d const d = ega::normalize(vec3d{0.3, 0.8, -0.5});
        bivec3dp const ray = wdg(C, vec3dp{d.x, d.y, d.z, 0.0});
        value_t worst_n = 0.0, worst_through = 0.0, flipped = 1.0;
        for (vec3dp const& P :
             {vec3dp{1.0, 2.0, 0.5, 1.0}, vec3dp{-3.0, 0.2, 4.0, 1.0},
              vec3dp{0.7, 0.1, 1.5, 1.0}, vec3dp{5.0, -6.0, -2.0, 1.0}}) {
            trivec3dp const res = wdg(ray, P);
            vec3d const pc = to_vec3d(P) - to_vec3d(C);
            vec3d const classical = ega::cross(d, pc);
            worst_n = std::max(
                worst_n, value_t(ega::nrm(to_vec3d(res) - classical) / ega::nrm(pc)));
            // FALSIFICATION: the other order of the cross product
            flipped = std::min(
                flipped, value_t(ega::nrm(to_vec3d(res) + classical) / ega::nrm(pc)));
            worst_through = std::max(
                worst_through, std::abs(value_t(to_scalar3d(res)) +
                                        value_t(ega::dot(to_vec3d(res), to_vec3d(C)))));
        }
        // a point on the ray: the residual vanishes
        value_t const t_on = 2.5;
        vec3dp const on_ray{C.x + t_on * d.x, C.y + t_on * d.y, C.z + t_on * d.z, 1.0};
        // measured, with and without fused multiply-add: the normal 6.7e-17 / 1.3e-16
        // relative, the offset 1.8e-15 / 8.9e-16, on the ray 1.1e-16; flipped 0.36
        CHECK(worst_n < 1.0e-15);
        CHECK(flipped > 0.1);
        CHECK(worst_through < 1.0e-14);
        CHECK(size_of(wdg(ray, on_ray)) < 1.0e-15);

        // the residual in the body frame is the world residual moved back by the pose
        auto const M = rgpr(get_motor(vec3dp{1.0, -0.5, 0.3, 0.0}),
                            get_motor(unitize(join(vec3dp{0.2, 0.1, 0.0, 1.0},
                                                   vec3dp{0.5, 0.9, 1.1, 1.0})),
                                      2.2));
        vec3dp const L{1.0, 2.0, 0.5, 1.0};             // a landmark, world frame
        vec3dp const Pb = unitize(move3dp(L, rrev(M))); // the landmark, body frame
        trivec3dp const res_b = wdg(ray, Pb);           // the ray is a body line
        trivec3dp const res_w = wdg(move3dp(ray, M), L);
        // measured, with and without fused multiply-add: 6.7e-16 / 5.2e-16
        CHECK(size_of(res_w - move3dp(res_b, M)) < 1.0e-14);

        // the Jacobian column for each basis twist, against a central difference
        std::array<bivec3dp, 6> const E{e41_3dp, e42_3dp, e43_3dp,
                                        e23_3dp, e31_3dp, e12_3dp};
        auto Pb_of = [&](bivec3dp const& delta) {
            return unitize(move3dp(L, rrev(rgpr(M, rexp(value_t(0.5) * delta)))));
        };
        value_t const step = 1.0e-5;
        value_t worst_J = 0.0, wrong_sign = 1.0, worst_H = 0.0, no_ray = 0.0;
        for (auto const& Ek : E) {
            vec3dp const fd =
                (Pb_of(step * Ek) - Pb_of(-step * Ek)) / (value_t(2.0) * step);
            worst_J = std::max(worst_J, size_of(fd + rcmt(Ek, Pb)));
            // FALSIFICATION: the other sign
            wrong_sign = std::min(wrong_sign, size_of(fd - rcmt(Ek, Pb)));
            trivec3dp const fd_r =
                (wdg(ray, Pb_of(step * Ek)) - wdg(ray, Pb_of(-step * Ek))) /
                (value_t(2.0) * step);
            worst_H = std::max(worst_H, size_of(fd_r + wdg(ray, rcmt(Ek, Pb))));
            // FALSIFICATION: the landmark's column in the place of the residual's
            vec3dp const lm = rcmt(Ek, Pb);
            no_ray = std::max(
                no_ray, value_t(ega::nrm(to_vec3d(fd_r) + vec3d{lm.x, lm.y, lm.z})));
        }
        // measured, with and without fused multiply-add: 7.1e-11 / 6.8e-11, the
        // difference's truncation; the other sign 1.0
        CHECK(worst_J < 1.0e-9);
        CHECK(wrong_sign > 0.1);
        // the residual's columns, measured: 1.2e-10 / 8.0e-11; the landmark's in their
        // place miss by up to 3.3
        CHECK(worst_H < 1.0e-9);
        CHECK(no_ray > 0.1);
    }

    TEST_CASE("pga3dp: a motor composed many times leaves unit size unless unitized")
    {
        // A pose integrated from a body twist, M <- M (x) rexp(1/2 h Omega_b), carries
        // the rounding of every product, and its weight norm walks away from 1, linearly
        // in the number of steps (5.3e-14 after 1e4, 5.7e-13 after 1e5, 5.6e-12 after
        // 1e6). move3dp requires a unit motor: one of weight norm 1 + delta scales a
        // moved direction by (1 + delta)^2, so gravity moved into the body frame with it
        // is off by 2 delta |g|, a constant acceleration bias. unitize(M) after each
        // composition keeps delta at rounding. The motion itself is right either way:
        // a constant twist is integrated exactly.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        bivec3dp const Omega{0.3, -0.2, 1.1, 0.5, 0.1, -0.2}; // a body twist
        value_t const h = 1.0e-3;                             // 1 kHz
        auto const dM = rexp(value_t(0.5) * h * Omega);
        auto const M0 = get_motor(
            unitize(join(vec3dp{1.0, 2.0, 0.5, 1.0}, vec3dp{1.3, 1.6, 1.4, 1.0})), 0.8,
            0.3);
        mvec3dp_e M = M0, Mu = M0;
        int const n = 100000; // 100 s at 1 kHz
        for (int k = 0; k < n; ++k) {
            M = rgpr(M, dM);
            Mu = unitize(rgpr(Mu, dM));
        }
        value_t const drift = std::abs(value_t(weight_nrm(M)) - value_t(1.0));
        value_t const drift_u = std::abs(value_t(weight_nrm(Mu)) - value_t(1.0));
        value_t const g = 9.81;
        vec3dp const down{0.0, 0.0, -g, 0.0};
        value_t const bias =
            std::abs(value_t(ega::nrm(to_vec3d(move3dp(down, rrev(M))))) - g);
        value_t const bias_u =
            std::abs(value_t(ega::nrm(to_vec3d(move3dp(down, rrev(Mu))))) - g);
        auto const exact = rgpr(M0, rexp(value_t(0.5) * value_t(n) * h * Omega));
        // measured, with and without fused multiply-add: the drift 5.70e-13 / 5.75e-13,
        // gravity off by 1.12e-11 / 1.13e-11 m/s^2; unitized 0 and 1.8e-15 / 0
        CHECK(drift > 1.0e-13);
        CHECK(drift_u < 1.0e-15);
        CHECK(std::abs(bias - value_t(2.0) * g * drift) < 1.0e-14);
        CHECK(bias_u < 1.0e-14);
        CHECK(is_same_motion(M, exact, 1.0e-10));
        CHECK(is_same_motion(Mu, exact, 1.0e-10));
    }

    TEST_CASE("pga3dp: a world-frame error's covariance turns with the scene")
    {
        // A filter that keeps its error in the world frame, M = rexp(1/2 B_w) (x) M_hat,
        // carries a covariance P of B_w. Turning the whole scene by a motor G turns
        // every B_w by the sandwich, B_w -> G B_w G~ (ga_docu.pdf, "Reading an angle off
        // a motor"), a linear map whose 6 x 6 matrix Ad_G has the columns
        // move3dp(E_k, G) of the basis twists E_k; so the covariance becomes
        // Ad_G P Ad_G^T. A body-frame error does not change, nor does its covariance.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using vec6 = std::array<value_t, 6>;
        using mat6 = std::array<std::array<value_t, 6>, 6>;
        auto c6 = [](bivec3dp const& B) {
            return vec6{B.vx, B.vy, B.vz, B.mx, B.my, B.mz};
        };
        std::array<bivec3dp, 6> const E{e41_3dp, e42_3dp, e43_3dp,
                                        e23_3dp, e31_3dp, e12_3dp};
        xcheck::rng rnd(71);
        auto const M_hat = get_motor(
            unitize(join(vec3dp{1.0, 2.0, 0.5, 1.0}, vec3dp{1.3, 1.6, 1.4, 1.0})), 0.8,
            0.3);
        std::vector<mvec3dp_e> M; // poses around the estimate, body errors of ~0.01
        for (int i = 0; i < 40; ++i) {
            bivec3dp const delta{value_t(0.01) * rnd(), value_t(0.01) * rnd(),
                                 value_t(0.01) * rnd(), value_t(0.02) * rnd(),
                                 value_t(0.02) * rnd(), value_t(0.02) * rnd()};
            M.push_back(rgpr(M_hat, rexp(value_t(0.5) * delta)));
        }
        // the covariance of the errors read against M_hat, in the scene turned by G
        auto cov = [&](mvec3dp_e const& G, bool world) {
            mat6 P{};
            for (auto const& Mi : M) {
                mvec3dp_e const Mh = rgpr(G, M_hat), Mt = rgpr(G, Mi);
                vec6 const b =
                    c6(world ? motion_error_world(Mh, Mt) : motion_error_body(Mh, Mt));
                for (size_t r = 0; r < 6; ++r)
                    for (size_t c = 0; c < 6; ++c)
                        P[r][c] += b[r] * b[c] / value_t(M.size());
            }
            return P;
        };
        auto max_diff = [](mat6 const& A, mat6 const& B) {
            value_t m = 0.0;
            for (size_t r = 0; r < 6; ++r)
                for (size_t c = 0; c < 6; ++c)
                    m = std::max(m, std::abs(A[r][c] - B[r][c]));
            return m;
        };
        mvec3dp_e const identity = rexp(bivec3dp{});
        mat6 const Pw = cov(identity, true), Pb = cov(identity, false);
        value_t scale = 0.0;
        for (size_t r = 0; r < 6; ++r)
            scale = std::max(scale, Pw[r][r]);
        value_t worst_w = 0.0, worst_b = 0.0, unmoved = 0.0;
        for (value_t const deg : equivariance::headings_deg()) {
            auto const G = equivariance::turn3dp(deg);
            mat6 Ad{}; // column k: move3dp(E_k, G)
            for (size_t k = 0; k < 6; ++k) {
                vec6 const col = c6(move3dp(E[k], G));
                for (size_t r = 0; r < 6; ++r)
                    Ad[r][k] = col[r];
            }
            mat6 AdP{}, turned{};
            for (size_t r = 0; r < 6; ++r)
                for (size_t c = 0; c < 6; ++c)
                    for (size_t k = 0; k < 6; ++k)
                        AdP[r][c] += Ad[r][k] * Pw[k][c];
            for (size_t r = 0; r < 6; ++r)
                for (size_t c = 0; c < 6; ++c)
                    for (size_t k = 0; k < 6; ++k)
                        turned[r][c] += AdP[r][k] * Ad[c][k];
            mat6 const Pw_G = cov(G, true);
            worst_w = std::max(worst_w, max_diff(Pw_G, turned) / scale);
            worst_b = std::max(worst_b, max_diff(cov(G, false), Pb) / scale);
            // FALSIFICATION: a world-frame covariance left where it was, at a quarter
            // turn
            if (deg == value_t(90.0)) unmoved = max_diff(Pw_G, Pw) / scale;
        }
        // measured, with and without fused multiply-add, relative to the largest
        // variance: turned 3.7e-15 / 5.6e-15, body 2.3e-15 / 3.4e-15; left unmoved 0.56
        CHECK(worst_w < 1.0e-13);
        CHECK(worst_b < 1.0e-13);
        CHECK(std::abs(unmoved - 0.56) < 0.005);
    }

    TEST_CASE("pga3dp: fit_motor and Kabsch's SVD form on noisy coplanar points")
    {
        // Kabsch: with the centroids removed, H = sum_i p_i q_i^T = U S V^T, and the
        // rotation is R = V diag(1, 1, d) U^T, t = c_q - R c_p; d = det(V U^T) corrects
        // the case V U^T = -1 (a reflection), which nearly coplanar points produce at
        // random, since det(V U^T) is the sign of det H. fit_motor returns a motor,
        // which cannot reflect, and corrected, Kabsch is the same estimator.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using mat3 = std::array<std::array<value_t, 3>, 3>;
        auto det3 = [](mat3 const& A) {
            return A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) -
                   A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0]) +
                   A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]);
        };
        xcheck::rng rnd(73);
        int const sets = 200;
        int reflections = 0, fit_reflections = 0;
        value_t worst_R = 0.0, worst_t = 0.0;
        for (int t = 0; t < sets; ++t) {
            auto const Mt =
                rgpr(get_motor(vec3dp{rnd(), rnd(), rnd(), 0.0}),
                     get_motor(unitize(join(vec3dp{0.0, 0.0, 0.0, 1.0},
                                            vec3dp{rnd(), rnd(), rnd(), 1.0})),
                               value_t(pi) * (value_t(1.0) + rnd())));
            std::vector<vec3dp> p, q;
            for (int i = 0; i < 4; ++i) {
                // measured points near the plane z = 0, and their images, both with
                // errors of 1e-3
                vec3dp const x0{rnd(), rnd(), 0.0, 1.0};
                p.push_back(vec3dp{x0.x + value_t(1.0e-3) * rnd(),
                                   x0.y + value_t(1.0e-3) * rnd(),
                                   value_t(1.0e-3) * rnd(), 1.0});
                vec3dp const x = unitize(move3dp(x0, Mt));
                q.push_back(vec3dp{x.x + value_t(1.0e-3) * rnd(),
                                   x.y + value_t(1.0e-3) * rnd(),
                                   x.z + value_t(1.0e-3) * rnd(), 1.0});
            }
            vec3d cp{}, cq{};
            for (int i = 0; i < 4; ++i) {
                cp += value_t(0.25) * to_vec3d(p[i]);
                cq += value_t(0.25) * to_vec3d(q[i]);
            }
            mat3 H{};
            for (int i = 0; i < 4; ++i) {
                vec3d const a = to_vec3d(p[i]) - cp, b = to_vec3d(q[i]) - cq;
                value_t const av[3] = {a.x, a.y, a.z}, bv[3] = {b.x, b.y, b.z};
                for (size_t r = 0; r < 3; ++r)
                    for (size_t c = 0; c < 3; ++c)
                        H[r][c] += av[r] * bv[c];
            }
            // the SVD form without the correction, V U^T, has the determinant sign(det H)
            if (det3(H) < 0.0) ++reflections;
            // the two larger singular pairs of H from the eigenvectors of H^T H; the
            // third singular value of nearly coplanar points is the product of two
            // errors, ~1e-7, at rounding in H^T H, so the third pair is completed by
            // cross products, u3 = u1 x u2, v3 = v1 x v2: Kabsch's correction
            std::vector<value_t> HtH(9, 0.0);
            for (size_t r = 0; r < 3; ++r)
                for (size_t c = 0; c < 3; ++c)
                    for (size_t k = 0; k < 3; ++k)
                        HtH[r * 3 + c] += H[k][r] * H[k][c];
            auto const e = hd::ga::detail::sym_eigen(HtH, 3);
            std::array<size_t, 3> order{0, 1, 2};
            std::sort(order.begin(), order.end(),
                      [&e](size_t i, size_t j) { return e.values[i] > e.values[j]; });
            std::array<vec3d, 3> u{}, v{};
            for (size_t j = 0; j < 2; ++j) {
                size_t const k = order[j];
                v[j] = vec3d{e.vectors[0 * 3 + k], e.vectors[1 * 3 + k],
                             e.vectors[2 * 3 + k]};
                value_t const s = std::sqrt(e.values[k]);
                u[j] =
                    vec3d{(H[0][0] * v[j].x + H[0][1] * v[j].y + H[0][2] * v[j].z) / s,
                          (H[1][0] * v[j].x + H[1][1] * v[j].y + H[1][2] * v[j].z) / s,
                          (H[2][0] * v[j].x + H[2][1] * v[j].y + H[2][2] * v[j].z) / s};
            }
            u[2] = ega::cross(u[0], u[1]);
            v[2] = ega::cross(v[0], v[1]);
            mat3 R{}; // R = sum_j v_j u_j^T
            for (size_t j = 0; j < 3; ++j) {
                value_t const vj[3] = {v[j].x, v[j].y, v[j].z},
                              uj[3] = {u[j].x, u[j].y, u[j].z};
                for (size_t r = 0; r < 3; ++r)
                    for (size_t c = 0; c < 3; ++c)
                        R[r][c] += vj[r] * uj[c];
            }
            // fit_motor, compared by its action on the basis directions and the origin
            auto const M = fit_motor(p, q);
            mat3 F{};
            vec3d const ex[3] = {vec3d{1.0, 0.0, 0.0}, vec3d{0.0, 1.0, 0.0},
                                 vec3d{0.0, 0.0, 1.0}};
            for (size_t c = 0; c < 3; ++c) {
                vec3d const col =
                    to_vec3d(move3dp(vec3dp{ex[c].x, ex[c].y, ex[c].z, 0.0}, M));
                F[0][c] = col.x;
                F[1][c] = col.y;
                F[2][c] = col.z;
                for (size_t r = 0; r < 3; ++r)
                    worst_R = std::max(worst_R, std::abs(F[r][c] - R[r][c]));
            }
            if (det3(F) < 0.0) ++fit_reflections;
            vec3d const Rcp{R[0][0] * cp.x + R[0][1] * cp.y + R[0][2] * cp.z,
                            R[1][0] * cp.x + R[1][1] * cp.y + R[1][2] * cp.z,
                            R[2][0] * cp.x + R[2][1] * cp.y + R[2][2] * cp.z};
            worst_t = std::max(
                worst_t,
                value_t(ega::nrm(to_vec3d(unitize(move3dp(O_3dp, M))) - (cq - Rcp))));
        }
        // measured, with and without fused multiply-add: 90 of 200 sets give V U^T a
        // reflection, fit_motor none; fit_motor and the corrected form agree to
        // 3.0e-12 in R and 2.5e-12 / 1.9e-12 in t
        CHECK(reflections > sets / 4);
        CHECK(fit_reflections == 0);
        CHECK(worst_R < 1.0e-10);
        CHECK(worst_t < 1.0e-10);
    }

    TEST_CASE("pga2dp / pga3dp: a homogeneous matrix read where it lies")
    {
        // get_motor_from_matrix() takes a std::mdspan as well: whatever the layout of the
        // memory, the motor is the one of the array of rows, to the last bit
        using m3 = std::array<std::array<value_t, 3>, 3>;
        using m4 = std::array<std::array<value_t, 4>, 4>;
        auto same = [](auto const& a, auto const& b) {
            return xcheck::coeffs(a) == xcheck::coeffs(b);
        };
        auto scaled = [](auto m, value_t s) { // the same motion
            for (auto& row : m)
                for (value_t& x : row)
                    x *= s;
            return m;
        };

        int views = 0;
        bivec3dp const axis =
            wdg(vec3dp{1.0, -2.0, 0.5, 1.0}, vec3dp{0.3, 0.9, 0.4, 0.0});
        for (value_t const angle : {value_t(0.0), value_t(0.7), value_t(pi)}) {
            mvec3dp_e const M =
                rgpr(get_motor(vec3dp{0.4, -0.3, 2.0, 0.0}), get_motor(axis, angle));
            for (value_t const s : {1.0, -2.0}) {
                m4 const m = scaled(motion_matrix(M), s);
                mvec3dp_e const want = get_motor_from_matrix(m);
                views += matrix_views::for_each(m, [&](auto const& view) {
                    static_assert(
                        std::is_same_v<decltype(get_motor_from_matrix(view)), mvec3dp_e>);
                    CHECK(same(get_motor_from_matrix(view), want));
                });
            }
        }
        for (value_t const angle : {value_t(0.0), value_t(0.7), value_t(3.0)}) {
            mvec2dp_u const M = get_motor(vec2dp{1.5, -0.5, 1.0}, angle);
            for (value_t const s : {1.0, -2.0}) {
                m3 const m = scaled(motion_matrix(M), s);
                mvec2dp_u const want = get_motor_from_matrix(m);
                views += matrix_views::for_each(m, [&](auto const& view) {
                    static_assert(
                        std::is_same_v<decltype(get_motor_from_matrix(view)), mvec2dp_u>);
                    CHECK(same(get_motor_from_matrix(view), want));
                });
            }
        }
        CHECK(views == 12 * 8);

        // read in the wrong order the translation stands in the bottom row: refused, not
        // misread
        m4 const m = motion_matrix(get_motor(vec3dp{0.4, -0.3, 2.0, 0.0}));
        std::array<value_t, 16> cols{};
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < 4; ++j)
                cols[4 * j + i] = m[i][j];
        CHECK_THROWS_WITH_AS(
            get_motor_from_matrix(
                std::mdspan<value_t const, matrix_views::square<4>>(cols.data())),
            doctest::Contains("bottom row"), std::invalid_argument);

        // the tolerance comes through: a bottom row 1 % off
        m4 off = m;
        off[3][1] = 0.01;
        matrix_views::for_each(off, [&](auto const& view) {
            CHECK_THROWS_AS(get_motor_from_matrix(view), std::invalid_argument);
            CHECK(same(get_motor_from_matrix(view, 0.1), get_motor_from_matrix(m)));
        });
        m3 off2 = motion_matrix(get_motor(vec2dp{1.5, -0.5, 0.0}));
        mvec2dp_u const want2 = get_motor_from_matrix(off2);
        off2[2][0] = 0.01;
        matrix_views::for_each(off2, [&](auto const& view) {
            CHECK_THROWS_AS(get_motor_from_matrix(view), std::invalid_argument);
            CHECK(same(get_motor_from_matrix(view, 0.1), want2));
        });

        // the size is part of the view's type, since it decides between the algebras
        using namespace matrix_views;
        static_assert(motor_from_view<std::mdspan<double, square<4>>>);
        static_assert(motor_from_view<std::mdspan<float const, square<3>>>);
        static_assert(!motor_from_view<std::mdspan<double, std::dextents<int, 2>>>);
        static_assert(!motor_from_view<std::mdspan<double, std::extents<int, 3, 4>>>);
        static_assert(!motor_from_view<std::mdspan<double, square<2>>>);
        static_assert(!motor_from_view<std::mdspan<int, square<4>>>);
    }

    TEST_CASE("pga2dp / pga3dp: a motor as a homogeneous matrix, and back")
    {
        // motion_matrix(M) is the matrix of move3dp / move2dp on the column vector of a
        // point, [R t; 0 1]; get_motor_from_matrix() is its inverse, with the bottom row
        // (0, 0, 0, s) divided by s. Planes (lines in 2D) move with T^-T.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        using mat4 = std::array<std::array<value_t, 4>, 4>;
        using mat3 = std::array<std::array<value_t, 3>, 3>;
        auto mul4 = [](mat4 const& a, mat4 const& b) {
            mat4 c{};
            for (size_t i = 0; i < 4; ++i)
                for (size_t j = 0; j < 4; ++j)
                    for (size_t k = 0; k < 4; ++k)
                        c[i][j] += a[i][k] * b[k][j];
            return c;
        };
        auto mul3 = [](mat3 const& a, mat3 const& b) {
            mat3 c{};
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    for (size_t k = 0; k < 3; ++k)
                        c[i][j] += a[i][k] * b[k][j];
            return c;
        };
        auto diff = [](auto const& a, auto const& b) { // the largest entry difference
            value_t d = 0.0;
            for (size_t i = 0; i < a.size(); ++i)
                for (size_t j = 0; j < a.size(); ++j)
                    d = std::max(d, std::abs(a[i][j] - b[i][j]));
            return d;
        };
        auto apply4 = [](mat4 const& T, vec3dp const& X) {
            std::array<value_t, 4> const x{X.x, X.y, X.z, X.w};
            std::array<value_t, 4> y{};
            for (size_t i = 0; i < 4; ++i)
                for (size_t k = 0; k < 4; ++k)
                    y[i] += T[i][k] * x[k];
            return vec3dp{y[0], y[1], y[2], y[3]};
        };
        auto apply3 = [](mat3 const& T, vec2dp const& X) {
            std::array<value_t, 3> const x{X.x, X.y, X.z};
            std::array<value_t, 3> y{};
            for (size_t i = 0; i < 3; ++i)
                for (size_t k = 0; k < 3; ++k)
                    y[i] += T[i][k] * x[k];
            return vec2dp{y[0], y[1], y[2]};
        };
        // T^-T c, by solving T^T y = c (independent of the block form of the inverse)
        auto inv_transpose = [](auto const& T, std::vector<value_t> const& c) {
            size_t const n = T.size();
            std::vector<value_t> Tt(n * n);
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < n; ++j)
                    Tt[i * n + j] = T[j][i];
            return lu_solve(Tt, c, n);
        };
        auto cmax = [](auto const& X) { // the largest coefficient's magnitude
            value_t m = 0.0;
            for (value_t const c : xcheck::coeffs(X))
                m = std::max(m, std::abs(c));
            return m;
        };
        // the errors are relative to the size of the reference, with a floor of 1 (the
        // rule of the library's operator==)
        auto rel = [&cmax](auto const& X, auto const& Y) {
            using V = std::remove_cvref_t<decltype(Y)>;
            return cmax(V(X - Y)) / std::max(value_t(1.0), cmax(Y));
        };
        auto relm = [&diff](auto const& a, auto const& b) {
            value_t m = 0.0;
            for (auto const& row : b)
                for (value_t const x : row)
                    m = std::max(m, std::abs(x));
            return diff(a, b) / std::max(value_t(1.0), m);
        };
        auto same3 = [&rel](mvec3dp_e const& Q, mvec3dp_e const& M) { // up to the sign
            return std::min(rel(Q, M), rel(Q, mvec3dp_e(-M)));
        };
        auto same2 = [&rel](mvec2dp_u const& Q, mvec2dp_u const& M) {
            return std::min(rel(Q, M), rel(Q, mvec2dp_u(-M)));
        };
        xcheck::rng rnd(23);
        auto rvec3 = [&rnd] { return vec3d{rnd(), rnd(), rnd()}; };
        std::vector<value_t> const angles{0.0, 1.0e-9, value_t(0.5 * pi),
                                          value_t(pi - 1.0e-9), value_t(pi)};

        ///////////////////////////////////////////////////////////////////////////////
        // pga3dp: the axes e1, e2, e3 through the origin and two random lines, with and
        // without a random translation
        ///////////////////////////////////////////////////////////////////////////////
        std::vector<bivec3dp> axes{wdg(O_3dp, vec3dp{1.0, 0.0, 0.0, 0.0}),
                                   wdg(O_3dp, vec3dp{0.0, 1.0, 0.0, 0.0}),
                                   wdg(O_3dp, vec3dp{0.0, 0.0, 1.0, 0.0})};
        for (int k = 0; k < 2; ++k) {
            vec3d const p = rvec3(), d = rvec3();
            axes.push_back(
                unitize(wdg(vec3dp(p.x, p.y, p.z, 1.0), vec3dp(d.x, d.y, d.z, 0.0))));
        }
        value_t pts3 = 0.0, planes3 = 0.0, trip_m3 = 0.0, trip_t3 = 0.0;
        bool sign3 = true;
        for (auto const& L : axes) {
            for (value_t const a : angles) {
                for (int with_t = 0; with_t < 2; ++with_t) {
                    CAPTURE(L);
                    CAPTURE(a);
                    vec3d const t = with_t ? vec3d(2.0 * rvec3()) : vec3d{};
                    mvec3dp_e const M =
                        rgpr(get_motor(vec3dp{t.x, t.y, t.z, 0.0}), get_motor(L, a));
                    mat4 const T = motion_matrix(M);
                    // points of weight 1, 0.7 and -2.5, and directions (weight 0)
                    for (value_t const w : {1.0, 0.7, -2.5, 0.0}) {
                        vec3d const x = rvec3();
                        vec3dp const X{w * x.x, w * x.y, w * x.z, w};
                        vec3dp const Xd = (w == 0.0) ? vec3dp{x.x, x.y, x.z, 0.0} : X;
                        pts3 = std::max(pts3, rel(apply4(T, Xd), move3dp(Xd, M)));
                    }
                    // a plane's components move with T^-T
                    trivec3dp const pl{rnd(), rnd(), rnd(), rnd()};
                    auto const c = inv_transpose(T, {pl.x, pl.y, pl.z, pl.w});
                    planes3 = std::max(
                        planes3, rel(trivec3dp{c[0], c[1], c[2], c[3]}, move3dp(pl, M)));
                    // the round trips: M -> T -> M, and T -> M -> T for a matrix built
                    // from an ega rotation matrix
                    mvec3dp_e const Q = get_motor_from_matrix(T);
                    trip_m3 = std::max(trip_m3, same3(Q, M));
                    sign3 = sign3 && (Q.c7 >= 0.0);
                    CHECK(is_same_motion(Q, M));
                    auto const Rm = ega::rotation_matrix(
                        ega::get_rotor(bivec3d{L.vx, L.vy, L.vz}, a));
                    mat4 Te{};
                    for (size_t i = 0; i < 3; ++i) {
                        for (size_t j = 0; j < 3; ++j)
                            Te[i][j] = Rm[i][j];
                    }
                    Te[0][3] = t.x;
                    Te[1][3] = t.y;
                    Te[2][3] = t.z;
                    Te[3][3] = 1.0;
                    trip_t3 = std::max(
                        trip_t3, relm(motion_matrix(get_motor_from_matrix(Te)), Te));
                }
            }
        }
        // measured, with and without fused multiply-add: points 3.3e-16 / 6.2e-16,
        // planes 3.3e-16 / 2.6e-16, M -> T -> M 2.2e-16 / 1.7e-16, T -> M -> T 4.4e-16 /
        // 3.0e-16
        CHECK(pts3 < 1.0e-14);
        CHECK(planes3 < 1.0e-14);
        CHECK(trip_m3 < 1.0e-14);
        CHECK(trip_t3 < 1.0e-14);
        CHECK(sign3); // the weight scalar of the motor read back is not negative
        // a scale and a sign of the matrix are divided out exactly; a motor's scale and
        // sign are unitized out
        mvec3dp_e const M1 =
            rgpr(get_motor(vec3dp{0.5, -1.0, 2.0, 0.0}), get_motor(axes[3], 2.0));
        mvec3dp_e const M2 =
            rgpr(get_motor(vec3dp{-0.3, 0.2, 0.7, 0.0}), get_motor(axes[4], -1.2));
        mat4 const T1 = motion_matrix(M1);
        mat4 T2x = T1, Tm = T1;
        for (auto& row : T2x)
            for (auto& x : row)
                x *= 2.0;
        for (auto& row : Tm)
            for (auto& x : row)
                x = -x;
        mvec3dp_e const Q1 = get_motor_from_matrix(T1);
        CHECK(xcheck::coeffs(get_motor_from_matrix(T2x)) == xcheck::coeffs(Q1));
        CHECK(xcheck::coeffs(get_motor_from_matrix(Tm)) == xcheck::coeffs(Q1));
        // ... and composition: the matrix of rgpr(M2, M1) is the product of the matrices.
        // Measured, with and without fused multiply-add: 3 M 2.1e-16 / 2.1e-16, -M 0 / 0,
        // the product 6.5e-16 / 1.2e-16
        CHECK(relm(motion_matrix(mvec3dp_e(3.0 * M1)), T1) < 1.0e-14);
        CHECK(relm(motion_matrix(mvec3dp_e(-M1)), T1) < 1.0e-14);
        CHECK(relm(motion_matrix(rgpr(M2, M1)), mul4(motion_matrix(M2), T1)) < 1.0e-14);
        // the refusals
        mat4 Tb = T1;
        Tb[3][0] = 0.1;
        CHECK_THROWS_WITH_AS(
            get_motor_from_matrix(Tb),
            "get_motor_from_matrix: the bottom row is not (0, 0, 0, s) with s != 0",
            std::invalid_argument);
        mat4 Ts = T1;
        Ts[3][3] = 0.0;
        CHECK_THROWS_WITH_AS(
            get_motor_from_matrix(Ts),
            "get_motor_from_matrix: the bottom row is not (0, 0, 0, s) with s != 0",
            std::invalid_argument);
        mat4 To = T1;
        To[0][0] *= 1.001;
        CHECK_THROWS_WITH_AS(get_motor_from_matrix(To),
                             "get_rotor_from_frame: the frame is not orthonormal",
                             std::invalid_argument);
        mat4 Tr = T1; // a reflection: the third column reversed
        for (size_t i = 0; i < 3; ++i)
            Tr[i][2] = -Tr[i][2];
        CHECK_THROWS_WITH_AS(get_motor_from_matrix(Tr),
                             "get_rotor_from_frame: the frame is not right-handed",
                             std::invalid_argument);
        // a motor without weight moves nothing: unitize() refuses it
#if defined(_HD_GA_EXTENDED_TEST_DIV_BY_ZERO)
        CHECK_THROWS_AS(
            (void)motion_matrix(mvec3dp_e(get_motor(vec3dp{1.0, 0.0, 0.0, 0.0}) -
                                          mvec3dp_e(pscalar3dp(1.0)))),
            std::runtime_error);
        CHECK_THROWS_AS((void)motion_matrix(mvec2dp_u(get_motor(vec2dp{1.0, 0.0, 0.0}) -
                                                      mvec2dp_u(pscalar2dp(1.0)))),
                        std::runtime_error);
#endif
        // FALSIFICATION: each convention mixed up once gives a different motion
        vec3dp const P{0.3, -0.8, 1.1, 1.0};
        mat4 Tt{}; // the transposed rotation block, the translation kept
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j < 3; ++j)
                Tt[i][j] = T1[j][i];
            Tt[i][3] = T1[i][3];
        }
        Tt[3][3] = 1.0;
        CHECK(rel(apply4(Tt, P), move3dp(P, M1)) > 0.1); // measured 0.71
        mat4 Trow{}; // row vectors: the translation in the bottom row
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < 4; ++j)
                Trow[i][j] = T1[j][i];
        CHECK_THROWS_AS(get_motor_from_matrix(Trow), std::invalid_argument);
        CHECK(rel(apply4(motion_matrix(rrev(M1)), P), move3dp(P, M1)) >
              0.1); // measured 1.04
        mat4 Tu{};  // the basis moved by 3 M1 without unitizing it
        std::array<vec3dp, 4> const basis{
            vec3dp{1.0, 0.0, 0.0, 0.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
            vec3dp{0.0, 0.0, 1.0, 0.0}, vec3dp{0.0, 0.0, 0.0, 1.0}};
        for (size_t j = 0; j < 4; ++j) {
            vec3dp const b = move3dp(basis[j], mvec3dp_e(3.0 * M1));
            Tu[0][j] = b.x;
            Tu[1][j] = b.y;
            Tu[2][j] = b.z;
            Tu[3][j] = b.w;
        }
        CHECK(relm(Tu, T1) > 0.1); // measured 8 (3^2 - 1)

        ///////////////////////////////////////////////////////////////////////////////
        // pga2dp: turns about the origin and about a random point, with and without a
        // random translation
        ///////////////////////////////////////////////////////////////////////////////
        auto rvec2 = [&rnd] { return vec2d{rnd(), rnd()}; };
        vec2d const pc = rvec2();
        value_t pts2 = 0.0, lines2 = 0.0, trip_m2 = 0.0, trip_t2 = 0.0;
        bool sign2 = true;
        for (vec2dp const& C : {O_2dp, vec2dp{pc.x, pc.y, 1.0}}) {
            for (value_t const a0 : angles) {
                for (value_t const a : {a0, value_t(-a0)}) {
                    for (int with_t = 0; with_t < 2; ++with_t) {
                        CAPTURE(C);
                        CAPTURE(a);
                        vec2d const t = with_t ? vec2d(2.0 * rvec2()) : vec2d{};
                        mvec2dp_u const M =
                            rgpr(get_motor(vec2dp{t.x, t.y, 0.0}), get_motor(C, a));
                        mat3 const T = motion_matrix(M);
                        for (value_t const w : {1.0, 0.7, -2.5, 0.0}) {
                            vec2d const x = rvec2();
                            vec2dp const X = (w == 0.0) ? vec2dp{x.x, x.y, 0.0}
                                                        : vec2dp{w * x.x, w * x.y, w};
                            pts2 = std::max(pts2, rel(apply3(T, X), move2dp(X, M)));
                        }
                        // a line's equation coefficients, wdg(X, L) = c . X, move with
                        // T^-T
                        bivec2dp const L{rnd(), rnd(), rnd()};
                        auto coeffs_of = [](bivec2dp const& l) {
                            return std::vector<value_t>{
                                value_t(wdg(vec2dp{1.0, 0.0, 0.0}, l)),
                                value_t(wdg(vec2dp{0.0, 1.0, 0.0}, l)),
                                value_t(wdg(vec2dp{0.0, 0.0, 1.0}, l))};
                        };
                        auto const c = inv_transpose(T, coeffs_of(L));
                        auto const cm = coeffs_of(move2dp(L, M));
                        lines2 = std::max(lines2, rel(vec2dp{c[0], c[1], c[2]},
                                                      vec2dp{cm[0], cm[1], cm[2]}));
                        mvec2dp_u const Q = get_motor_from_matrix(T);
                        trip_m2 = std::max(trip_m2, same2(Q, M));
                        sign2 = sign2 && (Q.c3 >= 0.0);
                        CHECK(is_same_motion(Q, M));
                        mat3 const Te{{{std::cos(a), -std::sin(a), t.x},
                                       {std::sin(a), std::cos(a), t.y},
                                       {0.0, 0.0, 1.0}}};
                        trip_t2 = std::max(
                            trip_t2, relm(motion_matrix(get_motor_from_matrix(Te)), Te));
                    }
                }
            }
        }
        // measured, with and without fused multiply-add: points 2.2e-16 / 2.6e-16, lines
        // 3.5e-16 / 3.5e-16, M -> T -> M 1.1e-16 / 1.1e-16, T -> M -> T 2.5e-16 / 2.5e-16
        CHECK(pts2 < 1.0e-14);
        CHECK(lines2 < 1.0e-14);
        CHECK(trip_m2 < 1.0e-14);
        CHECK(trip_t2 < 1.0e-14);
        CHECK(sign2); // the e321 component of the motor read back is not negative
        // the column convention: a quarter turn carries e1 to e2
        mat3 const T90 = motion_matrix(get_motor(O_2dp, value_t(0.5 * pi)));
        CHECK(std::abs(T90[1][0] - 1.0) < 1.0e-15);
        CHECK(std::abs(T90[0][1] + 1.0) < 1.0e-15);
        mvec2dp_u const N1 = rgpr(get_motor(vec2dp{0.5, -1.0, 0.0}),
                                  get_motor(vec2dp{pc.x, pc.y, 1.0}, 2.0));
        mvec2dp_u const N2 =
            rgpr(get_motor(vec2dp{-0.3, 0.7, 0.0}), get_motor(O_2dp, -1.2));
        mat3 const S1 = motion_matrix(N1);
        mat3 S2x = S1, Sm = S1;
        for (auto& row : S2x)
            for (auto& x : row)
                x *= 2.0;
        for (auto& row : Sm)
            for (auto& x : row)
                x = -x;
        mvec2dp_u const P1 = get_motor_from_matrix(S1);
        CHECK(xcheck::coeffs(get_motor_from_matrix(S2x)) == xcheck::coeffs(P1));
        CHECK(xcheck::coeffs(get_motor_from_matrix(Sm)) == xcheck::coeffs(P1));
        // measured, with and without fused multiply-add: 3 M 1.1e-16 / 1.1e-16, -M 0 / 0,
        // the product 1.2e-16 / 2.0e-16
        CHECK(relm(motion_matrix(mvec2dp_u(3.0 * N1)), S1) < 1.0e-14);
        CHECK(relm(motion_matrix(mvec2dp_u(-N1)), S1) < 1.0e-14);
        CHECK(relm(motion_matrix(rgpr(N2, N1)), mul3(motion_matrix(N2), S1)) < 1.0e-14);
        // the refusals
        mat3 Sb = S1;
        Sb[2][1] = 0.1;
        CHECK_THROWS_WITH_AS(
            get_motor_from_matrix(Sb),
            "get_motor_from_matrix: the bottom row is not (0, 0, s) with s != 0",
            std::invalid_argument);
        mat3 Ss = S1;
        Ss[2][2] = 0.0;
        CHECK_THROWS_WITH_AS(
            get_motor_from_matrix(Ss),
            "get_motor_from_matrix: the bottom row is not (0, 0, s) with s != 0",
            std::invalid_argument);
        mat3 So = S1;
        So[0][0] *= 1.001;
        CHECK_THROWS_WITH_AS(
            get_motor_from_matrix(So),
            "get_motor_from_matrix: the rotation block is not orthonormal",
            std::invalid_argument);
        mat3 Sr = S1; // a reflection: the second column reversed
        Sr[0][1] = -Sr[0][1];
        Sr[1][1] = -Sr[1][1];
        CHECK_THROWS_WITH_AS(
            get_motor_from_matrix(Sr),
            "get_motor_from_matrix: the rotation block is not right-handed",
            std::invalid_argument);
    }

    TEST_CASE("pga3dp: reading a motor near a full turn - far sheet, band, shortest")
    {
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the band and the digits lost near it "
                    "are placed in double's units");
            return;
        }
        fmt::println("pga3dp: the logarithm's conditioning near a full turn");

        // A screw about a line off the origin, full angle 2 pi - d, pitch 0.3
        // (ga_docu.pdf, "Conditioning near a full turn"). Read on the FAR sheet -- rlog's
        // formulas without its switch to -M, as until 2026-10-27 -- the rounding of the
        // motor's components (~1e-16) reaches the result multiplied by phi / sin(phi),
        // phi the half angle, which grows as 2 pi / d. rlog reads -M once 1 + cos(phi) <=
        // 64 eps (a full angle within 7.5e-7 of a full turn), so its own factor is at
        // most 8.33e6, reached at the band's edge (the documentation's 8.3e6);
        // rlog_shortest reads the shortest representative, half angle <= pi / 2, factor
        // <= pi / 2, at every angle.
        //
        // THE GATE is the documented bound: a rounding of about 1e-16 relative to size,
        // passed on multiplied by the factor of the representative that is read. The
        // rounding the factor amplifies is that of the motor's BULK -- the displacement
        // terms (delta / 2) cos(phi), whose difference rlog takes to find the axis -- so
        // its size is the bulk norm, ~delta / 2 near a full turn, and the error grows
        // with the displacement; the rest of the reading carries a rounding of size ~1
        // that is not amplified:
        //
        //     error < 32 * 1e-16 * (factor * |bulk(M)| + 1)
        //
        // Measured: up to 16 such roundings (4000 angles outside the band, displacements
        // 0.3 to 10; 1.5e-9 for this screw, 1.6e-8 for a displacement of 3). The factor
        // 32 leaves room for another math library's rounding (MSVC gives 3.8e-10 at d =
        // 8e-7, where this one gives 1.8e-10).
        bivec3dp const l =
            unitize(join(vec3dp{0.3, -0.2, 0.0, 1.0}, vec3dp{0.5, 0.4, 1.0, 1.0}));
        auto err = [](mvec3dp_e const& M, bivec3dp const& B) { // the motion read back
            bivec3dp const e = motion_error_body(M, rexp(B));
            return std::sqrt(value_t(bulk_nrm_sq(e) + weight_nrm_sq(e)));
        };
        value_t const rounding = 1.0e-16; // relative to size, as documented
        value_t const roundings = 32.0;   // measured: up to 16
        auto bound = [=](value_t factor, value_t bulk) {
            return roundings * rounding * (factor * bulk + value_t(1.0));
        };
        // the factor phi / sin(phi) of the representative a reading divides: M, or -M
        auto factor_of = [](mvec3dp_e const& M, bool negated) {
            auto const g = gr2(M);
            value_t const s = std::sqrt(g.vx * g.vx + g.vy * g.vy + g.vz * g.vz);
            return std::atan2(s, negated ? -value_t(M.c7) : value_t(M.c7)) / s;
        };
        auto bulk_of = [](mvec3dp_e const& M) {
            return std::sqrt(value_t(bulk_nrm_sq(M)));
        };
        auto far_sheet = [](mvec3dp_e const& M) { // rlog without the switch to -M
            auto const Bm = gr2(M);
            value_t const s = std::sqrt(Bm.vx * Bm.vx + Bm.vy * Bm.vy + Bm.vz * Bm.vz);
            value_t const phi = std::atan2(s, value_t(M.c7));
            value_t const lx = Bm.vx / s, ly = Bm.vy / s, lz = Bm.vz / s,
                          dist = -M.c0 / s;
            value_t const mx = (Bm.mx - lx * dist * M.c7) / s,
                          my = (Bm.my - ly * dist * M.c7) / s,
                          mz = (Bm.mz - lz * dist * M.c7) / s;
            return bivec3dp{phi * lx,
                            phi * ly,
                            phi * lz,
                            phi * mx + dist * lx,
                            phi * my + dist * ly,
                            phi * mz + dist * lz};
        };
        fmt::println("    {:>18s} {:>10s} {:>10s} {:>8s} {:>10s} {:>14s}",
                     "short of 2 pi", "phi/sin", "far sheet", "switch", "rlog",
                     "rlog_shortest");
        for (value_t const d : {1.0e-3, 1.0e-6, 8.0e-7, 7.0e-7, 1.0e-7, 1.0e-9}) {
            CAPTURE(d);
            auto const M = get_motor(l, 2.0 * pi - d, 0.3);
            auto const g = gr2(M);
            value_t const s = std::sqrt(g.vx * g.vx + g.vy * g.vy + g.vz * g.vz);
            value_t const phi = std::atan2(s, value_t(M.c7));
            bool const switched = value_t(M.c7) <= -1.0 + 64.0 * eps;
            value_t const e_far = err(M, far_sheet(M));
            value_t const e_rlog = err(M, rlog(M));
            value_t const e_short = err(M, rlog_shortest(M));
            value_t const f_rlog = factor_of(M, switched);
            CHECK(switched == (d < 7.5e-7));           // the band
            CHECK(f_rlog < 8.4e6);                     // rlog's factor: <= 8.33e6
            CHECK(e_rlog < bound(f_rlog, bulk_of(M))); // rlog, both sides of it
            CHECK(e_short < 1.0e-15);                  // the shortest, everywhere
            if (d <= 1.0e-6) CHECK(e_far > 1.0e-11);   // the far sheet loses digits
            if (switched) CHECK(e_rlog < 1.0e-15);     // inside the band: none
            // inside the band rlog reads the short remainder, not nearly a full turn
            bivec3dp const B = 2.0 * rlog(M);
            value_t const angle = std::sqrt(B.vx * B.vx + B.vy * B.vy + B.vz * B.vz);
            CHECK(std::abs(angle - (switched ? d : 2.0 * pi - d)) < 1.0e-9);
            fmt::println("    {:18.1e} {:10.2e} {:10.2e} {:>8s} {:10.2e} {:14.2e}", d,
                         phi / s, e_far, switched ? "yes" : "no", e_rlog, e_short);
        }
        // the band's edge, where rlog's factor is largest: 48 angles just outside it, for
        // this screw, for a pure rotation (nothing to amplify: read to 1e-14) and for a
        // displacement of 3. The sweep has to SEE the amplification -- its worst error at
        // least one rounding times the factor and the bulk -- or the gate above it would
        // be checking a floor
        fmt::println(
            "    the band's edge, 48 angles from 7.6e-7 to 1.16e-6 short of 2 pi:");
        fmt::println("    {:>18s} {:>10s} {:>10s} {:>10s} {:>10s}", "displacement",
                     "|bulk|", "rlog", "roundings", "gate");
        for (value_t const disp : {0.0, 0.3, 3.0}) {
            CAPTURE(disp);
            value_t worst = 0.0, worst_roundings = 0.0, gate = 0.0, bulk = 0.0;
            for (int k = 0; k < 48; ++k) {
                value_t const d = value_t(7.6e-7 + 4.0e-7 * k / 47.0);
                CAPTURE(d);
                auto const M = get_motor(l, 2.0 * pi - d, disp);
                CHECK_FALSE(value_t(M.c7) <= -1.0 + 64.0 * eps); // outside the band
                value_t const f_rlog = factor_of(M, false);
                value_t const e_rlog = err(M, rlog(M));
                bulk = bulk_of(M);
                CHECK(f_rlog < 8.4e6);
                CHECK(e_rlog < bound(f_rlog, bulk));
                CHECK(err(M, rlog_shortest(M)) < bound(factor_of(M, true), bulk));
                if (disp == 0.0) CHECK(e_rlog < 1.0e-14);
                worst = std::max(worst, e_rlog);
                gate = std::max(gate, bound(f_rlog, bulk));
                if (disp > 0.0) {
                    worst_roundings =
                        std::max(worst_roundings, e_rlog / (f_rlog * rounding * bulk));
                }
            }
            if (disp > 0.0)
                CHECK(worst_roundings > 1.0); // the sweep sees the amplification
            fmt::println("    {:18.1f} {:10.2e} {:10.2e} {:10.1f} {:10.2e}", disp, bulk,
                         worst, worst_roundings, gate);
        }
        // the shortest representative's worst case: a half turn, factor pi / 2
        auto const H = get_motor(l, pi, 0.3);
        auto const gh = gr2(H);
        value_t const sh = std::sqrt(gh.vx * gh.vx + gh.vy * gh.vy + gh.vz * gh.vz);
        CHECK(std::abs(std::atan2(sh, value_t(H.c7)) / sh - 0.5 * pi) < 1.0e-12);
        CHECK(err(H, rlog_shortest(H)) < 1.0e-15);
        fmt::println("    a half turn: phi/sin {:.2f}, rlog_shortest {:.2e}",
                     std::atan2(sh, value_t(H.c7)) / sh, err(H, rlog_shortest(H)));
        fmt::println("");
    }

    TEST_CASE("pga2dp / pga3dp: the transwedge sums are the geometric products on every "
              "basis pair")
    {
        fmt::println("pga2dp / pga3dp: the transwedge sums are the geometric products on "
                     "every basis pair");

        // eqn. (grp_twdg) of the documentation from the algebra's own wedge, regressive
        // wedge, complements and dual, on every pair of basis blades; the regressive form
        // where the algebra has a regressive geometric product. The falsifiers: the
        // other sign pattern, (-1)^(k(k+1)/2), and the complement in place of the dual,
        // which only an identity metric cannot tell apart
        struct twdg_pga2dp {
            static mvec2dp lc(mvec2dp const& x) { return cmpl(x); }
            static mvec2dp rc(mvec2dp const& x) { return cmpl(x); }
            static mvec2dp rd(mvec2dp const& x) { return bulk_dual(x); }
            static mvec2dp w(mvec2dp const& x, mvec2dp const& y)
            {
                return hd::ga::pga::wdg(x, y);
            }
            static mvec2dp rw(mvec2dp const& x, mvec2dp const& y)
            {
                return hd::ga::pga::rwdg(x, y);
            }
            static mvec2dp gp(mvec2dp const& x, mvec2dp const& y) { return x * y; }
            static mvec2dp rgp(mvec2dp const& x, mvec2dp const& y)
            {
                return hd::ga::pga::rgpr(x, y);
            }
        };
        struct twdg_pga3dp {
            static mvec3dp lc(mvec3dp const& x) { return l_cmpl(x); }
            static mvec3dp rc(mvec3dp const& x) { return r_cmpl(x); }
            static mvec3dp rd(mvec3dp const& x) { return r_bulk_dual(x); }
            static mvec3dp w(mvec3dp const& x, mvec3dp const& y)
            {
                return hd::ga::pga::wdg(x, y);
            }
            static mvec3dp rw(mvec3dp const& x, mvec3dp const& y)
            {
                return hd::ga::pga::rwdg(x, y);
            }
            static mvec3dp gp(mvec3dp const& x, mvec3dp const& y) { return x * y; }
            static mvec3dp rgp(mvec3dp const& x, mvec3dp const& y)
            {
                return hd::ga::pga::rgpr(x, y);
            }
        };
        CHECK(transwedge::gpr_mismatches<mvec2dp, 3, twdg_pga2dp>() == 0);
        CHECK(transwedge::rgpr_mismatches<mvec2dp, 3, twdg_pga2dp>() == 0);
        CHECK(transwedge::gpr_mismatches<mvec2dp, 3, twdg_pga2dp>(true) > 0);
        CHECK(transwedge::gpr_mismatches<mvec2dp, 3, twdg_pga2dp>(false, true) > 0);
        CHECK(transwedge::gpr_mismatches<mvec3dp, 4, twdg_pga3dp>() == 0);
        CHECK(transwedge::rgpr_mismatches<mvec3dp, 4, twdg_pga3dp>() == 0);
        CHECK(transwedge::gpr_mismatches<mvec3dp, 4, twdg_pga3dp>(true) > 0);
        CHECK(transwedge::gpr_mismatches<mvec3dp, 4, twdg_pga3dp>(false, true) > 0);
    }

    TEST_CASE("pga3dp: the Baker-Campbell-Hausdorff series to third order ties rexp, "
              "rlog and rcmt -- Doran & Lasenby (11.75)")
    {
        // Doran & Lasenby's (11.75) carries over to motors with the regressive product:
        // for bivectors A and B,
        //
        //     rlog(rexp(A) (x) rexp(B))
        //       = A + B + rcmt(A, B) + 1/3 (rcmt(A, rcmt(A, B)) + rcmt(B, rcmt(B, A)))
        //         + O(s^4)
        //
        // with (x) = rgpr and rcmt(A, B) = (A (x) B - B (x) A) / 2, half the regressive
        // commutator, as D&L's A x B is half the commutator (with the full commutator
        // the coefficients are 1/2 and 1/12). The motor joints' integrator uses the same
        // series: its correction Omega + 1/2 rcmt(B, Omega) + 1/12 rcmt(B, rcmt(B,
        // Omega)), for a motor M (x) rexp(1/2 B), is the part of it linear in the second
        // argument. A0 and B0 below each turn and translate. With A = s A0 and B = s B0
        // the remainder falls 16x per halving of s, a gate on the ORDER; the series with
        // 1/2 rcmt or -rcmt in its second-order term falls only 4x, without its
        // third-order term 8x. Measured over s = 0.1, 0.05, 0.025, with and without
        // fused multiply-add: the series 15.76 and 15.80 (its remainder 4.2e-8 at
        // s = 0.025), with 1/2 rcmt and with -rcmt 4.00 and 4.00, without the third
        // order 8.00 and 8.00.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        bivec3dp const A0{0.3, -0.7, 0.5, 0.6, -0.2, 0.4};
        bivec3dp const B0{-0.4, 0.2, 0.9, -0.3, 0.8, 0.1};
        auto remainder = [&](value_t s, value_t k2, value_t k3) {
            bivec3dp const A = s * A0, B = s * B0;
            bivec3dp const series = A + B + k2 * rcmt(A, B) +
                                    k3 * (rcmt(A, rcmt(A, B)) + rcmt(B, rcmt(B, A)));
            return std::sqrt(
                value_t(hd::ga::detail::coeff_sq(rlog(rgpr(rexp(A), rexp(B))) - series)));
        };
        auto falls = [&](value_t k2, value_t k3) {
            value_t const e0 = remainder(value_t(0.1), k2, k3);
            value_t const e1 = remainder(value_t(0.05), k2, k3);
            value_t const e2 = remainder(value_t(0.025), k2, k3);
            return std::array<value_t, 2>{e0 / e1, e1 / e2};
        };
        // rcmt is half the regressive commutator, relative to the operands' sizes
        // (measured 8.0e-17, with and without fused multiply-add)
        auto size = [](mvec3dp const& X) {
            return std::sqrt(value_t(hd::ga::detail::coeff_sq(X)));
        };
        mvec3dp const AB = rgpr(mvec3dp(A0), mvec3dp(B0));
        mvec3dp const BA = rgpr(mvec3dp(B0), mvec3dp(A0));
        CHECK(size(mvec3dp(rcmt(A0, B0)) - value_t(0.5) * (AB - BA)) /
                  (size(mvec3dp(A0)) * size(mvec3dp(B0))) <
              1.0e-15);
        auto const dl = falls(value_t(1.0), value_t(1.0 / 3.0));
        auto const half = falls(value_t(0.5), value_t(1.0 / 3.0));
        auto const minus = falls(value_t(-1.0), value_t(1.0 / 3.0));
        auto const second = falls(value_t(1.0), value_t(0.0));
        for (value_t const r : dl) {
            CHECK(r > 14.0);
            CHECK(r < 18.0);
        }
        // FALSIFICATION: 1/2 rcmt or -rcmt in the second-order term leaves an O(s^2)
        // remainder, falling 4x; the series cut after its second order an O(s^3) one, 8x
        for (value_t const r : half)
            CHECK(std::abs(r - 4.0) < 0.5);
        for (value_t const r : minus)
            CHECK(std::abs(r - 4.0) < 0.5);
        for (value_t const r : second)
            CHECK(std::abs(r - 8.0) < 0.5);
    }

    TEST_CASE("pga2dp / pga3dp: a weight that is only rounding is no weight")
    {
        // The weight's floor is absolute (detail::check_unitization, has_weight). A plane
        // met with itself, computed two ways, is rounding in every component, its weight
        // not small against the rest: judged against the object's own size it would be a
        // line, a different one each time. The same for a line met with itself in 2D.
        auto const small_against_itself = [](auto const& x) {
            value_t const e = hd::ga::detail::safe_epsilon<value_t>();
            return !(value_t(weight_nrm_sq(x)) > e * e * hd::ga::detail::coeff_sq(x));
        };
        int lines = 0, points = 0, relative = 0;
        for (int i = 1; i <= 500; ++i) {
            value_t const c = std::cos(value_t(0.01) * i),
                          s = std::sin(value_t(0.01) * i);
            bool weighted = true;
            trivec3dp const t{c, s, value_t(0.3), value_t(-1.7)};
            bivec3dp const l = rwdg(unitize(t), unitize(value_t(i) * t));
            CHECK(try_unitize(l, &weighted) == l);
            lines += weighted;
            relative += !small_against_itself(l);
            bivec2dp const g{c, s, value_t(-1.7)};
            vec2dp const p = rwdg(unitize(g), unitize(value_t(i) * g));
            CHECK(try_unitize(p, &weighted) == p);
            points += weighted;
            relative += !small_against_itself(p);
        }
        CHECK(lines == 0);
        CHECK(points == 0);
        CHECK(relative > 0); // FALSIFICATION: the rule relative to the object's size

        // a small triangle: the wedge of its points is refused, its normal rounding for
        // the most part; from the edges, whose differences are exact, the plane is good,
        // and join() takes them by itself
        value_t const h =
            value_t(0.03125) * std::sqrt(std::numeric_limits<value_t>::epsilon());
        vec3dp const P{value_t(0.75), value_t(-0.5), value_t(0.625), 1};
        vec3dp const Q{P.x + 5 * h, P.y + 3 * h, P.z - 2 * h, 1};
        vec3dp const T{P.x - h, P.y + 4 * h, P.z + 6 * h, 1};
        bool weighted = true;
        (void)try_unitize(wdg(wdg(P, Q), T), &weighted);
        CHECK_FALSE(weighted);
        vec3dp const a = bulk_normalize(Q - P), b = bulk_normalize(T - P);
        trivec3dp const plane = try_unitize(wdg(P, wdg(a, b)), &weighted);
        CHECK(weighted);
        vec3d const n = to_vec3d(plane);
        CHECK(std::abs(value_t(ega::dot(n, to_vec3d(a)))) < scaled_tol(1.0e-15));
        CHECK(std::abs(value_t(ega::dot(n, to_vec3d(b)))) < scaled_tol(1.0e-15));
        CHECK(std::abs(value_t(wdg(P, plane))) < scaled_tol(1.0e-15));
        trivec3dp const joined = join(P, Q, T);
        CHECK(is_close((value_t(1.0) / value_t(weight_nrm(joined))) * joined,
                       (value_t(1.0) / value_t(weight_nrm(plane))) * plane));
    }

    TEST_CASE("pga2dp / pga3dp: a product evaluates the terms of its algebra and no more")
    {
        // one multiplication for every pair of basis blades whose product is not zero,
        // one addition less than terms for every coefficient; the smallest number of
        // operand pairs says that the overloads were found (ga_test_op_count.hpp)
        using op_count::check_products;

        op_count::types<scalar2dp, vec2dp, bivec2dp, pscalar2dp, mvec2dp_e, mvec2dp_u,
                        mvec2dp> const of_pga2dp;
        CHECK(check_products(of_pga2dp, "pga2dp geometric", OP_COUNT_PRODUCT(a * b)) >=
              49);
        CHECK(check_products(of_pga2dp, "pga2dp wdg", OP_COUNT_PRODUCT(wdg(a, b))) >= 49);
        CHECK(check_products(of_pga2dp, "pga2dp rwdg", OP_COUNT_PRODUCT(rwdg(a, b))) >=
              49);
        CHECK(check_products(of_pga2dp, "pga2dp dot", OP_COUNT_PRODUCT(dot(a, b))) >= 7);
        CHECK(check_products(of_pga2dp, "pga2dp rdot", OP_COUNT_PRODUCT(rdot(a, b))) >=
              7);
        CHECK(check_products(of_pga2dp, "pga2dp <<", OP_COUNT_PRODUCT(a << b)) >= 17);
        CHECK(check_products(of_pga2dp, "pga2dp >>", OP_COUNT_PRODUCT(a >> b)) >= 17);
        CHECK(check_products(of_pga2dp, "pga2dp cmt", OP_COUNT_PRODUCT(cmt(a, b))) >= 17);
        CHECK(check_products(of_pga2dp, "pga2dp rgpr", OP_COUNT_PRODUCT(rgpr(a, b))) >=
              49);
        CHECK(check_products(of_pga2dp, "pga2dp rcmt", OP_COUNT_PRODUCT(rcmt(a, b))) >=
              17);
        CHECK(check_products(of_pga2dp, "pga2dp twdg1", OP_COUNT_PRODUCT(twdg1(a, b))) >=
              6);
        CHECK(check_products(of_pga2dp, "pga2dp rtwdg1",
                             OP_COUNT_PRODUCT(rtwdg1(a, b))) >= 6);

        op_count::types<scalar3dp, vec3dp, bivec3dp, trivec3dp, pscalar3dp, mvec3dp_e,
                        mvec3dp_u, mvec3dp> const of_pga3dp;
        CHECK(check_products(of_pga3dp, "pga3dp geometric", OP_COUNT_PRODUCT(a * b)) >=
              64);
        CHECK(check_products(of_pga3dp, "pga3dp wdg", OP_COUNT_PRODUCT(wdg(a, b))) >= 64);
        CHECK(check_products(of_pga3dp, "pga3dp rwdg", OP_COUNT_PRODUCT(rwdg(a, b))) >=
              64);
        CHECK(check_products(of_pga3dp, "pga3dp dot", OP_COUNT_PRODUCT(dot(a, b))) >= 8);
        CHECK(check_products(of_pga3dp, "pga3dp rdot", OP_COUNT_PRODUCT(rdot(a, b))) >=
              8);
        CHECK(check_products(of_pga3dp, "pga3dp <<", OP_COUNT_PRODUCT(a << b)) >= 26);
        CHECK(check_products(of_pga3dp, "pga3dp >>", OP_COUNT_PRODUCT(a >> b)) >= 26);
        CHECK(check_products(of_pga3dp, "pga3dp cmt", OP_COUNT_PRODUCT(cmt(a, b))) >= 26);
        CHECK(check_products(of_pga3dp, "pga3dp rgpr", OP_COUNT_PRODUCT(rgpr(a, b))) >=
              64);
        CHECK(check_products(of_pga3dp, "pga3dp rcmt", OP_COUNT_PRODUCT(rcmt(a, b))) >=
              26);
        CHECK(check_products(of_pga3dp, "pga3dp twdg1", OP_COUNT_PRODUCT(twdg1(a, b))) >=
              10);
        CHECK(check_products(of_pga3dp, "pga3dp rtwdg1",
                             OP_COUNT_PRODUCT(rtwdg1(a, b))) >= 10);
    }

    TEST_CASE("pga2dp / pga3dp: what moving evaluates, for one object and for many")
    {
        using op_count::batch_ops, op_count::count, op_count::count_batch;
        using op_count::general, op_count::of, op_count::ops;

        // one object: the sandwich with the whole translation in one of its two products
        // and without what cancels; a list of them: the motor's products collected into a
        // matrix, once
        auto const M2 = general<mvec2dp_u>();
        auto const P2 = general<vec2dp>();
        auto const l2 = general<bivec2dp>();
        CHECK(count([&] { return move2dp(P2, M2); }) == ops{13, 8});
        CHECK(count([&] { return move2dp(l2, M2); }) == ops{14, 7});
        CHECK(count([&] { return rgpr(M2, M2); }) == ops{12, 8});
        batch_ops const points2 = count_batch([&](std::size_t n) {
            return move2dp(std::vector<of<vec2dp>>(n, general<vec2dp>()), M2);
        });
        CHECK(points2.once == ops{7, 6});
        CHECK(points2.each == ops{7, 4});
        batch_ops const lines2 = count_batch([&](std::size_t n) {
            return move2dp(std::vector<of<bivec2dp>>(n, general<bivec2dp>()), M2);
        });
        CHECK(lines2.once == ops{7, 6});
        CHECK(lines2.each == ops{7, 4});

        auto const M = general<mvec3dp_e>();
        auto const P = general<vec3dp>();
        auto const l = general<bivec3dp>();
        auto const t = general<trivec3dp>();
        CHECK(count([&] { return move3dp(P, M); }) == ops{33, 25});
        CHECK(count([&] { return move3dp(l, M); }) == ops{60, 50});
        CHECK(count([&] { return move3dp(t, M); }) == ops{34, 24});
        CHECK(count([&] { return rgpr(M, M); }) == ops{48, 40});
        batch_ops const points = count_batch([&](std::size_t n) {
            return move3dp(std::vector<of<vec3dp>>(n, general<vec3dp>()), M);
        });
        CHECK(points.once == ops{22, 30});
        CHECK(points.each == ops{13, 9});
        batch_ops const lines = count_batch([&](std::size_t n) {
            return move3dp(std::vector<of<bivec3dp>>(n, general<bivec3dp>()), M);
        });
        CHECK(lines.once == ops{26, 43});
        CHECK(lines.each == ops{27, 21});
        batch_ops const planes = count_batch([&](std::size_t n) {
            return move3dp(std::vector<of<trivec3dp>>(n, general<trivec3dp>()), M);
        });
        CHECK(planes.once == ops{22, 30});
        CHECK(planes.each == ops{13, 9});
    }
}
