// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include "ga/ga_pga.hpp"
#include "ga_test_tolerance.hpp" // scaled_tol

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)

/////////////////////////////////////////////////////////////////////////////////////////
// PGA operations that need a finite object: a motor about a fixed point or a fixed line,
// or from two mirrors or lines, is refused for an IDEAL one, which has no position
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("PGA preconditions")
{
    TEST_CASE("pga2dp: get_motor needs a finite fixed point")
    {
        vec2dp const ideal(1.0, 2.0, 0.0); // a direction, not a point
        CHECK_THROWS_WITH_AS((void)get_motor(ideal, pi / 2), doctest::Contains("ideal"),
                             std::invalid_argument);

        // a non-unitized finite point is accepted and acts as its unitized self
        vec2dp const P(2.0, 4.0, 2.0);
        auto const M = get_motor(P, pi / 2);
        CHECK(move2dp(unitize(P), M) == unitize(P));

        // the angle forgotten, it compiles: the point is read as a displacement, its
        // weight ignored
        CHECK(move2dp(O_2dp, get_motor(P)) == vec2dp(2.0, 4.0, 1.0));
    }

    TEST_CASE("pga3dp: get_motor needs a finite rotation axis")
    {
        // a line at infinity (zero weight) has no axis to turn about
        bivec3dp const ideal(0.0, 0.0, 0.0, 1.0, 0.0, 0.0);
        CHECK_THROWS_WITH_AS((void)get_motor(ideal, pi / 2), doctest::Contains("ideal"),
                             std::invalid_argument);

        // the axis itself stays fixed under the motor
        bivec3dp const L = join(vec3dp(1.0, 0.0, 0.0, 1.0), vec3dp(1.0, 0.0, 1.0, 1.0));
        auto const M = get_motor(L, pi / 3);
        CHECK(move3dp(vec3dp(1.0, 0.0, 0.5, 1.0), M) == vec3dp(1.0, 0.0, 0.5, 1.0));
    }

    TEST_CASE("pga2dp / pga3dp: a motor from two mirrors or lines needs finite ones")
    {
        // the horizon is no mirror, and a line in it has no place to be carried from or
        // to. Until 2026-12-31 the mirrors gave a product of weight 0, and the 3D lines
        // NaN or, with the division guard, a message about a multivector's weight
        bivec2dp const g1 = join(vec2dp(0.0, 0.0, 1.0), vec2dp(3.0, 1.0, 1.0));
        bivec2dp const g2 = join(vec2dp(0.0, 2.0, 1.0), vec2dp(1.0, 5.0, 1.0));
        bivec2dp const g_ideal(0.0, 0.0, 1.0);
        for (auto const& [a, b] : {std::pair{g1, g_ideal}, std::pair{g_ideal, g1},
                                   std::pair{g1, bivec2dp{}}}) {
            CHECK_THROWS_WITH_AS((void)get_motor_from_lines(a, b),
                                 doctest::Contains("get_motor_from_lines: Cannot use "
                                                   "ideal lines"),
                                 std::invalid_argument);
        }

        trivec3dp const p1(2.0, 0.0, 0.0, 1.0), p2(0.0, 3.0, 1.0, 1.0);
        trivec3dp const p_ideal(0.0, 0.0, 0.0, 1.0);
        for (auto const& [a, b] : {std::pair{p1, p_ideal}, std::pair{p_ideal, p1},
                                   std::pair{p1, trivec3dp{}}}) {
            CHECK_THROWS_WITH_AS((void)get_motor_from_planes(a, b),
                                 doctest::Contains("get_motor_from_planes: Cannot use "
                                                   "ideal planes"),
                                 std::invalid_argument);
        }

        bivec3dp const l1 = join(vec3dp(1.0, 2.0, 3.0, 1.0), vec3dp(2.0, 2.5, 1.0, 1.0));
        bivec3dp const l2 = join(vec3dp(0.0, 0.0, 1.0, 1.0), vec3dp(1.0, 0.0, 1.0, 1.0));
        bivec3dp const l_ideal(0.0, 0.0, 0.0, 1.0, 2.0, 3.0);
        for (auto const& [a, b] : {std::pair{l1, l_ideal}, std::pair{l_ideal, l1},
                                   std::pair{l1, bivec3dp{}}}) {
            CHECK_THROWS_WITH_AS((void)get_motor_from_lines(a, b),
                                 doctest::Contains("get_motor_from_lines: Cannot use "
                                                   "ideal lines"),
                                 std::invalid_argument);
        }

        // finite ones of any weight give a unit motor; parallel mirrors, which meet in
        // the horizon, are finite themselves and give a translation
        auto const is_unit = [](auto const& M) {
            return std::abs(value_t(weight_nrm(M)) - value_t(1.0)) < value_t(8.0) * eps;
        };
        CHECK(is_unit(get_motor_from_lines(g1, bivec2dp(0.5 * g2))));
        CHECK(is_unit(get_motor_from_planes(p1, p2)));
        CHECK(is_unit(get_motor_from_lines(bivec3dp(3.0 * l1), l2)));
        trivec3dp const at_x1(1.0, 0.0, 0.0, -1.0), at_x3(1.0, 0.0, 0.0, -3.0);
        CHECK(is_close(move3dp(O_3dp, get_motor_from_planes(at_x1, at_x3)),
                       vec3dp(4.0, 0.0, 0.0, 1.0)));
    }

    TEST_CASE("pga2dp / pga3dp: a normal is a direction, and it needs a finite plane")
    {
        // both arguments are vectors: exchanged, the point stands where the normal
        // belongs, and its weight gives it away
        vec3dp const P(0.0, 0.0, 2.0, 1.0);
        CHECK_THROWS_WITH_AS((void)plane_from_normal(P, e3_3dp),
                             doctest::Contains("plane_from_normal: the normal carries"),
                             std::invalid_argument);
        vec2dp const Q(0.0, 2.0, 1.0);
        CHECK_THROWS_WITH_AS((void)line_from_normal(Q, e2_2dp),
                             doctest::Contains("line_from_normal: the normal carries"),
                             std::invalid_argument);
#if defined(_HD_GA_EXTENDED_TEST_DIV_BY_ZERO)
        // a zero normal, a point at infinity, the plane and the line at infinity
        CHECK_THROWS_WITH_AS((void)plane_from_normal(vec3dp{}, P),
                             doctest::Contains("normal (plane_from_normal) is zero"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)line_from_normal(vec2dp{}, Q),
                             doctest::Contains("normal (line_from_normal) is zero"),
                             std::runtime_error);
        CHECK_THROWS_AS((void)plane_from_normal(e3_3dp, e1_3dp), std::runtime_error);
        CHECK_THROWS_AS((void)line_from_normal(e2_2dp, e1_2dp), std::runtime_error);
        // the same with Euclidean arguments
        CHECK_THROWS_AS((void)plane_from_normal(vec3d{}, vec3d(0.0, 0.0, 2.0)),
                        std::runtime_error);
        CHECK_THROWS_AS((void)plane_from_normal(vec3d(0.0, 0.0, 1.0), e1_3dp),
                        std::runtime_error);
        CHECK_THROWS_AS((void)line_from_normal(vec2d{}, vec2d(0.0, 2.0)),
                        std::runtime_error);
        CHECK_THROWS_AS((void)line_from_normal(vec2d(0.0, 1.0), e1_2dp),
                        std::runtime_error);
        CHECK_THROWS_AS((void)normal_from_plane(trivec3dp(0.0, 0.0, 0.0, 2.0)),
                        std::runtime_error);
        CHECK_THROWS_AS((void)normal_from_line(bivec2dp(0.0, 0.0, 2.0)),
                        std::runtime_error);
#endif
    }

    TEST_CASE("pga2dp / pga3dp: an ideal line or plane has no angle")
    {
        // the angle is that of the unitized objects; one at infinity (zero weight) has
        // no attitude to measure, so it is refused rather than reported as pi/2
        bivec2dp const l2 = join(vec2dp(0.0, 0.0, 1.0), vec2dp(1.0, 1.0, 1.0));
        bivec2dp const ideal2(0.0, 0.0, 3.0);
        CHECK_THROWS_WITH_AS((void)angle(ideal2, l2), doctest::Contains("angle: line"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)angle(l2, ideal2), doctest::Contains("angle: line"),
                             std::runtime_error);
        CHECK(angle(l2, 2.0 * join(vec2dp(0.0, 0.0, 1.0), vec2dp(1.0, 0.0, 1.0))) ==
              doctest::Approx(pi / 4));

        bivec3dp const l3 = join(vec3dp(0.0, 0.0, 0.0, 1.0), vec3dp(1.0, 0.0, 0.0, 1.0));
        bivec3dp const ideal_l(0.0, 0.0, 0.0, 1.0, 2.0, 3.0);
        trivec3dp const pl(0.0, 0.0, 1.0, -3.0); // z == 3
        trivec3dp const ideal_p(0.0, 0.0, 0.0, 2.0);
        CHECK_THROWS_WITH_AS((void)angle(ideal_l, l3), doctest::Contains("angle: line"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)angle(l3, ideal_l), doctest::Contains("angle: line"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)angle(ideal_p, l3), doctest::Contains("angle: plane"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)angle(pl, ideal_l), doctest::Contains("angle: line"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)angle(l3, ideal_p), doctest::Contains("angle: plane"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)angle(ideal_l, pl), doctest::Contains("angle: line"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)angle(ideal_p, pl), doctest::Contains("angle: plane"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)angle(pl, ideal_p), doctest::Contains("angle: plane"),
                             std::runtime_error);

        // finite objects still measure, whatever their scale: the x axis lies in z == 3's
        // attitude (angle 0 to the plane), and two parallel planes are at 0
        CHECK(angle(3.0 * pl, l3) == doctest::Approx(0.0));
        CHECK(angle(l3, 0.5 * pl) == doctest::Approx(0.0));
        CHECK(angle(pl, 2.0 * pl) == doctest::Approx(0.0));
        CHECK(angle(l3, 4.0 * l3) == doctest::Approx(0.0));
    }

    TEST_CASE(
        "pga3dp / pga2dp / ega3d: inverse refuses a singular linear map, not a small "
        "one")
    {
        // inverse(f) divides the adjugate by det(f) and refuses when |det(f)| is
        // negligible against Hadamard's bound, the product of the columns' sizes; the
        // adjugate exists for every map. A regular map scaled by 1e-9 is small, not
        // singular.
        std::array<std::array<value_t, 4>, 4> const m4{{{2.0, 1.0, 0.0, 3.0},
                                                        {0.0, 1.0, 4.0, 1.0},
                                                        {1.0, 0.0, 1.0, 1.0},
                                                        {0.5, 0.0, 0.0, 0.5}}};
        std::array<std::array<value_t, 3>, 3> const m3{
            {{2.0, 1.0, 3.0}, {0.0, 1.0, 1.0}, {1.0, 0.0, 1.0}}};
        // column 4 of m4 is the sum of columns 1 and 2, column 3 of m3 likewise: det == 0
        linear_map3dp const s4(m4);
        linear_map2dp const s2(m3);
        linear_map3d const s3(m3);
        CHECK(s4.det() == 0.0);
        CHECK(s2.det() == 0.0);
        CHECK(s3.det() == 0.0);
#if defined(_HD_GA_EXTENDED_TEST_DIV_BY_ZERO)
        CHECK_THROWS_WITH_AS((void)inverse(s4),
                             doctest::Contains("linear map is degenerate"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)inverse(s2),
                             doctest::Contains("linear map is degenerate"),
                             std::runtime_error);
        CHECK_THROWS_WITH_AS((void)inverse(s3),
                             doctest::Contains("linear map is degenerate"),
                             std::runtime_error);
#endif
        CHECK_NOTHROW((void)adjugate(s4));
        // a singular map's adjugate has rank 1: its images above grade 1 vanish exactly
        linear_map3dp const a4 = adjugate(s4);
        for (size_t k = 0; k < 6; ++k)
            CHECK(a4.bivec_image(k) == bivec3dp{});
        for (size_t k = 0; k < 4; ++k)
            CHECK(a4.trivec_image(k) == trivec3dp{});
        CHECK(a4.det() == 0.0);

        // small, not singular: 1e-9 times a regular map (det 1e-36 times its own)
        std::array<std::array<value_t, 4>, 4> tiny{};
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < 4; ++j)
                tiny[i][j] = value_t(1.0e-9) * value_t(i == j             ? 2.0
                                                       : (i + j) % 3 == 0 ? 0.5
                                                                          : 0.0);
        linear_map3dp const t(tiny);
        auto const id = grade_matrix<1>(compose(t, inverse(t)));
        for (size_t i = 0; i < 4; ++i)
            for (size_t j = 0; j < 4; ++j)
                CHECK(std::abs(id[i][j] - (i == j ? 1.0 : 0.0)) < scaled_tol(1.0e-14));
    }

    TEST_CASE("pga3dp: a pinhole camera needs positive focal lengths")
    {
        mvec3dp_e const M = rexp(bivec3dp{0.1, 0.2, 0.3, 0.5, -0.5, 1.0});
        CHECK_THROWS_WITH_AS((void)camera3dp(M, 0.0, 800.0, 320.0, 240.0),
                             doctest::Contains("focal lengths"), std::invalid_argument);
        CHECK_THROWS_WITH_AS((void)camera3dp(M, 800.0, -800.0, 320.0, 240.0),
                             doctest::Contains("focal lengths"), std::invalid_argument);
        CHECK_NOTHROW((void)camera3dp(M, 800.0, 800.0, 320.0, 240.0));
    }
}
