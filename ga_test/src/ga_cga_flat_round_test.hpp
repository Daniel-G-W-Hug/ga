// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// Flat or round, in both conformal algebras: is_flat(), is_round(), is_degenerate() and
// what relies on them (position(), direction(), radius_sq(), dipole_points()) answer by
// the LENGTH of an object's radius, so not by its place. Until 2027-01-02 they compared
// the round part with the largest coefficient, which grows with the square of the
// distance: a sphere of radius 1 was a plane from 1.4e6 on in double, from 61 in float,
// and radius_sq() refused it from 7.7e3 and 51 on.
/////////////////////////////////////////////////////////////////////////////////////////

#include <cmath>
#include <initializer_list>
#include <limits>
#include <stdexcept>

#include "doctest/doctest.h"

#include "ga/ga_cga.hpp"
#include "ga/ga_ega.hpp"

#include "ga_test_tolerance.hpp"

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::cga; // use specific operations of CGA (Conformal Algebra)

namespace flat_round {

value_t const meps = std::numeric_limits<value_t>::epsilon();

// the rule until 2027-01-02, which the cases below refute
template <typename X> bool flat_by_coefficients(X const& x)
{
    value_t const round_sq = round_bulk_nrm_sq(x) + round_weight_nrm_sq(x);
    value_t const all_sq = round_sq + flat_bulk_nrm_sq(x) + flat_weight_nrm_sq(x);
    return round_sq <= eps_congruent * eps_congruent * all_sq;
}

// a round object of the radius r that has to read as one: the position within a few
// roundings of its distance, the radius within those of the distance squared
template <typename X, typename P> void check_round(X const& x, P const& p, value_t r)
{
    value_t const d = value_t(ega::nrm(p));
    CHECK(is_round(x));
    CHECK_FALSE(is_degenerate(x));
    CHECK(value_t(ega::nrm(position(x) - p)) <= 8 * meps * (d + r));
    CHECK(std::abs(radius_sq(x) - r * r) <= 8 * meps * (d * d + r * r));
}

template <typename X> void check_flat(X const& x)
{
    CHECK(is_flat(x));
    CHECK(is_degenerate(x));
    CHECK_THROWS_WITH_AS((void)radius_sq(x), doctest::Contains("no round weight"),
                         std::runtime_error);
}

} // namespace flat_round

TEST_SUITE("CGA flat or round")
{
    TEST_CASE("cga2dc / cga3dc: a round object is round wherever it lies")
    {
        using namespace flat_round;
        // the last ones: the earth's radius and a geostationary orbit, in meters
        std::initializer_list<double> const in_double = {0.0,   10.0,  1.0e4, 1.5e6,
                                                         6.4e6, 4.2e7, 1.0e10};
        std::initializer_list<double> const in_float = {0.0, 10.0, 60.0, 100.0, 1.0e4};
        for (double const at : value_t_is_double ? in_double : in_float) {
            value_t const L = value_t(at);
            CAPTURE(L);
            // across the axes, so that no coefficient is zero by the place alone
            auto const p3 =
                vec3d(value_t(0.6) * L, value_t(-0.48) * L, value_t(0.64) * L);
            auto const n3 = vec3d(value_t(0.36), value_t(0.48), value_t(0.8));
            auto const p2 = vec2d(value_t(0.6) * L, value_t(-0.8) * L);
            value_t const r = 1;

            check_round(dipole3dc(p3, r, n3), p3, r);
            check_round(circle3dc(p3, r, n3), p3, r);
            check_round(sphere3dc(p3, r), p3, r);
            check_round(dipole2dc(p2.x, p2.y, r, value_t(0.8), value_t(0.6)), p2, r);
            check_round(circle2dc(p2.x, p2.y, r), p2, r);
            CHECK(is_round(round_point3dc(p3, value_t(0))));
            CHECK(is_round(round_point2dc(p2.x, p2.y, value_t(0))));
            CHECK(value_t(ega::nrm(position(round_point3dc(p3, value_t(0))) - p3)) <=
                  4 * meps * L);

            // a circle gives its normal and not what stands in a line's direction
            CHECK(std::abs(
                      std::abs(value_t(ega::dot(direction(circle3dc(p3, r, n3)), n3))) -
                      1) <= 16 * meps);
        }

        // the old rule takes the sphere for a plane at a distance both precisions hold
        value_t const remote = per_precision(6.4e6, 100.0);
        auto const s = sphere3dc(remote, value_t(0), value_t(0), value_t(1));
        CHECK(flat_by_coefficients(s));
        CHECK(is_round(s));
    }

    TEST_CASE("cga2dc / cga3dc: a large round object is round up to flat_radius")
    {
        using namespace flat_round;
        value_t const R = flat_radius<value_t>, o = 0, i = 1;
        CHECK(R == per_precision(1.0e8, 300.0));
        // round at half of it, flat at twice, about the origin and through it
        for (value_t const at : {o, R / 2}) {
            CAPTURE(at);
            for (value_t const r : {R / 1000, R / 2}) {
                CHECK(is_round(sphere3dc(at, o, o, r)));
                CHECK(is_round(circle3dc(at, o, o, r, o, o, i)));
                CHECK(is_round(dipole3dc(at, o, o, r, o, o, i)));
                CHECK(is_round(circle2dc(at, o, r)));
                CHECK(is_round(dipole2dc(at, o, r, o, i)));
                CHECK_FALSE(is_degenerate(sphere3dc(at, o, o, r)));
            }
            CHECK(is_flat(sphere3dc(at, o, o, 2 * R)));
            CHECK(is_flat(circle3dc(at, o, o, 2 * R, o, o, i)));
            CHECK(is_flat(dipole3dc(at, o, o, 2 * R, o, o, i)));
            CHECK(is_flat(circle2dc(at, o, 2 * R)));
            CHECK(is_flat(dipole2dc(at, o, 2 * R, o, i)));
        }
        // an argument of its own: a length, and nothing below 1
        CHECK(is_flat(sphere3dc(o, o, o, value_t(50)), 20.0));
        CHECK(is_round(sphere3dc(o, o, o, value_t(50)), 200.0));
        CHECK(is_degenerate(circle2dc(o, o, value_t(50)), 20.0));
        for (value_t const limit : {value_t(1.0e-9), value_t(0.999), value_t(-1)}) {
            CHECK_THROWS_AS((void)is_flat(sphere3dc(o, o, o, i), limit),
                            std::invalid_argument);
            CHECK_THROWS_AS((void)is_round(circle2dc(o, o, i), limit),
                            std::invalid_argument);
            CHECK_THROWS_AS((void)is_degenerate(round_point3dc(o, o, o, o), limit),
                            std::invalid_argument);
        }
    }

    TEST_CASE("cga2dc / cga3dc: a computed flat object is flat wherever it lies")
    {
        using namespace flat_round;
        value_t const o = 0;
        std::initializer_list<double> const in_double = {1.0, 1.0e3, 1.0e6, 1.0e9};
        std::initializer_list<double> const in_float = {1.0, 1.0e2, 1.0e4};
        for (double const at : value_t_is_double ? in_double : in_float) {
            value_t const L = value_t(at);
            CAPTURE(L);
            // turned about an axis at the distance L, then bent into round objects by a
            // transversion and back again: what is left of that is rounding
            auto const turn = rgpr(get_translation(L, -L / 2, L / 3),
                                   get_rotation(L, o, L / 4, value_t(0.36), value_t(0.48),
                                                value_t(0.8), value_t(1.1)));
            auto const bend =
                get_transversion(value_t(0.2) / L, value_t(0.1) / L, value_t(-0.15) / L);
            auto back = [&](auto const& x) {
                auto const bent = transform(transform(x, turn), bend);
                // bent, with a radius of some L: asked with a limit beyond it
                CHECK(is_round(bent, 1.0e4 * double(L)));
                return transform(bent, rrev(bend));
            };
            auto const plane = back(plane3dc(value_t(0.6), o, value_t(0.8), L / 2));
            auto const line =
                back(line3dc(L, -L, o, value_t(0.48), value_t(0.6), value_t(0.64)));
            auto const point = back(flat_point3dc(L, L / 2, -L));
            check_flat(plane);
            check_flat(line);
            check_flat(point);
            CHECK(round_weight_nrm_sq(line) > o); // rounding, and not an exact zero
            CHECK(value_t(ega::nrm(direction(plane))) == doctest::Approx(1.0));
            CHECK_THROWS_WITH_AS((void)position(plane), doctest::Contains("no centre"),
                                 std::runtime_error);

            // and far from where it was computed
            check_flat(transform(back(plane3dc(o, o, value_t(1), value_t(0.5))),
                                 get_translation(100 * L, o, o)));

            // the point at infinity as computed
            CHECK(is_flat(transform(transform(e5_3dc, bend), rrev(bend))));
        }
    }

    TEST_CASE("cga3dc: where two spheres meet, far from the origin")
    {
        using namespace flat_round;
        // two spheres of radius 5 with centers 6 apart meet in a circle of radius 4, and
        // a plane through both centers cuts it in two points. dipole_points() asked
        // radius_sq(), which refused the dipole from 7.7e3 on (51 in float). The radius
        // of a meet loses digits with the third power of the distance, its position does
        // not: at 6.4e6 the radius is noise and the circle still lies where it is
        value_t const L = per_precision(2.0e4, 60.0), o = 0;
        auto const circle =
            rwdg(sphere3dc(L, o, o, value_t(5)), sphere3dc(L + 6, o, o, value_t(5)));
        auto const pair = rwdg(circle, plane3dc(o, o, value_t(1), o));
        CHECK(is_round(circle));
        CHECK(value_t(radius_sq(circle)) ==
              doctest::Approx(16.0).epsilon(double(meps * L * L * L / 16)).scale(0.0));
        auto const [a, b] = dipole_points(bivec3dc(pair));
        value_t const tol = meps * L * L * L;
        CHECK(std::abs(position(a).x - (L + 3)) <= tol);
        CHECK(std::abs(std::abs(position(a).y) - 4) <= tol);
        CHECK(std::abs(position(a).y + position(b).y) <= tol);

        value_t const remote = per_precision(6.4e6, 1.0e3);
        auto const c2 = rwdg(sphere3dc(remote, o, o, value_t(5)),
                             sphere3dc(remote + 6, o, o, value_t(5)));
        CHECK(is_round(c2));
        CHECK(std::abs(position(c2).x - (remote + 3)) <= 8 * meps * remote);

        // concentric spheres meet in an object without a round weight that is not flat
        for (value_t const d : {o, value_t(10), remote}) {
            CAPTURE(d);
            auto const none = rwdg(sphere3dc(d, d / 2, o, value_t(1)),
                                   sphere3dc(d, d / 2, o, value_t(2)));
            CHECK_FALSE(is_flat(none));
            CHECK(is_degenerate(none));
        }
    }

    TEST_CASE("cga2dc / cga3dc: the radius norm below the products is the products'")
    {
        // is_flat() reads the antidot square from a formula of its own: exact on integers
        auto const B3 = bivec3dc(2, -3, 5, 7, -1, 4, -6, 3, 8, -9);
        auto const t3 = trivec3dc(3, 1, -4, 2, 6, -5, 9, -2, 7, 5);
        auto const Q3 = quadvec3dc(4, -7, 2, 9, -3);
        CHECK(hd::ga::detail::antidot_sq(B3) == radius_nrm_sq(B3));
        CHECK(hd::ga::detail::antidot_sq(t3) == radius_nrm_sq(t3));
        CHECK(hd::ga::detail::antidot_sq(Q3) == radius_nrm_sq(Q3));
        auto const B2 = bivec2dc(2, -3, 5, 7, -1, 4);
        auto const t2 = trivec2dc(3, 1, -4, 2);
        CHECK(hd::ga::detail::antidot_sq(B2) == radius_nrm_sq(B2));
        CHECK(hd::ga::detail::antidot_sq(t2) == radius_nrm_sq(t2));
    }
}
