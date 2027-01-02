// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// The formulas of ga_docu.pdf, section "Motion", in STA that the other headers of this
// suite do not check: the builders on the other kind of plane, the null rotation, the
// passive form of a boost, the logarithm of a boost on the far sheet as a formula, and
// the numbers of the figure
/////////////////////////////////////////////////////////////////////////////////////////

#include <cmath>
#include <utility>

#include "doctest/doctest.h"

#include "ga/ga_sta.hpp"
#include "ga_test_tolerance.hpp" // scaled_tol

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::sta; // use specific operations of STA (Space-Time Algebra)

namespace sta_motion {

// the size of a difference: the root of the summed squares of the coefficients. nrm_sq()
// would not see a null difference
template <typename A, typename B> value_t off(A const& a, B const& b)
{
    return std::sqrt(value_t(hd::ga::detail::coeff_sq(B(a - b))));
}

// a printed number: right to half a unit of its last digit
inline bool shown(value_t x, double printed, double half_unit)
{
    return std::abs(double(x) - printed) <= half_unit;
}

} // namespace sta_motion

TEST_SUITE("STA motion")
{
    TEST_CASE("sta4ds: a builder given the other kind of plane returns no rotor")
    {
        // R rev(R) is cos(theta) for get_rotor() on a time-like plane and cosh(phi) for
        // get_boost() on a space-like one, in the place of 1
        using namespace sta_motion;
        value_t const tol = scaled_tol(1.0e-15) * value_t(4.0);
        for (double const x : {0.3, 1.2, 2.0}) {
            CAPTURE(x);
            auto const size = [](mvec4ds_e const& R) { return mvec4ds_e(R * rev(R)); };
            auto const number = [](double s) {
                return mvec4ds_e(scalar4ds(value_t(s)), bivec4ds{}, pscalar4ds(0.0));
            };
            CHECK(off(size(get_rotor(g12_4ds, value_t(x))), number(1.0)) < tol);
            CHECK(off(size(get_boost(g14_4ds, value_t(x))), number(1.0)) <
                  value_t(4.0) * tol);
            CHECK(off(size(get_rotor(g14_4ds, value_t(x))), number(std::cos(x))) < tol);
            CHECK(off(size(get_boost(g12_4ds, value_t(x))), number(std::cosh(x))) <
                  value_t(4.0) * tol);
        }
    }

    TEST_CASE("sta4ds: a null rotation is one plus its plane and keeps one light line")
    {
        using namespace sta_motion;
        value_t const tol = scaled_tol(1.0e-15) * value_t(4.0);
        bivec4ds const B(g14_4ds + g12_4ds);
        CHECK(is_lightlike(B));
        CHECK(off(mvec4ds_e(B * B), mvec4ds_e{}) == 0.0);
        mvec4ds_e const one(scalar4ds(1.0), bivec4ds{}, pscalar4ds(0.0));
        mvec4ds_e const R = exp(B);
        CHECK(off(R, mvec4ds_e(scalar4ds(1.0), B, pscalar4ds(0.0))) < tol);
        CHECK(off(mvec4ds_e(R * rev(R)), one) < tol);
        // B = g1 ^ (g2 + g4): the light-like g2 + g4 stays, the other light lines move
        CHECK(off(transform(vec4ds(g2_4ds + g4_4ds), R), vec4ds(g2_4ds + g4_4ds)) < tol);
        for (vec4ds const& n : {vec4ds(g4_4ds - g2_4ds), vec4ds(g4_4ds + g1_4ds),
                                vec4ds(g4_4ds - g1_4ds), vec4ds(g4_4ds + g3_4ds)}) {
            vec4ds const moved = transform(n, R);
            CHECK(std::abs(value_t(dot(moved, moved))) < scaled_tol(1.0e-13));
            CHECK_FALSE(is_congruent(moved, n));
        }
    }

    TEST_CASE("sta4ds: the components a moving observer measures")
    {
        // R carries the observer at rest to the moving one, X' = R X rev(R); the event X
        // has in the moving frame the components of rev(R) X R, a boost by -phi
        using namespace sta_motion;
        value_t const tol = scaled_tol(1.0e-14), phi = 0.8;
        mvec4ds_e const R = get_boost(g14_4ds, phi);
        vec4ds const X(2.0, -0.7, 0.4, 3.0);
        vec4ds const seen(gr1(rev(R) * X * R));
        CHECK(off(seen, transform(X, get_boost(g14_4ds, -phi))) < tol);
        // the classical Lorentz transformation, x' = gamma (x - beta t)
        value_t const beta = std::tanh(phi);
        value_t const gamma = value_t(1.0) / std::sqrt(value_t(1.0) - beta * beta);
        CHECK(off(seen, vec4ds(gamma * (X.x - beta * X.w), X.y, X.z,
                               gamma * (X.w - beta * X.x))) < tol);
        // ... which are X's components along the carried axes
        CHECK(std::abs(value_t(dot(X, transform(g4_4ds, R))) - seen.w) < tol);
        CHECK(std::abs(value_t(dot(X, transform(g1_4ds, R))) + seen.x) < tol);
        // the moving observer is at rest for itself
        CHECK(off(vec4ds(gr1(rev(R) * transform(g4_4ds, R) * R)), g4_4ds) < tol);
    }

    TEST_CASE("sta4ds: a boost on the far sheet is a boost and a half turn's rotor")
    {
        // -exp(phi/2 B) = exp(phi/2 B + pi C), C the unit rotation plane dual to B, which
        // commutes with it; exp(pi C) = -1
        using namespace sta_motion;
        value_t const tol = scaled_tol(1.0e-14);
        bivec4ds const B = normalize(bivec4ds{0.6, -0.3, 0.7, 0.0, 0.0, 0.0});
        bivec4ds const C(r_dual(B));
        mvec4ds_e const one(scalar4ds(1.0), bivec4ds{}, pscalar4ds(0.0));
        CHECK(is_timelike(B));
        CHECK(is_spacelike(C));
        CHECK(off(mvec4ds_e(C * C), mvec4ds_e(-one)) < tol);
        CHECK(off(mvec4ds_e(B * C), mvec4ds_e(C * B)) < tol);
        CHECK(off(exp(bivec4ds(value_t(pi) * C)), mvec4ds_e(-one)) < tol);
        for (double const phi : {0.4, 1.5, 3.0}) {
            CAPTURE(phi);
            bivec4ds const half = value_t(0.5 * phi) * B;
            mvec4ds_e const R(-exp(half));
            value_t const size = std::sqrt(value_t(hd::ga::detail::coeff_sq(R)));
            CHECK(off(exp(bivec4ds(half + value_t(pi) * C)), R) < tol * size);
            // log() returns this generator (or the one with -C, as good), log_shortest()
            // the boost alone
            bivec4ds const L = log(R);
            value_t const plus = off(L, bivec4ds(half + value_t(pi) * C));
            value_t const minus = off(L, bivec4ds(half - value_t(pi) * C));
            CHECK(std::min(plus, minus) < value_t(10.0) * tol * size);
            CHECK(off(log_shortest(R), half) < value_t(10.0) * tol * size);
            // sqrt() is the exponential of half the generator on this sheet too
            CHECK(off(sqrt(R), exp(bivec4ds(value_t(0.5) * L))) <
                  value_t(10.0) * tol * size);
        }
    }

    TEST_CASE("sta4ds: the numbers of the figure of a boost and a rotation")
    {
        using namespace sta_motion;
        value_t const tol = scaled_tol(1.0e-15) * value_t(4.0);
        value_t const deg = value_t(180.0 / pi);
        mvec4ds_e const R_boost = get_boost(g14_4ds, value_t(0.5));
        CHECK(shown(R_boost.c0, 1.031, 0.0005));
        CHECK(shown(gr2(R_boost).vx, 0.253, 0.0005));
        vec4ds const t = transform(g4_4ds, R_boost), x = transform(g1_4ds, R_boost);
        CHECK(shown(t.x, 0.521, 0.0005));
        CHECK(shown(t.w, 1.128, 0.0005));
        CHECK(shown(x.x, 1.128, 0.0005));
        CHECK(shown(x.w, 0.521, 0.0005));
        CHECK(off(t, vec4ds(std::sinh(value_t(0.5)), 0.0, 0.0, std::cosh(value_t(0.5)))) <
              tol);
        // both axes tilt toward the light line, in opposite senses, by atan(beta)
        value_t const beta = t.x / t.w;
        CHECK(shown(beta, 0.462, 0.0005));
        CHECK(std::abs(beta - std::tanh(value_t(0.5))) < tol);
        value_t const tilt_t = std::atan2(t.x, t.w) * deg;
        value_t const tilt_x = std::atan2(x.w, x.x) * deg;
        CHECK(shown(tilt_t, 24.8, 0.05));
        CHECK(shown(tilt_x, 24.8, 0.05));
        CHECK(shown(value_t(90.0) - tilt_t - tilt_x, 40.4, 0.05));
        // orthogonal in the metric, and on their hyperbolas
        CHECK(std::abs(value_t(dot(t, x))) < tol);
        CHECK(std::abs(value_t(dot(t, t)) - value_t(1.0)) < tol);
        CHECK(std::abs(value_t(dot(x, x)) + value_t(1.0)) < tol);

        mvec4ds_e const R_rot = get_rotor(g12_4ds, value_t(pi / 6.0));
        CHECK(shown(R_rot.c0, 0.966, 0.0005));
        CHECK(shown(gr2(R_rot).mz, 0.259, 0.0005));
        CHECK(shown(transform(g1_4ds, R_rot).x, 0.866, 0.0005));
        CHECK(shown(transform(g1_4ds, R_rot).y, 0.5, 0.0005));
        CHECK(shown(transform(g2_4ds, R_rot).x, -0.5, 0.0005));
        CHECK(shown(transform(g2_4ds, R_rot).y, 0.866, 0.0005));
        // the sign of EGA's exponent, carried over unchanged, reverses the rotation
        mvec4ds_e const reversed = exp(bivec4ds(value_t(-pi / 12.0) * g12_4ds));
        CHECK(off(reversed, rev(R_rot)) < tol);
    }
}
