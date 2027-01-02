// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// The formulas of ga_docu.pdf, section "Motion", in PGA: each evaluated as it is printed,
// against vector algebra, a derivative, a series or a known number, and the numbers of
// its figures and tables. The formulas that the other headers of the suites check are not
// repeated here (reflections, the common perpendicular of two lines, the order of the
// rate series, the read-off functions).
/////////////////////////////////////////////////////////////////////////////////////////

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

#include "doctest/doctest.h"

#include "ga_pga_linear_maps_test.hpp" // linear_maps::draws, rel, cn

#include "ga/ga_pga.hpp"
#include "ga_test_tolerance.hpp" // scaled_tol, per_precision, value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)

namespace pga_motion {

// the size of a difference: the root of the summed squares of the coefficients
template <typename A, typename B> value_t off(A const& a, B const& b)
{
    return std::sqrt(value_t(hd::ga::detail::coeff_sq(B(a - b))));
}

// a printed number: right to half a unit of its last digit
inline bool shown(value_t x, double printed, double half_unit)
{
    return std::abs(double(x) - printed) <= half_unit;
}
inline bool shown(vec2dp const& P, double x, double y, double z, double half_unit)
{
    return shown(P.x, x, half_unit) && shown(P.y, y, half_unit) &&
           shown(P.z, z, half_unit);
}

inline mvec3dp_e motor3(value_t s, bivec3dp const& B, value_t ps)
{
    return mvec3dp_e(scalar3dp(s), B, pscalar3dp(ps));
}
inline mvec2dp_u motor2(vec2dp const& v, value_t ps)
{
    return mvec2dp_u(v, pscalar2dp(ps));
}

// sum_n x^n / n!, the powers taken with the regressive product, whose neutral element is
// the pseudoscalar
template <typename M> M regressive_exp_series(M const& x, M const& neutral)
{
    M sum = neutral, term = neutral;
    for (int n = 1; n <= 40; ++n) {
        term = (value_t(1.0) / value_t(n)) * M(rgpr(term, x));
        sum = sum + term;
    }
    return sum;
}

// the regressive cosine (first = 0) or sine (first = 1) of a dual number, by its series
inline mvec3dp_e regressive_trig_series(mvec3dp_e const& x, int first)
{
    mvec3dp_e sum{}, power = motor3(0.0, bivec3dp{}, 1.0);
    value_t factorial = 1.0;
    for (int n = 0; n <= 30; ++n) {
        if (n > 0) {
            power = mvec3dp_e(rgpr(power, x));
            factorial *= value_t(n);
        }
        if (n % 2 == first) {
            value_t const sign = ((n / 2) % 2 == 0) ? 1.0 : -1.0;
            sum = sum + (sign / factorial) * power;
        }
    }
    return sum;
}

// the central difference of f at 0
template <typename F> auto rate_of(F const& f, value_t h)
{
    return (value_t(0.5) / h) * (f(h) - f(-h));
}

inline value_t tilt_of(mvec3dp_e const& M)
{
    vec3dp const z = move3dp(e3_3dp, M);
    return std::atan2(std::hypot(z.x, z.y), z.z);
}

} // namespace pga_motion

TEST_SUITE("PGA motion: motors from mirrors and the exponential")
{
    TEST_CASE("pga2dp / pga3dp: the exponential's series with regressive powers")
    {
        // a unitized line and a unitized point square to -I, so the powers alternate, and
        // the series sums to cos(phi) I + sin(phi) B; an ideal one squares to zero, and
        // the series stops after two terms
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-14), phi = 1.3;
        mvec3dp_e const I3 = motor3(0.0, bivec3dp{}, 1.0);
        mvec2dp_u const I2 = motor2(vec2dp{}, 1.0);

        bivec3dp const l =
            unitize(wdg(vec3dp(0.3, -0.2, 0.5, 1.0), vec3dp(0.6, 0.8, 0.3, 0.0)));
        mvec3dp_e const x = motor3(0.0, phi * l, 0.0);
        mvec3dp_e const x2(rgpr(x, x)), x3(rgpr(x2, x)), x4(rgpr(x3, x));
        CHECK(off(mvec3dp_e(rgpr(l, l)), value_t(-1.0) * I3) < tol);
        CHECK(off(x2, -phi * phi * I3) < tol);
        CHECK(off(x3, motor3(0.0, -phi * phi * phi * l, 0.0)) < tol);
        CHECK(off(x4, phi * phi * phi * phi * I3) < tol);
        mvec3dp_e const closed = motor3(0.0, std::sin(phi) * l, std::cos(phi));
        CHECK(off(regressive_exp_series(x, I3), closed) < tol);
        CHECK(off(rexp(bivec3dp(phi * l)), closed) < tol);
        // a screw's exponent, and a translation's
        for (bivec3dp const& B : {bivec3dp{0.4, -0.7, 0.9, 1.1, 0.2, -0.6},
                                  bivec3dp{0.0, 0.0, 0.0, 1.1, 0.2, -0.6}}) {
            CHECK(off(regressive_exp_series(motor3(0.0, B, 0.0), I3), rexp(B)) < tol);
        }
        bivec3dp const B_tra(0.0, 0.0, 0.0, 1.1, 0.2, -0.6);
        CHECK(off(mvec3dp_e(rgpr(B_tra, B_tra)), mvec3dp_e{}) == 0.0);
        CHECK(off(rexp(B_tra), motor3(0.0, B_tra, 1.0)) < tol);

        vec2dp const P(0.7, -1.2, 1.0), ideal(-0.4, 0.9, 0.0);
        CHECK(off(mvec2dp_u(rgpr(P, P)), value_t(-1.0) * I2) < tol);
        CHECK(off(mvec2dp_u(rgpr(ideal, ideal)), mvec2dp_u{}) == 0.0);
        CHECK(off(regressive_exp_series(motor2(phi * P, 0.0), I2), rexp(phi * P)) < tol);
        CHECK(off(rexp(phi * P), motor2(std::sin(phi) * P, std::cos(phi))) < tol);
        CHECK(off(rexp(ideal), motor2(ideal, 1.0)) < tol);
        // FALSIFICATION: the powers of the geometric product are others
        CHECK(off(mvec3dp_e(x * x), x2) > 1.0);
    }

    TEST_CASE("pga3dp: two mirrors in space turn or shift by twice what is between them")
    {
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-14);
        value_t const third = value_t(1.0) / value_t(3.0);
        // the mirrors' common line through C along dir, their normals in the plane u, w
        vec3dp const C(0.4, -1.1, 0.8, 1.0);
        vec3dp const u(third, 2 * third, 2 * third, 0.0);
        vec3dp const w(2 * third, third, -2 * third, 0.0);
        vec3dp const dir(ega::cross(to_vec3d(u), to_vec3d(w)), 0.0);
        bivec3dp const l = wdg(C, dir);
        vec3dp const X(1.5, 0.2, -0.7, 1.0);
        for (double const half : {-1.2, 0.3, 0.8, 1.4}) {
            CAPTURE(half);
            value_t const c = value_t(std::cos(half)), s = value_t(std::sin(half));
            trivec3dp const p1 = plane_from_normal(u, C);
            trivec3dp const p2 = plane_from_normal(vec3dp(c * u + s * w), C);
            mvec3dp_e const M(rgpr(p2, p1));
            CHECK(off(M, motor3(0.0, s * l, c)) < tol);
            CHECK(is_same_motion(M, get_motor(l, value_t(2.0 * half))));
            CHECK(is_same_motion(get_motor_from_planes(p1, p2), M));
            CHECK(off(reflect_on(reflect_on(X, p1), p2), move3dp(X, M)) < tol);
            CHECK(off(mvec3dp_e(rgpr(M, rrev(M))), motor3(0.0, bivec3dp{}, 1.0)) < tol);
        }
        // parallel mirrors, 0.75 apart, the second in front of the first
        trivec3dp const q1 = plane_from_normal(u, C);
        trivec3dp const q2 = plane_from_normal(u, vec3dp(C + value_t(0.75) * u));
        CHECK(off(move3dp(X, mvec3dp_e(rgpr(q2, q1))), vec3dp(X + value_t(1.5) * u)) <
              tol);
        CHECK(off(mvec3dp_e(rgpr(q2, q1)), get_motor(vec3dp(value_t(1.5) * u))) < tol);

        // without its minus sign a line along e2, reflected in the plane x = 1, would
        // come back along -e2
        bivec3dp const along(wdg(vec3dp(3.0, 0.0, 0.0, 1.0), e2_3dp));
        trivec3dp const x1(1.0, 0.0, 0.0, -1.0);
        bivec3dp const image(wdg(vec3dp(-1.0, 0.0, 0.0, 1.0), e2_3dp));
        CHECK(off(bivec3dp(gr2(rgpr(rgpr(x1, along), rrev(x1)))), -image) < tol);
        CHECK(off(reflect_on(along, x1), image) < tol);
    }

    TEST_CASE("pga2dp: the figure of two reflections")
    {
        using namespace pga_motion;
        value_t const deg = value_t(pi / 180.0);
        auto const through_C = [&](double angle_deg) {
            value_t const a = value_t(angle_deg) * deg;
            return bivec2dp(wdg(O_2dp, vec2dp(std::cos(a), std::sin(a), 0.0)));
        };
        bivec2dp const p1 = through_C(10.0), p2 = through_C(40.0);
        mvec2dp_u const M(rgpr(p2, p1));
        CHECK(is_same_motion(M, get_motor(O_2dp, value_t(60.0) * deg)));
        vec2dp const X(1.25, -1.2, 1.0);
        CHECK(shown(reflect_on(X, p1), 0.764, 1.555, 1.0, 0.0006));
        CHECK(shown(move2dp(X, M), 1.664, 0.483, 1.0, 0.0006));
        // parallel mirrors at x = 0.5 and x = 2
        bivec2dp const q1(wdg(vec2dp(0.5, 0.0, 1.0), e2_2dp));
        bivec2dp const q2(wdg(vec2dp(2.0, 0.0, 1.0), e2_2dp));
        vec2dp const Y(-0.6, -0.4, 1.0);
        CHECK(shown(reflect_on(Y, q1), 1.6, -0.4, 1.0, 1.0e-6));
        CHECK(shown(move2dp(Y, mvec2dp_u(rgpr(q2, q1))), 2.4, -0.4, 1.0, 1.0e-6));
    }

    TEST_CASE("pga3dp: a screw is the exponential of a dual number times its line")
    {
        // exp((delta/2 1 + phi/2 I) (v) l), each line of the derivation: the scalar
        // squares to zero, commutes with l and turns it into its negated weight dual; the
        // series of the dual number's cosine and sine; the explicit form
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-14);
        bivec3dp const l =
            unitize(wdg(vec3dp(0.3, -0.2, 0.5, 1.0), vec3dp(0.6, 0.8, 0.3, 0.0)));
        mvec3dp_e const one = motor3(1.0, bivec3dp{}, 0.0);
        mvec3dp_e const line = motor3(0.0, l, 0.0);
        bivec3dp const l_inf = r_weight_dual(l);
        CHECK(off(mvec3dp_e(rgpr(one, one)), mvec3dp_e{}) == 0.0);
        CHECK(off(mvec3dp_e(rgpr(one, line)), motor3(0.0, -l_inf, 0.0)) < tol);
        CHECK(off(mvec3dp_e(rgpr(line, one)), motor3(0.0, -l_inf, 0.0)) < tol);

        for (auto const& [phi, delta] :
             {std::pair{0.9, 0.7}, std::pair{-2.1, 1.6}, std::pair{2.8, -0.5}}) {
            CAPTURE(phi);
            value_t const a = value_t(0.5 * delta), b = value_t(0.5 * phi);
            value_t const c = std::cos(b), s = std::sin(b);
            mvec3dp_e const dual_number = motor3(a, bivec3dp{}, b);
            mvec3dp_e const cos_d = regressive_trig_series(dual_number, 0);
            mvec3dp_e const sin_d = regressive_trig_series(dual_number, 1);
            CHECK(off(cos_d, motor3(-a * s, bivec3dp{}, c)) < tol);
            CHECK(off(sin_d, motor3(a * c, bivec3dp{}, s)) < tol);

            mvec3dp_e const exponent(rgpr(dual_number, line));
            CHECK(off(exponent, motor3(0.0, b * l - a * l_inf, 0.0)) < tol);
            mvec3dp_e const M = get_motor(l, value_t(phi), value_t(delta));
            CHECK(off(rexp(bivec3dp(gr2(exponent))), M) < tol);
            CHECK(off(cos_d + mvec3dp_e(rgpr(sin_d, line)), M) < tol);
            CHECK(off(motor3(-a * s, s * l - a * c * l_inf, c), M) < tol);

            // the turn and the shift, and that they commute
            mvec3dp_e const M_rot = motor3(0.0, s * l, c);
            mvec3dp_e const M_tra = motor3(0.0, -a * l_inf, 1.0);
            CHECK(off(M_rot, get_motor(l, value_t(phi))) < tol);
            CHECK(off(M_tra, get_motor(vec3dp(value_t(delta) * att(l)))) < tol);
            CHECK(off(mvec3dp_e(rgpr(M_rot, M_tra)), M) < tol);
            CHECK(off(mvec3dp_e(rgpr(M_tra, M_rot)), M) < tol);
            // FALSIFICATION: the scalar part with the other sign
            CHECK(off(motor3(a * s, s * l - a * c * l_inf, c), M) > 0.1);
        }
    }

    TEST_CASE("pga3dp: a rotor of EGA and the motor of the same turn are complements")
    {
        // the exponents carry opposite signs, since one holds the plane of rotation and
        // the other the axis: r_cmpl(l_z) = -e12, and exp_reg(phi/2 l_z) is the left
        // complement of exp_geo(-phi/2 e12), here with the geometric product of pga3dp
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-15) * value_t(4.0);
        CHECK(r_cmpl(z_axis_3dp) == -e12_3dp);
        for (double const phi : {-2.2, 0.4, 1.7}) {
            CAPTURE(phi);
            value_t const b = value_t(0.5 * phi);
            mvec3dp_e geo = motor3(1.0, bivec3dp{}, 0.0), term = geo;
            for (int n = 1; n <= 30; ++n) {
                term = (value_t(1.0) / value_t(n)) *
                       mvec3dp_e(term * motor3(0.0, -b * e12_3dp, 0.0));
                geo = geo + term;
            }
            CHECK(off(mvec3dp_e(l_cmpl(geo)), rexp(bivec3dp(b * z_axis_3dp))) < tol);
            // both turn e1 toward e2
            auto const R = ega::get_rotor(ega::e12_3d, value_t(phi));
            vec3d const x = ega::rotate(ega::e1_3d, R);
            CHECK(off(move3dp(e1_3dp, get_motor(z_axis_3dp, value_t(phi))),
                      vec3dp(x, 0.0)) < tol);
        }
    }

    TEST_CASE("pga2dp / pga3dp: the weight dual of a motor keeps its rotation alone")
    {
        // In CGA the antidual of a motor is a versor of the geometric product that moves
        // the same objects. In the degenerate metric of PGA the weight dual stands in its
        // place, and two motors that differ by a translation have the same one.
        mvec3dp_e const R3 = rexp(bivec3dp(0.3, -0.2, 0.4, 0.0, 0.0, 0.0));
        mvec3dp_e const T3 = rexp(bivec3dp(0.0, 0.0, 0.0, 0.7, 0.1, -0.5));
        mvec3dp const rot3 = r_weight_dual(mvec3dp(R3));
        CHECK(is_close(mvec3dp(r_weight_dual(mvec3dp(rgpr(T3, R3)))), rot3));
        // FALSIFICATION: the complement keeps the translation
        CHECK(!is_close(mvec3dp(r_cmpl(mvec3dp(rgpr(T3, R3)))),
                        mvec3dp(r_cmpl(mvec3dp(R3)))));

        mvec2dp_u const R2 = rexp(vec2dp(0.0, 0.0, 0.4));
        mvec2dp_u const T2 = rexp(vec2dp(0.6, -0.3, 0.0));
        mvec2dp const rot2 = weight_dual(mvec2dp(R2));
        CHECK(is_close(mvec2dp(weight_dual(mvec2dp(rgpr(T2, R2)))), rot2));
        CHECK(
            !is_close(mvec2dp(cmpl(mvec2dp(rgpr(T2, R2)))), mvec2dp(cmpl(mvec2dp(R2)))));
    }

    TEST_CASE("pga3dp: the figures of the screw and of two half turns")
    {
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-15) * value_t(4.0);
        value_t const quarter = value_t(0.5 * pi), root = std::sqrt(value_t(0.5));
        bivec3dp const l(e43_3dp - e31_3dp);
        CHECK(l == join(vec3dp(1.0, 0.0, 0.0, 1.0), vec3dp(1.0, 0.0, 1.0, 1.0)));
        CHECK(r_weight_dual(l) == -e12_3dp);
        mvec3dp_e const M = get_motor(l, quarter, value_t(1.0));
        CHECK(shown(M.c0, -0.354, 0.0005));
        CHECK(shown(M.c7, 0.707, 0.0005));
        CHECK(off(bivec3dp(gr2(M)), root * l + value_t(0.5) * root * e12_3dp) < tol);
        CHECK(shown(value_t(0.5) * root, 0.354, 0.0005));
        vec3dp const X_0(2.0, 0.0, 0.0, 1.0), X(1.0, 1.0, 1.0, 1.0);
        vec3dp const P_0(1.0, 0.0, 0.0, 1.0), P(1.0, 0.0, 1.0, 1.0);
        CHECK(off(move3dp(X_0, M), X) < tol);
        CHECK(off(move3dp(P_0, M), P) < tol);
        bivec3dp const exponent(value_t(0.5) * quarter * l + value_t(0.5) * e12_3dp);
        CHECK(off(rexp(exponent), M) < tol);
        mvec3dp_e const M_rot = rexp(bivec3dp(value_t(0.5) * quarter * l));
        mvec3dp_e const M_tra = rexp(bivec3dp(value_t(0.5) * e12_3dp));
        CHECK(off(M_rot, motor3(0.0, root * l, root)) < tol);
        CHECK(off(M_tra, motor3(0.0, value_t(0.5) * e12_3dp, 1.0)) < tol);
        vec3dp const between(1.0, 1.0, 0.0, 1.0);
        CHECK(off(move3dp(X_0, M_rot), between) < tol);
        CHECK(off(move3dp(between, M_tra), X) < tol);
        CHECK(off(move3dp(P_0, M_tra), P) < tol);
        // the shift turns the plane z = 0 into z = 1
        CHECK(off(move3dp(trivec3dp(0.0, 0.0, 1.0, 0.0), M_tra),
                  trivec3dp(0.0, 0.0, 1.0, -1.0)) < tol);

        // two half turns, about the x axis and about a line at 45 deg, 0.5 above it
        bivec3dp const l1 = e41_3dp;
        bivec3dp const l2 = wdg(vec3dp(1.0, 0.0, 0.5, 1.0), vec3dp(root, root, 0.0, 0.0));
        CHECK(off(mvec3dp_e(rgpr(l2, rrev(l1))), M) < tol);
        CHECK(off(move3dp(l1, motor3(0.0, l2, 0.0)),
                  bivec3dp(e42_3dp - e23_3dp + e12_3dp)) < tol);
        CHECK(off(rcmt(l1, l2), root * l + value_t(0.5) * root * e12_3dp) < tol);
        CHECK(off(rrev(l1), -l1) == 0.0);
        // halfway the point lies on the second line
        vec3dp const halfway =
            move3dp(X_0, get_motor(l, value_t(0.5) * quarter, value_t(0.5)));
        CHECK(off(trivec3dp(wdg(halfway, l2)), trivec3dp{}) < tol);
    }
}

TEST_SUITE("PGA motion: rates, velocities and generators")
{
    TEST_CASE("pga2dp / pga3dp: the rate of a motor, and the velocity of what it carries")
    {
        // M(t) moves about a changing screw axis, so no step may rest on B and its rate
        // commuting. The derivatives are central differences with h = 1e-5, whose own
        // error is below 1e-9 here.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: central differences at h = 1e-5 are "
                    "below its resolution");
            return;
        }
        using namespace pga_motion;
        value_t const h = 1.0e-5, tol = 1.0e-8;
        {
            mvec3dp_e const M_0 = rexp(bivec3dp{0.2, -0.4, 0.3, 0.5, 0.1, -0.7});
            auto const M_at = [&](value_t t) {
                bivec3dp const B = bivec3dp{0.5, -0.3, 0.8, 0.2, 1.1, -0.4} +
                                   t * bivec3dp{0.4, 1.1, -0.6, -0.8, 0.3, 0.9} +
                                   t * t * bivec3dp{-0.7, 0.2, 0.5, 0.6, -0.1, 0.4};
                return mvec3dp_e(rgpr(rexp(bivec3dp(value_t(0.5) * B)), M_0));
            };
            mvec3dp_e const M = M_at(0.0), M_dot = rate_of(M_at, h);
            mvec3dp_e const rrev_dot =
                rate_of([&](value_t t) { return mvec3dp_e(rrev(M_at(t))); }, h);
            mvec3dp_e const I = motor3(0.0, bivec3dp{}, 1.0);
            CHECK(off(mvec3dp_e(rgpr(M, rrev(M))), I) < 1.0e-14);
            CHECK(off(mvec3dp_e(rgpr(rrev(M), M)), I) < 1.0e-14);
            CHECK(off(mvec3dp_e(rgpr(M_dot, rrev(M)) + rgpr(M, rrev_dot)), mvec3dp_e{}) <
                  tol);
            CHECK(off(rrev_dot, -mvec3dp_e(rgpr(rgpr(rrev(M), M_dot), rrev(M)))) < tol);
            // M_dot (v) rrev(M) is a bivector, the negative of its regressive reverse
            mvec3dp_e const W(rgpr(M_dot, rrev(M)));
            CHECK(off(W, motor3(0.0, gr2(W), 0.0)) < tol);
            CHECK(off(W, -mvec3dp_e(rrev(W))) < tol);

            bivec3dp const Omega_w = value_t(2.0) * bivec3dp(gr2(W));
            bivec3dp const Omega_b =
                value_t(2.0) * bivec3dp(gr2(mvec3dp_e(rgpr(rrev(M), M_dot))));
            CHECK(off(M_dot, value_t(0.5) * mvec3dp_e(rgpr(Omega_w, M))) < tol);
            CHECK(off(M_dot, value_t(0.5) * mvec3dp_e(rgpr(M, Omega_b))) < tol);
            CHECK(off(Omega_w, move3dp(Omega_b, M)) < tol);
            CHECK(off(Omega_b, move3dp(Omega_w, mvec3dp_e(rrev(M)))) < tol);
            CHECK(off(Omega_w, Omega_b) > 0.1);

            // X_dot = rcmt(Omega_w, X_w) for a point, a line and a plane of the body
            vec3dp const P_b(1.0, -0.42, 0.6, 1.0);
            bivec3dp const L_b = join(P_b, vec3dp(0.3, 1.2, -0.5, 1.0));
            trivec3dp const T_b = join(L_b, vec3dp(-0.6, 0.1, 0.9, 1.0));
            auto const check_moved = [&](auto const& X_b) {
                auto const X_dot =
                    rate_of([&](value_t t) { return move3dp(X_b, M_at(t)); }, h);
                auto const X_w = move3dp(X_b, M);
                CHECK(off(X_dot, rcmt(Omega_w, X_w)) < tol);
                CHECK(off(X_dot, -rcmt(X_w, Omega_w)) < tol);
                CHECK(off(X_dot, rcmt(X_w, Omega_w)) > 0.5); // FALSIFICATION: the order
            };
            check_moved(P_b);
            check_moved(L_b);
            check_moved(T_b);

            // a point that moves in the body adds its own velocity, carried by M
            vec3dp const v_b(0.6, 0.2, -0.3, 0.0);
            vec3dp const moved_dot = rate_of(
                [&](value_t t) { return move3dp(vec3dp(P_b + t * v_b), M_at(t)); }, h);
            CHECK(off(moved_dot, rcmt(Omega_w, move3dp(P_b, M)) + move3dp(v_b, M)) < tol);
            // the bulk of the velocity is that of the body point at the origin
            CHECK(off(rcmt(Omega_w, O_3dp),
                      vec3dp(Omega_w.mx, Omega_w.my, Omega_w.mz, 0.0)) < 1.0e-14);
        }
        {
            mvec2dp_u const M_0 = rexp(vec2dp{0.5, 0.1, -0.7});
            auto const M_at = [&](value_t t) {
                vec2dp const B = vec2dp{0.5, -0.3, 0.8} + t * vec2dp{0.4, 1.1, -0.6} +
                                 t * t * vec2dp{-0.7, 0.2, 0.5};
                return mvec2dp_u(rgpr(rexp(vec2dp(value_t(0.5) * B)), M_0));
            };
            mvec2dp_u const M = M_at(0.0), M_dot = rate_of(M_at, h);
            mvec2dp_u const rrev_dot =
                rate_of([&](value_t t) { return mvec2dp_u(rrev(M_at(t))); }, h);
            CHECK(off(rrev_dot, -mvec2dp_u(rgpr(rgpr(rrev(M), M_dot), rrev(M)))) < tol);
            // M_dot (v) rrev(M) is a vector
            mvec2dp_u const W(rgpr(M_dot, rrev(M)));
            CHECK(off(W, motor2(gr1(W), 0.0)) < tol);
            vec2dp const Omega_w = value_t(2.0) * vec2dp(gr1(W));
            vec2dp const Omega_b =
                value_t(2.0) * vec2dp(gr1(mvec2dp_u(rgpr(rrev(M), M_dot))));
            CHECK(off(M_dot, value_t(0.5) * mvec2dp_u(rgpr(Omega_w, M))) < tol);
            CHECK(off(M_dot, value_t(0.5) * mvec2dp_u(rgpr(M, Omega_b))) < tol);
            CHECK(off(Omega_w, move2dp(Omega_b, M)) < tol);
            CHECK(off(Omega_b, move2dp(Omega_w, mvec2dp_u(rrev(M)))) < tol);

            vec2dp const P_b(1.0, -0.42, 1.0), v_b(0.6, 0.2, 0.0);
            bivec2dp const L_b = join(P_b, vec2dp(0.3, 1.2, 1.0));
            vec2dp const P_dot =
                rate_of([&](value_t t) { return move2dp(P_b, M_at(t)); }, h);
            bivec2dp const L_dot =
                rate_of([&](value_t t) { return move2dp(L_b, M_at(t)); }, h);
            CHECK(off(P_dot, rcmt(Omega_w, move2dp(P_b, M))) < tol);
            CHECK(off(L_dot, rcmt(Omega_w, move2dp(L_b, M))) < tol);
            CHECK(off(P_dot, rcmt(move2dp(P_b, M), Omega_w)) > 0.5);
            vec2dp const moved_dot = rate_of(
                [&](value_t t) { return move2dp(vec2dp(P_b + t * v_b), M_at(t)); }, h);
            CHECK(off(moved_dot, rcmt(Omega_w, move2dp(P_b, M)) + move2dp(v_b, M)) < tol);
        }
    }

    TEST_CASE("pga2dp: the numbers of the figures on the body frame, a moving point and "
              "the generators of a planar motion")
    {
        using namespace pga_motion;
        value_t const deg = value_t(pi / 180.0);
        auto const pose = [&](double x, double y, double turn_deg) {
            return motor_from_pose2dp(
                pose2dp{vec2dp(value_t(x), value_t(y), 1.0), value_t(turn_deg) * deg});
        };
        vec2dp const X_b(1.0, -0.42, 1.0);
        CHECK(shown(move2dp(X_b, pose(2.6, 0.9, 20.0)), 3.68, 0.85, 1.0, 0.005));
        CHECK(shown(move2dp(X_b, pose(5.0, 2.8, 70.0)), 5.74, 3.60, 1.0, 0.005));

        // the body turning about O at omega = 1, drawn at 30 deg
        mvec2dp_u const M = pose(0.0, 0.0, 30.0);
        vec2dp const Omega_w = e3_2dp;
        vec2dp const X_a = move2dp(X_b, M);
        CHECK(shown(X_a, 1.076, 0.136, 1.0, 0.0005));
        CHECK(shown(rcmt(Omega_w, X_a), -0.136, 1.076, 0.0, 0.0005));
        vec2dp const X_s = move2dp(vec2dp(1.2, 0.0, 1.0), M);
        vec2dp const slide = move2dp(vec2dp(0.6, 0.0, 0.0), M);
        CHECK(shown(X_s, 1.039, 0.6, 1.0, 0.0005));
        CHECK(shown(rcmt(Omega_w, X_s), -0.6, 1.039, 0.0, 0.0005));
        CHECK(shown(slide, 0.52, 0.3, 0.0, 0.0005));
        CHECK(shown(vec2dp(rcmt(Omega_w, X_s) + slide), -0.08, 1.339, 0.0, 0.0005));

        // a turn about Q, a translation at v, and their sum, a turn about Q'
        value_t const tol = scaled_tol(1.0e-15), omega = 0.5;
        vec2dp const Q(1.0, 0.6, 1.0), v(0.45, 0.15, 0.0);
        vec2dp const Omega_rot = omega * Q;
        vec2dp const Omega_tra = att(bulk_dual(v));
        CHECK(off(Omega_rot, vec2dp(0.5, 0.3, 0.5)) < tol);
        CHECK(off(Omega_tra, vec2dp(-0.15, 0.45, 0.0)) < tol);
        CHECK(off(Omega_tra, vec2dp(rwdg(bulk_dual(v), H_2dp))) < tol);
        vec2dp const Omega = Omega_rot + Omega_tra;
        vec2dp const Q_shifted(0.7, 1.5, 1.0);
        CHECK(off(Omega, vec2dp(0.35, 0.75, 0.5)) < tol);
        CHECK(off(Omega, omega * Q_shifted) < tol);
        CHECK(off(Q_shifted, vec2dp(Q + (value_t(1.0) / omega) * Omega_tra)) < tol);
        // the origin's velocity, encoded in the bulk as (-v_Oy, v_Ox)
        vec2dp const v_O = rcmt(Omega_rot, O_2dp);
        CHECK(off(v_O, vec2dp(0.3, -0.5, 0.0)) < tol);
        CHECK(off(Omega_rot, vec2dp(-v_O.y, v_O.x, omega)) < tol);
        for (vec2dp const& X : {vec2dp(2.2, 0.2, 1.0), vec2dp(2.4, 1.6, 1.0),
                                vec2dp(0.1, 0.2, 1.0), vec2dp(1.6, 2.4, 1.0)}) {
            // perpendicular to the arm from Q, at the speed omega |QX|
            vec2dp const arm = X - Q;
            CHECK(off(rcmt(Omega_rot, X), omega * vec2dp(-arm.y, arm.x, 0.0)) <
                  value_t(4.0) * tol);
            CHECK(off(rcmt(Omega_tra, X), v) < tol);
            vec2dp const arm_shifted = X - Q_shifted;
            CHECK(off(rcmt(Omega, X), omega * vec2dp(-arm_shifted.y, arm_shifted.x,
                                                     0.0)) < value_t(4.0) * tol);
        }
        vec2dp const X(2.2, 0.2, 1.0);
        CHECK(off(rcmt(Omega_rot, X), vec2dp(0.2, 0.6, 0.0)) < tol);
        CHECK(off(rcmt(Omega, X), vec2dp(0.65, 0.75, 0.0)) < tol);
    }

    TEST_CASE("pga3dp: a velocity from an axis, an angular velocity and a translation")
    {
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-14);
        vec3dp const Q(0.7, -1.1, 0.4, 1.0), q(0.7, -1.1, 0.4, 0.0);
        vec3dp const omega(0.6, 1.2, -0.4, 0.0);
        value_t const speed = value_t(bulk_nrm(omega));
        CHECK(speed == doctest::Approx(1.4));
        vec3dp const a = (value_t(1.0) / speed) * omega; // the axis' direction
        bivec3dp const Omega_rot = wdg(Q, omega);

        // the point first, the components, and the part through the origin
        CHECK(off(Omega_rot,
                  speed * bivec3dp{a.x, a.y, a.z, q.y * a.z - q.z * a.y,
                                   q.z * a.x - q.x * a.z, q.x * a.y - q.y * a.x}) < tol);
        CHECK(off(Omega_rot, wdg(e4_3dp, omega) + wdg(q, omega)) < tol);
        CHECK(off(bivec3dp(wdg(omega, Q)), -Omega_rot) < tol);
        vec3dp const X(1.3, 0.2, -0.9, 1.0);
        vec3d const arm = to_vec3d(X) - to_vec3d(Q);
        CHECK(off(rcmt(Omega_rot, X), vec3dp(ega::cross(to_vec3d(omega), arm), 0.0)) <
              tol);
        CHECK(off(rcmt(Omega_rot, vec3dp(Q + value_t(2.0) * a)), vec3dp{}) < tol);

        // from the plane of rotation: its left weight dual is the normal
        trivec3dp const pl = r_bulk_dual(omega) + trivec3dp(0.0, 0.0, 0.0, 2.3);
        CHECK(off(bivec3dp(wdg(Q, l_weight_dual(pl))), Omega_rot) < tol);
        CHECK(off(bivec3dp(wdg(Q, r_weight_dual(pl))), -Omega_rot) < tol);
        CHECK(off(vec3dp(to_vec3d(pl), 0.0), omega) < tol);

        // a translation at v
        vec3dp const v(0.5, -0.8, 1.1, 0.0);
        bivec3dp const Omega_tra = att(r_bulk_dual(v));
        CHECK(off(Omega_tra, bivec3dp{0.0, 0.0, 0.0, v.x, v.y, v.z}) < tol);
        CHECK(off(Omega_tra, bivec3dp(rwdg(r_bulk_dual(v), r_cmpl(e4_3dp)))) < tol);
        CHECK(r_cmpl(e4_3dp) == H_3dp);
        bivec3dp const Omega = Omega_rot + Omega_tra;
        CHECK(off(rcmt(Omega, X), rcmt(Omega_rot, X) + v) < tol);
        // the split at the origin is another one: the bulk also holds q ^ omega
        CHECK(off(Omega, weight(Omega) + bulk(Omega)) == 0.0);
        CHECK(off(weight(Omega), wdg(O_3dp, omega)) < tol);
        CHECK(off(bulk(Omega), Omega_tra + wdg(q, omega)) < tol);
        CHECK(off(bulk(Omega), Omega_tra) > 0.1);

        // a screw: the advance along the axis is v_par, the pitch times the speed
        value_t const v_par = 0.35, t = 1.7;
        bivec3dp const Omega_adv = (v_par / speed) * att(r_bulk_dual(omega));
        CHECK(off(Omega_adv, v_par * bivec3dp{0.0, 0.0, 0.0, a.x, a.y, a.z}) < tol);
        bivec3dp const Omega_screw = Omega_rot + Omega_adv;
        CHECK(off(rexp(bivec3dp(value_t(0.5) * t * Omega_screw)),
                  get_motor(wdg(Q, a), speed * t, v_par * t)) < tol);
        CHECK(screw_axis(Omega_screw).pitch() == doctest::Approx(v_par / speed));

        // a turn and any translation: the part along the axis is the advance, the part
        // across it shifts the axis, to where the turn cancels it
        value_t const along = value_t(ega::dot(to_vec3d(v), to_vec3d(a)));
        vec3d const across = to_vec3d(v) - along * to_vec3d(a);
        vec3d const shift = (value_t(1.0) / speed) * ega::cross(to_vec3d(a), across);
        auto const sa = screw_axis(Omega);
        CHECK(std::abs(sa.angle - speed) < tol);
        CHECK(std::abs(sa.dist - along) < tol);
        CHECK(off(sa.axis, wdg(vec3dp(Q + vec3dp(shift, 0.0)), a)) < tol);
        CHECK(ega::nrm(shift) > 0.1);
    }

    TEST_CASE("pga2dp / pga3dp: a scaled motor scales what it moves by the square")
    {
        using namespace pga_motion;
        value_t const s = 1.5, tol = scaled_tol(1.0e-14);
        mvec3dp_e const M = rexp(bivec3dp{0.4, -0.7, 0.9, 1.1, 0.2, -0.6});
        mvec2dp_u const N = rexp(vec2dp{0.4, -0.7, 0.9});
        vec3dp const P(1.0, 2.0, -0.5, 1.0);
        bivec3dp const L = join(P, vec3dp(0.3, 1.2, -0.5, 1.0));
        trivec3dp const T = join(L, vec3dp(-0.6, 0.1, 0.9, 1.0));
        CHECK(off(move3dp(P, mvec3dp_e(s * M)), s * s * move3dp(P, M)) < tol);
        CHECK(off(move3dp(L, mvec3dp_e(s * M)), s * s * move3dp(L, M)) < tol);
        CHECK(off(move3dp(T, mvec3dp_e(s * M)), s * s * move3dp(T, M)) < tol);
        vec2dp const p(1.0, 2.0, 1.0);
        CHECK(off(move2dp(p, mvec2dp_u(s * N)), s * s * move2dp(p, N)) < tol);
    }

    TEST_CASE("pga2dp: generators grow independently, displacements do not")
    {
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-14);
        auto const step = [](mvec2dp_u const& M, vec2dp const& Omega_b, value_t dt) {
            return mvec2dp_u(rgpr(M, rexp(vec2dp(value_t(0.5) * dt * Omega_b))));
        };
        mvec2dp_u const I = motor2(vec2dp{}, 1.0);
        value_t const psi = 0.8;
        mvec2dp_u const M_0 = motor_from_pose2dp(pose2dp{vec2dp(2.0, -1.0, 1.0), psi});

        // the three generators, from a body turned by psi: along its own axes, and in
        // place
        vec2dp const start = move2dp(O_2dp, M_0);
        CHECK(off(move2dp(O_2dp, step(M_0, vec2dp(0.0, 1.0, 0.0), 0.7)) - start,
                  value_t(0.7) * vec2dp(std::cos(psi), std::sin(psi), 0.0)) < tol);
        CHECK(off(move2dp(O_2dp, step(M_0, vec2dp(-1.0, 0.0, 0.0), 0.7)) - start,
                  value_t(0.7) * vec2dp(-std::sin(psi), std::cos(psi), 0.0)) < tol);
        CHECK(off(move2dp(O_2dp, step(M_0, vec2dp(0.0, 0.0, 1.0), 0.7)), start) < tol);

        // a constant velocity: one step or many, and the generator Omega t
        vec2dp const Omega_b(-0.3, 0.8, 0.6);
        mvec2dp_u M = M_0;
        for (int i = 0; i < 10; ++i)
            M = step(M, Omega_b, value_t(0.13));
        CHECK(off(M, step(M_0, Omega_b, value_t(1.3))) < tol);

        // a turn about (1, 0), then about (0, 1): the summed generator is not the motion
        vec2dp const A(1.0, 0.0, 1.0), B(0.0, 1.0, 1.0);
        vec2dp const sum = A + B;
        CHECK(sum == vec2dp(1.0, 1.0, 2.0));
        CHECK(shown(move2dp(O_2dp, rexp(vec2dp(value_t(0.5) * sum))), 1.16, 0.25, 1.0,
                    0.005));
        CHECK(
            shown(move2dp(O_2dp, step(step(I, A, 1.0), B, 1.0)), 0.53, 0.11, 1.0, 0.005));
        // the point decoded from a generator is the fixed point of its displacement
        vec2dp const B_b(0.9, -0.4, 1.6);
        vec2dp const pivot(B_b.x / B_b.z, B_b.y / B_b.z, 1.0);
        CHECK(off(move2dp(pivot, rexp(vec2dp(value_t(0.5) * B_b))), pivot) < tol);
        CHECK(off(rcmt(B_b, pivot), vec2dp{}) < tol);

        // a body placed at (1, 0) and turned in place, against the summed generator
        vec2dp const B_0(0.0, 1.0, 0.0), turn(0.0, 0.0, 1.0);
        auto const summed = [&](value_t t) {
            return rexp(vec2dp(value_t(0.5) * (B_0 + t * turn)));
        };
        for (double const td : {0.5, 1.0, 2.5}) {
            value_t const t = value_t(td);
            mvec2dp_u const motion = step(rexp(vec2dp(value_t(0.5) * B_0)), turn, t);
            CHECK(off(move2dp(O_2dp, motion), vec2dp(1.0, 0.0, 1.0)) < tol);
            CHECK(off(move2dp(O_2dp, summed(t)),
                      vec2dp(std::sin(t) / t, (value_t(1.0) - std::cos(t)) / t, 1.0)) <
                  tol);
            CHECK(off(screw_axis(summed(t)).centre, vec2dp(0.0, value_t(1.0) / t, 1.0)) <
                  tol);
        }
        CHECK(shown(move2dp(O_2dp, summed(1.0)), 0.84, 0.46, 1.0, 0.005));
        if constexpr (value_t_is_double) {
            mvec2dp_u const rate =
                rate_of([&](value_t d) { return summed(value_t(1.0) + d); }, 1.0e-5);
            vec2dp const Omega_sum =
                value_t(2.0) * vec2dp(gr1(mvec2dp_u(rgpr(rrev(summed(1.0)), rate))));
            CHECK(shown(Omega_sum, -0.46, 0.16, 1.0, 0.005));
        }
    }

    TEST_CASE("pga2dp / pga3dp: adding generators is composing motors only if they "
              "commute")
    {
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-14);
        auto const motor = [](auto const& B) { return rexp(value_t(0.5) * B); };
        auto const both = [&](auto const& A, auto const& B, bool commute) {
            using generator = std::decay_t<decltype(A)>;
            auto const M_A = motor(A), M_B = motor(B);
            using motor_t = std::decay_t<decltype(M_A)>;
            CHECK((off(generator(rcmt(A, B)), generator{}) < tol) == commute);
            CHECK((off(motor_t(rgpr(M_A, M_B)), motor_t(rgpr(M_B, M_A))) < tol) ==
                  commute);
            CHECK((off(motor(generator(A + B)), motor_t(rgpr(M_A, M_B))) < tol) ==
                  commute);
        };
        bivec3dp const l = wdg(vec3dp(0.4, -0.2, 0.0, 1.0), e3_3dp);
        bivec3dp const beside = wdg(vec3dp(1.4, 0.3, 0.0, 1.0), e3_3dp);
        auto const shift3 = [](double x, double y, double z) {
            return bivec3dp{0.0, 0.0, 0.0, value_t(x), value_t(y), value_t(z)};
        };
        both(bivec3dp(value_t(0.9) * l), shift3(0.0, 0.0, 0.7), true); // along the axis
        both(bivec3dp(value_t(0.9) * l), shift3(0.7, 0.0, 0.0), false);
        both(bivec3dp(value_t(0.9) * l), bivec3dp(value_t(1.2) * beside), false);
        both(shift3(0.4, -1.1, 0.3), shift3(-0.2, 0.5, 0.7), true);
        both(vec2dp(0.4, -0.2, 1.0), vec2dp(0.3, 0.7, 0.0), false); // never in the plane
        both(vec2dp(0.3, 0.7, 0.0), vec2dp(-0.9, 0.2, 0.0), true);
    }

    TEST_CASE("pga2dp / pga3dp: the figure of a translation and a turn, three ways")
    {
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-14), quarter = value_t(0.5 * pi);
        value_t const over_pi = value_t(1.0 / pi);
        vec2dp const B_tra = att(bulk_dual(vec2dp(2.0, 1.0, 0.0)));
        vec2dp const B_rot = quarter * O_2dp;
        mvec2dp_u const M_tra = rexp(vec2dp(value_t(0.5) * B_tra));
        mvec2dp_u const M_rot = rexp(vec2dp(value_t(0.5) * B_rot));
        mvec2dp_u const turn_last(rgpr(M_rot, M_tra)), turn_first(rgpr(M_tra, M_rot));
        mvec2dp_u const added = rexp(vec2dp(value_t(0.5) * (B_rot + B_tra)));
        CHECK(off(move2dp(O_2dp, turn_last), vec2dp(-1.0, 2.0, 1.0)) < tol);
        CHECK(off(move2dp(O_2dp, turn_first), vec2dp(2.0, 1.0, 1.0)) < tol);
        CHECK(off(move2dp(O_2dp, added), vec2dp(2 * over_pi, 6 * over_pi, 1.0)) < tol);
        CHECK(off(screw_axis(added).centre, vec2dp(-2 * over_pi, 4 * over_pi, 1.0)) <
              tol);
        for (mvec2dp_u const& M : {turn_last, turn_first, added})
            CHECK(off(move2dp(e1_2dp, M), e2_2dp) < tol); // one orientation
        // a frame's motor: the rotation about the parent's origin acts first
        CHECK(off(motor_from_pose2dp(pose2dp{vec2dp(2.0, 1.0, 1.0), quarter}),
                  turn_first) < tol);
        vec3dp const rot(0.4, -0.9, 0.6, 0.0);
        vec3dp const origin(1.0, 2.0, -0.5, 1.0);
        CHECK(off(motor_from_pose3dp(pose3dp{origin, rot}),
                  mvec3dp_e(rgpr(get_motor(vec3dp(1.0, 2.0, -0.5, 0.0)),
                                 get_motor(wdg(O_3dp, rot), value_t(bulk_nrm(rot)))))) <
              tol);
    }
}

TEST_SUITE("PGA motion: what is read off a motor")
{
    TEST_CASE("pga3dp: the angle rlog reads, and the generator it returns")
    {
        using namespace pga_motion;
        value_t const deg = value_t(pi / 180.0), tol = scaled_tol(1.0e-12);
        auto const Y = [&](double psi) {
            return get_motor(z_axis_3dp, value_t(psi) * deg);
        };
        CHECK(std::abs(2 * rlog(Y(270.0)).vz - value_t(270.0) * deg) < tol);
        // in float a turn of 361 deg lies in the band that is read the short way round
        if constexpr (value_t_is_double)
            CHECK(std::abs(2 * rlog(Y(361.0)).vz + value_t(359.0) * deg) < tol);
        CHECK(std::abs(2 * rlog(Y(90.0)).vz - value_t(90.0) * deg) < tol);
        CHECK(std::abs(2 * rlog(mvec3dp_e(-Y(90.0))).vz + value_t(270.0) * deg) < tol);
        CHECK(off(mvec3dp_e(-Y(90.0)), Y(450.0)) < tol);

        // of a rotation the logarithm is phi / sin(phi) times the bivector part
        bivec3dp const l =
            unitize(wdg(vec3dp(0.3, -0.2, 0.5, 1.0), vec3dp(0.6, 0.8, 0.3, 0.0)));
        for (double const half : {0.2, 1.1, 2.4}) {
            mvec3dp_e const M = get_motor(l, value_t(2.0 * half));
            CHECK(off(rlog(M), value_t(half / std::sin(half)) * bivec3dp(gr2(M))) < tol);
            CHECK(off(rlog(M), value_t(half) * l) < tol);
        }
        // the continued logarithm adds j pi times the motor's unit axis line
        for (int const turns : {1, 3, -2}) {
            CAPTURE(turns);
            value_t const angle = value_t(1.0 + 2.0 * pi * turns);
            mvec3dp_e const M = get_motor(l, angle);
            bivec3dp const L = rlog_continued(M, bivec3dp(value_t(0.5) * angle * l));
            CHECK(off(L, value_t(0.5) * angle * l) < value_t(10.0) * tol);
            bivec3dp const added = L - rlog(M);
            value_t const j =
                value_t(ega::dot(to_vec3d(added), to_vec3d(l))) / value_t(pi);
            CHECK(std::abs(j - std::round(j)) < value_t(10.0) * tol);
            CHECK(off(added, value_t(pi) * std::round(j) * l) < value_t(10.0) * tol);
        }
        // at a whole number of turns the motor has no axis of its own: a translation
        // across the axis of the previous reading is then missing from the generator
        mvec3dp_e const T = get_motor(vec3dp(0.4, 0.0, 0.0, 0.0));
        mvec3dp_e const whole(rgpr(T, get_motor(z_axis_3dp, value_t(2.0 * pi))));
        bivec3dp const L = rlog_continued(whole, bivec3dp(value_t(pi) * z_axis_3dp));
        if constexpr (value_t_is_double) CHECK_FALSE(is_same_motion(rexp(L), whole));
    }

    TEST_CASE("pga2dp / pga3dp: the relative motor in the body and in the world frame")
    {
        using namespace pga_motion;
        value_t const deg = value_t(pi / 180.0), tol = scaled_tol(1.0e-14);
        // the figure: turned by 30 deg, then moved by (2.4, 1.6) in the body and turned
        // by -25 deg
        mvec2dp_u const M_0 =
            motor_from_pose2dp(pose2dp{vec2dp(2.6, 0.6, 1.0), value_t(30.0) * deg});
        mvec2dp_u const M_b =
            motor_from_pose2dp(pose2dp{vec2dp(2.4, 1.6, 1.0), value_t(-25.0) * deg});
        mvec2dp_u const M(rgpr(M_0, M_b)), M_w(rgpr(M, rrev(M_0)));
        CHECK(off(mvec2dp_u(rgpr(rrev(M_0), M)), M_b) < tol);
        CHECK(off(mvec2dp_u(rgpr(M_w, M_0)), M) < tol);
        CHECK(off(M_w, mvec2dp_u(rgpr(rgpr(M_0, M_b), rrev(M_0)))) < tol);
        CHECK(shown(move2dp(O_2dp, M), 3.878, 3.186, 1.0, 0.0006));
        vec2dp const moved = move2dp(O_2dp, M) - move2dp(O_2dp, M_0);
        CHECK(shown(moved, 1.28, 2.59, 0.0, 0.005));
        CHECK(off(moved, move2dp(vec2dp(2.4, 1.6, 0.0), M_0)) < tol);
        CHECK(std::abs(motion_error_body(M_0, M).z + value_t(25.0) * deg) < tol);
        CHECK(std::abs(motion_error_world(M_0, M).z + value_t(25.0) * deg) < tol);

        // in space: the generators, the sandwich through the exponential, and that the
        // sandwich leaves the pseudoscalar component, which tells the sheets apart
        mvec3dp_e const G = rexp(bivec3dp{0.4, -0.7, 0.9, 1.1, 0.2, -0.6});
        bivec3dp const B(-0.5, 0.3, 0.8, 0.4, 0.9, -0.2);
        mvec3dp_e const inside = rexp(move3dp(B, G));
        mvec3dp_e const outside(rgpr(rgpr(G, rexp(B)), rrev(G)));
        CHECK(off(inside, outside) < tol);
        CHECK(std::abs(outside.c7 - rexp(B).c7) < tol);
        mvec3dp_e const N(rgpr(G, rexp(bivec3dp(value_t(0.5) * B))));
        CHECK(off(motion_error_body(G, N), B) < tol);
        CHECK(off(motion_error_world(G, N), move3dp(B, G)) < tol);
        // the reference first: exchanged, both errors change their sign
        CHECK(off(motion_error_body(N, G), -motion_error_body(G, N)) < tol);
        CHECK(off(motion_error_world(N, G), -motion_error_world(G, N)) < tol);
        // the sandwich of a product applies the right factor first
        CHECK(off(mvec3dp_e(rrev(rgpr(G, N))), mvec3dp_e(rgpr(rrev(N), rrev(G)))) < tol);
        vec3dp const X(1.0, 2.0, -0.5, 1.0);
        CHECK(off(move3dp(X, mvec3dp_e(rgpr(G, N))), move3dp(move3dp(X, N), G)) < tol);
        CHECK(off(move3dp(X, mvec3dp_e(rgpr(G, N))), move3dp(move3dp(X, G), N)) > 0.1);
    }

    TEST_CASE("pga3dp: the product of a heading and a roll, and its logarithm's table")
    {
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the table's last rows are beyond its "
                    "resolution");
            return;
        }
        using namespace pga_motion;
        value_t const deg = pi / 180.0, roll = 0.01;
        auto const product = [&](value_t psi, value_t eps_roll) {
            return mvec3dp_e(
                rgpr(get_motor(z_axis_3dp, psi), get_motor(x_axis_3dp, eps_roll)));
        };
        for (value_t const psi : {0.6, 2.5, 4.0}) {
            value_t const a = 0.5 * psi, b = 0.5 * 0.7;
            CHECK(
                off(product(psi, 0.7), motor3(0.0,
                                              std::cos(a) * std::sin(b) * x_axis_3dp +
                                                  std::sin(a) * std::sin(b) * y_axis_3dp +
                                                  std::sin(a) * std::cos(b) * z_axis_3dp,
                                              std::cos(a) * std::cos(b))) < 1.0e-15);
        }
        struct row {
            double psi, read, first_order, direction, digits;
        };
        for (row const& r :
             {row{0.0, 1.000, 1.000, 0.0, 0.0005}, row{90.0, 1.111, 1.111, 45.0, 0.0005},
              row{180.0, 1.571, 1.571, 90.0, 0.0005},
              row{270.0, 3.332, 3.332, 135.0, 0.0005},
              row{350.0, 34.99, 35.04, 175.0, 0.005},
              row{359.0, 311.4, 359.0, 179.5, 0.05}}) {
            CAPTURE(r.psi);
            bivec3dp const B = 2.0 * rlog(product(r.psi * deg, roll));
            CHECK(shown(std::hypot(B.vx, B.vy) / roll, r.read, r.digits));
            CHECK(shown(std::atan2(B.vy, B.vx) / deg, r.direction, 0.05));
            value_t const a = 0.5 * r.psi * deg;
            CHECK(shown(r.psi == 0.0 ? 1.0 : a / std::sin(a), r.first_order, r.digits));
        }
        // to first order rlog(Y (v) R) = rlog(Y) + J^-1 rlog(R), J^-1 the inverse of the
        // exponential's right Jacobian: across the vertical a turn by psi/2 and a stretch
        // by (psi/2) / sin(psi/2), along it the identity. The rest falls as the square.
        value_t const psi = 2.0, a = 0.5 * psi, s = a / std::sin(a);
        auto const rest = [&](value_t scale, value_t turn_by) {
            bivec3dp const r = scale * bivec3dp{0.3, -0.5, 0.4, 0.0, 0.0, 0.0};
            value_t const c = std::cos(turn_by), d = std::sin(turn_by);
            bivec3dp const J_inv_r{s * (c * r.vx - d * r.vy),
                                   s * (d * r.vx + c * r.vy),
                                   r.vz,
                                   0.0,
                                   0.0,
                                   0.0};
            mvec3dp_e const Y = get_motor(z_axis_3dp, psi);
            return off(rlog(mvec3dp_e(rgpr(Y, rexp(r)))), rlog(Y) + J_inv_r);
        };
        CHECK(rest(0.01, a) / rest(0.005, a) == doctest::Approx(4.0).epsilon(0.02));
        // FALSIFICATION: turned the other way the rest is of first order
        CHECK(rest(0.01, -a) / rest(0.005, -a) == doctest::Approx(2.0).epsilon(0.02));

        // a small rotation n added to the generator B moves the body by the inverse of
        // that: turned back by psi/2 and shrunk to sin(psi/2) / (psi/2) of itself
        for (auto const& [heading, left] : {std::pair{180.0, 0.64}, {350.0, 0.03}}) {
            CAPTURE(heading);
            value_t const half = 0.5 * heading * deg, n = 1.0e-6;
            bivec3dp const B = heading * deg * z_axis_3dp;
            mvec3dp_e const M = rexp(bivec3dp(0.5 * B));
            bivec3dp const got =
                motion_error_body(M, rexp(bivec3dp(0.5 * (B + n * x_axis_3dp))));
            value_t const size = std::hypot(got.vx, got.vy) / n;
            CHECK(std::abs(size - std::sin(half) / half) < 1.0e-6);
            CHECK(shown(size, left, 0.005));
            CHECK(std::abs(std::atan2(got.vy, got.vx) + half) < 1.0e-4);
            // applied as a factor instead, it arrives as it is
            bivec3dp const factor = motion_error_body(
                M, mvec3dp_e(rgpr(M, rexp(bivec3dp(0.5 * n * x_axis_3dp)))));
            CHECK(std::abs(factor.vx / n - 1.0) < 1.0e-8);
        }
    }

    TEST_CASE("pga3dp: the rate at which a leveling servo reduces a small tilt")
    {
        // turned back about the axis read off the pose, off by psi/2 and stretched by
        // (psi/2) / sin(psi/2), the tilt falls at that stretch times cos(psi/2); with the
        // body's error applied along the world's axes, at cos(psi); with the right error
        // at 1, all in units of k
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tilt of 1e-4 rad and its "
                    "difference quotient are below its resolution");
            return;
        }
        using namespace pga_motion;
        value_t const deg = pi / 180.0, roll = 1.0e-4;
        auto const falls = [&](value_t psi, auto const& read, bool world) {
            mvec3dp_e const Y = get_motor(z_axis_3dp, psi);
            mvec3dp_e const M(rgpr(Y, get_motor(x_axis_3dp, roll)));
            bivec3dp const e = read(Y, M);
            bivec3dp const level{e.vx, e.vy, 0.0, 0.0, 0.0, 0.0};
            auto const corrected = [&](value_t k_dt) {
                mvec3dp_e const D = rexp(bivec3dp(-0.5 * k_dt * level));
                return tilt_of(mvec3dp_e(world ? rgpr(D, M) : rgpr(M, D)));
            };
            return -(corrected(1.0e-3) - corrected(-1.0e-3)) / (2.0e-3 * roll);
        };
        auto const absolute = [](mvec3dp_e const&, mvec3dp_e const& M) {
            return bivec3dp(2.0 * rlog(M));
        };
        auto const body = [](mvec3dp_e const& Y, mvec3dp_e const& M) {
            return motion_error_body(Y, M);
        };
        auto const in_world = [](mvec3dp_e const& Y, mvec3dp_e const& M) {
            return motion_error_world(Y, M);
        };
        for (auto const& [psi, printed] :
             {std::pair{0.0, 1.0}, {90.0, 0.79}, {180.0, 0.0}, {270.0, -2.36}}) {
            CAPTURE(psi);
            value_t const a = 0.5 * psi * deg;
            value_t const expected = (psi == 0.0 ? 1.0 : a / std::sin(a)) * std::cos(a);
            CHECK(std::abs(falls(psi * deg, absolute, false) - expected) < 1.0e-3);
            CHECK(shown(expected, printed, 0.0051));
            CHECK(std::abs(falls(psi * deg, body, false) - 1.0) < 1.0e-3);
            CHECK(std::abs(falls(psi * deg, body, true) - std::cos(psi * deg)) < 1.0e-3);
            CHECK(std::abs(falls(psi * deg, in_world, true) - 1.0) < 1.0e-3);
        }
    }

    TEST_CASE("pga3dp: the parts of a motor that hold its twist about a direction")
    {
        // M = swing (v) twist: c = cos(sigma/2) cos(tau/2) and v . a = cos(sigma/2)
        // sin(tau/2), v the weight of the line part; tau = 2 atan2(v . a, c)
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-14), deg = value_t(pi / 180.0);
        vec3d const a(0.0, 0.6, 0.8);
        vec3d const n = ega::normalize(ega::cross(a, vec3d(1.0, 0.3, -0.2)));
        auto const turn = [](vec3d const& axis, value_t angle) {
            return get_motor(wdg(O_3dp, vec3dp(axis, 0.0)), angle);
        };
        auto const parts = [&](mvec3dp_e const& M) {
            return std::pair{value_t(ega::dot(to_vec3d(bivec3dp(gr2(M))), a)),
                             value_t(gr4(M))};
        };
        for (auto const& [tau, sigma] :
             {std::pair{0.7, 0.9}, {-1.9, 1.4}, {2.6, 2.2}, {0.4, 0.0}}) {
            CAPTURE(tau);
            value_t const ht = value_t(0.5 * tau), hs = value_t(0.5 * sigma);
            mvec3dp_e const swing = turn(n, value_t(sigma)),
                            twist = turn(a, value_t(tau));
            mvec3dp_e const M(rgpr(swing, twist));
            auto const [va, c] = parts(M);
            CHECK(std::abs(c - std::cos(hs) * std::cos(ht)) < tol);
            CHECK(std::abs(va - std::cos(hs) * std::sin(ht)) < tol);
            CHECK(std::abs(value_t(2.0) * std::atan2(va, c) - value_t(tau)) < tol);
            // the three terms of the line part, the third along n x a
            vec3d const v = to_vec3d(bivec3dp(gr2(M)));
            CHECK(ega::nrm(v - (std::cos(hs) * std::sin(ht) * a +
                                std::sin(hs) * std::cos(ht) * n +
                                std::sin(hs) * std::sin(ht) * ega::cross(n, a))) < tol);
            // the image of a is the swing's, and a translation changes neither part
            CHECK(off(move3dp(vec3dp(a, 0.0), M), move3dp(vec3dp(a, 0.0), swing)) < tol);
            auto const [va_t, c_t] =
                parts(mvec3dp_e(rgpr(get_motor(vec3dp(0.3, -0.7, 0.2, 0.0)), M)));
            CHECK(std::abs(va_t - va) + std::abs(c_t - c) < tol);
        }
        // the figure: a twist of 40 deg and a swing of 50 deg
        mvec3dp_e const M(
            rgpr(turn(n, value_t(50.0) * deg), turn(a, value_t(40.0) * deg)));
        auto const [va, c] = parts(M);
        CHECK(shown(c, 0.852, 0.0005));
        CHECK(shown(va, 0.310, 0.0005));
        CHECK(std::abs(turn_about(M, vec3dp(a, 0.0)) - value_t(40.0) * deg) < tol);
        // at a swing of a half turn both parts vanish
        auto const [va_h, c_h] =
            parts(mvec3dp_e(rgpr(turn(n, value_t(pi)), turn(a, 0.7))));
        CHECK(std::abs(va_h) + std::abs(c_h) < tol);
    }

    TEST_CASE(
        "pga3dp: whole turns with a small lean, as one generator and as two numbers")
    {
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: a lean of 1e-3 after a full turn lies "
                    "in the band where its logarithm is read the short way round");
            return;
        }
        using namespace pga_motion;
        auto const Y = [](value_t psi) { return get_motor(z_axis_3dp, psi); };
        for (value_t const lean : {0.1, 0.01, 0.001}) {
            CAPTURE(lean);
            mvec3dp_e const R = get_motor(x_axis_3dp, lean);
            // after one turn the pose is -R, after two +R: the generator's weight is
            // horizontal and carries no turns
            mvec3dp_e const lap(rgpr(R, Y(2.0 * pi))), laps(rgpr(R, Y(4.0 * pi)));
            CHECK(off(lap, -R) < 1.0e-14);
            CHECK(off(laps, R) < 1.0e-14);
            CHECK(std::abs(rlog(lap).vz) < 1.0e-9);
            CHECK(std::abs(rlog(laps).vz) < 1.0e-12);
            // the segment that closes the lap, halfway: interpolated as one generator it
            // tilts by about a radian, with the heading as a number it keeps the lean
            value_t const before = 2.0 * pi - 0.4;
            bivec3dp const from = 2.0 * rlog(mvec3dp_e(rgpr(R, Y(before))));
            bivec3dp const to = 2.0 * rlog(lap);
            value_t const tilt = tilt_of(rexp(bivec3dp(0.25 * (from + to))));
            CHECK(tilt > 0.7);
            CHECK(tilt < 1.6);
            mvec3dp_e const kept(rgpr(R, Y(0.5 * (before + 2.0 * pi))));
            CHECK(std::abs(tilt_of(kept) - lean) < 1.0e-14);
        }
        // yaw and tilt read off the images of the basis vectors; the components of the
        // generator's weight are neither
        mvec3dp_e const M(rgpr(Y(1.1), get_motor(y_axis_3dp, 0.6)));
        vec3dp const x = move3dp(e1_3dp, M);
        CHECK(std::abs(std::atan2(x.y, x.x) - 1.1) < 1.0e-14);
        CHECK(std::abs(tilt_of(M) - 0.6) < 1.0e-14);
        bivec3dp const B = 2.0 * rlog(M);
        CHECK(std::abs(B.vz - 1.1) > 0.02);
        CHECK(std::abs(std::hypot(B.vx, B.vy) - 0.6) > 0.02);
    }
}

TEST_SUITE("PGA motion: estimating a pose, linear maps and the camera")
{
    TEST_CASE("pga3dp: the error of a pose and of its velocity over a step")
    {
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-14);
        // M = M_hat (v) exp(delta/2), delta summed over the basis twists; carried along
        // with the frame over a step dM it reads rrev(dM) (v) delta (v) dM
        std::array<bivec3dp, 6> const E{e41_3dp, e42_3dp, e43_3dp,
                                        e23_3dp, e31_3dp, e12_3dp};
        std::array<value_t, 6> const comps{0.02, -0.03, 0.01, 0.05, 0.02, -0.04};
        bivec3dp delta{};
        for (size_t k = 0; k < 6; ++k)
            delta += comps[k] * E[k];
        mvec3dp_e const M_hat = rexp(bivec3dp{0.4, -0.7, 0.9, 1.1, 0.2, -0.6});
        mvec3dp_e const M(rgpr(M_hat, rexp(bivec3dp(value_t(0.5) * delta))));
        CHECK(off(motion_error_body(M_hat, M), delta) < tol);
        mvec3dp_e const dM = rexp(bivec3dp{0.05, 0.02, -0.04, 0.1, 0.3, -0.2});
        CHECK(off(motion_error_body(mvec3dp_e(rgpr(M_hat, dM)), mvec3dp_e(rgpr(M, dM))),
                  move3dp(delta, mvec3dp_e(rrev(dM)))) < tol);
        CHECK(off(delta, move3dp(delta, mvec3dp_e(rrev(dM)))) > 1.0e-3);
        // the columns of the adjoint are the moved basis twists
        auto const Ad = line_matrix(M);
        for (size_t k = 0; k < 6; ++k) {
            bivec3dp const col = move3dp(E[k], M);
            CHECK(
                off(bivec3dp{Ad[0][k], Ad[1][k], Ad[2][k], Ad[3][k], Ad[4][k], Ad[5][k]},
                    col) < tol);
        }

        if constexpr (!value_t_is_double) return; // the rest are difference quotients
        // the velocity in the body frame changes at a_m + g_b - omega x v_b, a_m what an
        // accelerometer measures: the acceleration without gravity, g upward at rest
        vec3d const g(0.0, 0.0, -9.81), v_0(1.0, -0.5, 0.3), acc(0.7, 1.9, -0.4);
        vec3d const omega(0.8, -0.5, 1.1); // body rate, constant
        auto const R = [&](value_t t) {
            using namespace hd::ga::ega; // the geometric product of two rotors
            return mvec3d_e(get_rotor(bivec3d(0.3, -0.4, 0.866), 0.9) *
                            exp(bivec3d(-0.5 * t * dual(omega))));
        };
        auto const to_body = [&](vec3d const& x, value_t t) {
            return ega::rotate(x, mvec3d_e(ega::rev(R(t))));
        };
        auto const v_b = [&](value_t t) { return to_body(vec3d(v_0 + t * acc), t); };
        vec3d const a_m = to_body(vec3d(acc - g), 0.0);
        vec3d const v_b_dot = rate_of(v_b, 1.0e-5);
        CHECK(ega::nrm(v_b_dot - (a_m + to_body(g, 0.0) - ega::cross(omega, v_b(0.0)))) <
              1.0e-8);
        CHECK(ega::nrm(v_b_dot - (a_m + to_body(g, 0.0))) > 0.5); // without the turn

        // a step with the twist at its start misses 1/2 v_b' dt^2 of the displacement,
        // with the twist at its midpoint the miss falls eight times on halving the step
        auto const miss = [&](value_t dt, value_t at) {
            vec3d const v = v_b(0.0) + at * dt * v_b_dot;
            mvec3dp_e const step = rexp(
                bivec3dp(0.5 * dt * bivec3dp{omega.x, omega.y, omega.z, v.x, v.y, v.z}));
            vec3d const world = dt * v_0 + 0.5 * dt * dt * acc;
            return vec3d(to_body(world, 0.0) - to_vec3d(move3dp(O_3dp, step)));
        };
        value_t const dt = 0.01;
        CHECK(ega::nrm(miss(dt, 0.0) - 0.5 * dt * dt * v_b_dot) /
                  ega::nrm(miss(dt, 0.0)) <
              0.02);
        CHECK(ega::nrm(miss(dt, 0.5)) / ega::nrm(miss(0.5 * dt, 0.5)) ==
              doctest::Approx(8.0).epsilon(0.05));
        CHECK(ega::nrm(miss(dt, 0.0)) / ega::nrm(miss(0.5 * dt, 0.0)) ==
              doctest::Approx(4.0).epsilon(0.05));
    }

    TEST_CASE("pga3dp: the residual of a bearing, its rows and its noise")
    {
        using namespace pga_motion;
        value_t const tol = scaled_tol(1.0e-14);
        // the figure
        vec3dp const C(0.0, 1.0, -2.0, 1.0), L_b(1.0, 2.2, 0.2, 1.0);
        vec3d const d = ega::normalize(vec3d(0.5, 0.25, 1.0));
        CHECK(shown(ega::nrm(vec3d(0.5, 0.25, 1.0)), 1.146, 0.0005));
        bivec3dp const l_c = wdg(C, vec3dp(d, 0.0));
        trivec3dp const r = wdg(l_c, L_b);
        CHECK(shown(r.x, -0.567, 0.0005));
        CHECK(shown(r.y, -0.087, 0.0005));
        CHECK(shown(r.z, 0.306, 0.0005));
        CHECK(shown(r.w, 0.698, 0.0005));
        vec3d const sight = to_vec3d(L_b) - to_vec3d(C);
        value_t const distance = ega::nrm(sight), length = ega::nrm(to_vec3d(r));
        value_t const error_angle = std::atan2(value_t(ega::nrm(ega::cross(d, sight))),
                                               value_t(ega::dot(d, sight)));
        CHECK(shown(length, 0.650, 0.0005));
        CHECK(shown(distance, 2.698, 0.0005));
        CHECK(shown(rad2deg(error_angle), 13.95, 0.005));
        CHECK(std::abs(length - distance * std::sin(error_angle)) < tol);
        CHECK(off(to_vec3d(r), ega::cross(d, sight)) < tol);

        // one row of the Jacobian, d(n . normal) / d(delta_k) = -n . normal of l_c ^
        // rcmt(E_k, L_b), is up to its sign the wrench of the force a = n x d at L_b: its
        // moment in the angular columns, its force in the linear ones
        std::array<bivec3dp, 6> const E{e41_3dp, e42_3dp, e43_3dp,
                                        e23_3dp, e31_3dp, e12_3dp};
        vec3d const n1 = ega::normalize(ega::cross(d, vec3d(0.0, 1.0, 0.0)));
        vec3d const n2 = ega::cross(d, n1);
        auto const row = [&](vec3d const& n) {
            std::array<value_t, 6> h{};
            for (size_t k = 0; k < 6; ++k) {
                trivec3dp const column = -wdg(l_c, rcmt(E[k], L_b));
                h[k] = value_t(ega::dot(n, to_vec3d(column)));
            }
            return h;
        };
        for (vec3d const& n : {n1, n2, ega::normalize(vec3d(0.3, -0.8, 0.5))}) {
            bivec3dp const W = wdg(L_b, vec3dp(ega::cross(n, d), 0.0));
            std::array<value_t, 6> const wrench{W.mx, W.my, W.mz, W.vx, W.vy, W.vz};
            auto const h = row(n);
            for (size_t k = 0; k < 6; ++k)
                CHECK(std::abs(h[k] + wrench[k]) < tol);
        }
        // along d the residual and its row are zero, and so is its noise
        for (value_t const x : row(d))
            CHECK(std::abs(x) < tol);
        CHECK(std::abs(value_t(ega::dot(d, to_vec3d(r)))) < tol);
        // the plane passes through C, so its offset follows from the normal
        CHECK(std::abs(r.w + value_t(ega::dot(to_vec3d(r), to_vec3d(C)))) < tol);

        // a landmark on the ray, the direction off by a small angle about n1 or n2: each
        // moves one of the two components, by the angle times the distance
        vec3dp const on_ray(to_vec3d(C) + distance * d, 1.0);
        value_t const angle = per_precision(1.0e-6, 1.0e-3);
        value_t const rough = per_precision(1.0e-5, 1.0e-2);
        for (auto const& [axis, other] : {std::pair{n1, n2}, std::pair{n2, n1}}) {
            vec3d const d_off = ega::rotate(d, ega::get_rotor(ega::dual(axis), angle));
            vec3d const normal = to_vec3d(wdg(wdg(C, vec3dp(d_off, 0.0)), on_ray));
            value_t const along = value_t(ega::dot(axis, normal)) / (angle * distance);
            CHECK(std::abs(std::abs(along) - value_t(1.0)) < rough);
            CHECK(std::abs(value_t(ega::dot(other, normal))) / (angle * distance) <
                  rough);
        }
    }

    TEST_CASE("pga2dp / pga3dp / ega3d: the inverse of a linear map by the complements")
    {
        using namespace linear_maps;
        value_t const tol = scaled_tol(1.0e-13);
        draws d{20261231u};
        for (int k = 0; k < 20; ++k) {
            CAPTURE(k);
            linear_map3dp const f(d.regular<4>()), f_T = transpose(f), f_inv = inverse(f);
            value_t const det = f.det();
            vec3dp const X = d.v3dp(), Y = d.v3dp();
            bivec3dp const B = wdg(X, d.v3dp()), D = wdg(Y, d.v3dp());
            trivec3dp const T = wdg(B, Y), U = wdg(D, X);
            // f^-1(X) ^ Y = 1/det(f) X ^ f(Y)
            CHECK(rel(value_t(wdg(apply(f_inv, X), T)),
                      value_t(wdg(X, apply(f, T))) / det) < tol);
            CHECK(rel(value_t(wdg(apply(f_inv, B), D)),
                      value_t(wdg(B, apply(f, D))) / det) < tol);
            CHECK(rel(value_t(wdg(apply(f_inv, T), X)),
                      value_t(wdg(T, apply(f, X))) / det) < tol);
            // f^-1(X) = 1/det(f) l_cmpl(f^T(r_cmpl(X)))
            value_t const s = value_t(1.0) / det;
            CHECK(rel(apply(f_inv, X), vec3dp(s * l_cmpl(apply(f_T, r_cmpl(X))))) < tol);
            CHECK(rel(apply(f_inv, B), bivec3dp(s * l_cmpl(apply(f_T, r_cmpl(B))))) <
                  tol);
            CHECK(rel(apply(f_inv, U), trivec3dp(s * l_cmpl(apply(f_T, r_cmpl(U))))) <
                  tol);
            // FALSIFICATION: the right complement on the way back
            CHECK(rel(apply(f_inv, X), vec3dp(s * r_cmpl(apply(f_T, r_cmpl(X))))) > 0.01);

            linear_map2dp const g(d.regular<3>());
            vec2dp const p = d.v2dp();
            bivec2dp const l = wdg(p, d.v2dp());
            value_t const sg = value_t(1.0) / g.det();
            CHECK(rel(apply(inverse(g), p),
                      vec2dp(sg * cmpl(apply(transpose(g), cmpl(p))))) < tol);
            CHECK(rel(apply(inverse(g), l),
                      bivec2dp(sg * cmpl(apply(transpose(g), cmpl(l))))) < tol);
            linear_map3d const h(d.regular<3>());
            vec3d const u = d.v3d();
            CHECK(rel(apply(inverse(h), u),
                      vec3d(value_t(1.0) / h.det() *
                            ega::cmpl(apply(transpose(h), ega::cmpl(u))))) < tol);

            // the matrix on lines holds the 2 x 2 minors, that on planes det(f) f^-T
            auto const A = grade_matrix<1>(f);
            auto const A2 = grade_matrix<2>(f);
            auto const A3 = grade_matrix<3>(f), A_inv = grade_matrix<1>(f_inv);
            std::array<std::array<size_t, 2>, 6> const pairs{
                {{3, 0}, {3, 1}, {3, 2}, {1, 2}, {2, 0}, {0, 1}}};
            for (size_t i = 0; i < 6; ++i)
                for (size_t j = 0; j < 6; ++j) {
                    auto const [r1, r2] = pairs[i];
                    auto const [c1, c2] = pairs[j];
                    CHECK(rel(A2[i][j], A[r1][c1] * A[r2][c2] - A[r1][c2] * A[r2][c1]) <
                          tol);
                }
            for (size_t i = 0; i < 4; ++i)
                for (size_t j = 0; j < 4; ++j)
                    CHECK(rel(A3[i][j], det * A_inv[j][i]) < tol);
        }
        // of a singular map the numerator gives the plane of the points it maps into a
        // plane; the map of the adjugate matrix vanishes above grade one
        auto m = d.regular<4>();
        for (size_t c = 0; c < 4; ++c)
            m[2][c] = m[0][c] - value_t(0.5) * m[1][c];
        linear_map3dp const flat(m);
        CHECK(std::abs(flat.det()) < scaled_tol(1.0e-14));
        trivec3dp const plane(0.3, -0.8, 0.5, 0.7);
        trivec3dp const source = l_cmpl(apply(transpose(flat), r_cmpl(plane)));
        CHECK(cn(source) > 0.1);
        for (int k = 0; k < 5; ++k) {
            vec3dp const X = d.v3dp();
            CHECK(rel(value_t(wdg(source, X)), value_t(wdg(plane, apply(flat, X)))) <
                  tol);
        }
        CHECK(cn(apply(adjugate(flat), plane)) < scaled_tol(1.0e-13));
    }

    TEST_CASE("pga2dp / pga3dp: the matrices of a motion on lines, as in vector algebra")
    {
        using namespace linear_maps;
        value_t const tol = scaled_tol(1.0e-14);
        mvec3dp_e const M = rexp(bivec3dp{0.4, -0.7, 0.9, 1.1, 0.2, -0.6});
        auto const T = motion_matrix(M);
        auto const R = [&T](vec3d const& x) {
            return vec3d(T[0][0] * x.x + T[0][1] * x.y + T[0][2] * x.z,
                         T[1][0] * x.x + T[1][1] * x.y + T[1][2] * x.z,
                         T[2][0] * x.x + T[2][1] * x.y + T[2][2] * x.z);
        };
        vec3d const t(T[0][3], T[1][3], T[2][3]);
        vec3d const p(1.0, 2.0, -0.5), dir(0.3, 1.2, -0.5), mom = ega::cross(p, dir);
        CHECK(rel(to_vec3d(move3dp(vec3dp(p, 1.0), M)), vec3d(R(p) + t)) < tol);
        bivec3dp const moved = move3dp(wdg(vec3dp(p, 1.0), vec3dp(dir, 0.0)), M);
        CHECK(rel(to_vec3d(moved), R(dir)) < tol);
        CHECK(rel(vec3d(moved.mx, moved.my, moved.mz),
                  vec3d(R(mom) + ega::cross(t, R(dir)))) < tol);

        // the line a x + b y + c = 0 of the plane is (-b, a, -c)
        value_t const a = 0.7, b = -1.3, c = 2.1;
        bivec2dp const l(-b, a, -c);
        for (vec2dp const& X :
             {vec2dp(0.0, 0.0, 1.0), vec2dp(2.0, -1.0, 1.0), vec2dp(-0.4, 3.0, 1.0)}) {
            CHECK(std::abs(value_t(wdg(X, l)) - (a * X.x + b * X.y + c)) < tol);
        }
        // its three numbers and the three coefficients move with different matrices
        mvec2dp_u const N = rexp(vec2dp{1.4, -2.7, 0.9});
        auto const A = line_matrix(N);
        auto const times = [&A](value_t x, value_t y, value_t z) {
            return bivec2dp(A[0][0] * x + A[0][1] * y + A[0][2] * z,
                            A[1][0] * x + A[1][1] * y + A[1][2] * z,
                            A[2][0] * x + A[2][1] * y + A[2][2] * z);
        };
        CHECK(rel(times(-b, a, -c), move2dp(l, N)) < tol);
        // FALSIFICATION: the coefficients moved with the matrix of the components
        bivec2dp const wrong = times(a, b, c), right = move2dp(l, N);
        CHECK(rel(wrong, bivec2dp(right.y, -right.x, -right.z)) > 0.1);
    }

    TEST_CASE("pga3dp: a stretched part, a shadow and a place on a belt by linear maps")
    {
        value_t const tol = 200.0 * std::numeric_limits<value_t>::epsilon();
        // a part stretched by 2 along x: its face x + y = 1, moved as a plane, lies on
        // x/2 + y = 1; its old normal moved like a direction is not perpendicular to it
        linear_map3dp const stretch(
            {vec3dp(value_t(2.0) * e1_3dp), e2_3dp, e3_3dp, e4_3dp});
        trivec3dp const face(1.0, 1.0, 0.0, -1.0);
        trivec3dp const new_face = apply(stretch, face);
        CHECK(is_congruent(new_face, trivec3dp(0.5, 1.0, 0.0, -1.0), tol));
        vec3dp const along(-2.0, 1.0, 0.0, 0.0); // a direction in the new face
        vec3dp const moved_normal = apply(stretch, vec3dp(1.0, 1.0, 0.0, 0.0));
        CHECK(std::abs(value_t(
                  dot(vec3dp(new_face.x, new_face.y, new_face.z, 0.0), along))) < tol);
        CHECK(std::abs(value_t(dot(moved_normal, along))) > 1.0);
        bivec3dp const edge =
            join(vec3dp(1.0, 0.0, 0.0, 1.0), vec3dp(1.0, 0.0, 2.0, 1.0));
        CHECK(is_close(
            bivec3dp(apply(stretch, edge)),
            bivec3dp(join(vec3dp(2.0, 0.0, 0.0, 1.0), vec3dp(2.0, 0.0, 2.0, 1.0))), tol));

        // the shadow of a lamp at the height 4: join with the lamp, meet with the ground
        vec3dp const lamp(0.0, 0.0, 4.0, 1.0);
        trivec3dp const ground(0.0, 0.0, 1.0, 0.0);
        auto on_ground = [&](vec3dp const& X) { return rwdg(join(lamp, X), ground); };
        linear_map3dp const shadow(
            {on_ground(e1_3dp), on_ground(e2_3dp), on_ground(e3_3dp), on_ground(e4_3dp)});
        vec3dp const top(1.0, 0.0, 2.0, 1.0), other(1.0, 1.0, 1.0, 1.0);
        CHECK(is_close(vec3dp(unitize(apply(shadow, top))), vec3dp(2.0, 0.0, 0.0, 1.0),
                       tol));
        CHECK(is_congruent(bivec3dp(apply(shadow, join(top, other))),
                           bivec3dp(join(on_ground(top), on_ground(other))), tol));
        CHECK(std::abs(shadow.det()) < tol);
        CHECK_THROWS(inverse(shadow)); // the height is lost

        // a camera 1 m above a belt, looking down at 60 deg: pixel to place, and back
        value_t const down = value_t(pi) / 3.0;
        mvec3dp_e const M =
            rgpr(get_motor(vec3dp(0.2, -0.5, 1.0, 0.0)),
                 get_motor(wdg(O_3dp, e1_3dp), -(value_t(pi) / 2.0 + down)));
        CHECK(is_close(vec3dp(move3dp(e3_3dp, M)),
                       vec3dp(0.0, std::cos(down), -std::sin(down), 0.0), tol));
        camera3dp const cam(M, 800.0, 800.0, 640.0, 360.0);
        linear_map2dp const H(
            {project(cam, e1_3dp), project(cam, e2_3dp), project(cam, e4_3dp)});
        vec2dp const pixel = unitize(project(cam, vec3dp(0.3, 0.25, 0.0, 1.0)));
        CHECK(std::abs(pixel.x - 640.0 - 64.0) < 0.5);
        CHECK(std::abs(pixel.y - 360.0 + 96.0) < 0.5);
        CHECK(is_close(vec2dp(unitize(apply(inverse(H), pixel))), vec2dp(0.3, 0.25, 1.0),
                       value_t(50.0) * tol));
        bivec2dp const image_line = project(
            cam,
            bivec3dp(join(vec3dp(0.3, 0.25, 0.0, 1.0), vec3dp(0.5, 0.35, 0.0, 1.0))));
        CHECK(is_congruent(bivec2dp(apply(inverse(H), image_line)),
                           bivec2dp(join(vec2dp(0.3, 0.25, 1.0), vec2dp(0.5, 0.35, 1.0))),
                           value_t(50.0) * tol));
    }

    TEST_CASE("pga3dp: a camera's back-projection by one formula, and its figure")
    {
        using namespace linear_maps;
        value_t const tol = scaled_tol(1.0e-13);
        draws d{77u};
        // Y ^ P(Z) = beta I and back(Y) ^ Z = beta I with the same beta, for the image's
        // scalar 1 (the center), an image point (its ray) and an image line (its plane)
        for (int k = 0; k < 20; ++k) {
            CAPTURE(k);
            auto const P = camera_matrix(d);
            camera3dp const cam(P);
            auto const m = cam.matrix(); // P with the sign the camera chose
            vec3dp const X = d.v3dp(), W = d.v3dp();
            bivec3dp const L = wdg(X, W);
            trivec3dp const T = wdg(L, d.v3dp());
            vec2dp const p = d.v2dp();
            bivec2dp const l = wdg(p, d.v2dp());
            CHECK(rel(value_t(wdg(center(cam), T)), value_t(project(cam, T))) < tol);
            CHECK(rel(value_t(wdg(back_project(cam, p), L)),
                      value_t(wdg(p, project(cam, L)))) < tol);
            CHECK(rel(value_t(wdg(back_project(cam, l), X)),
                      value_t(wdg(l, project(cam, X)))) < tol);
            // classically: the plane is P^T l for the line's equation (a, b, c)
            value_t const a = l.y, b = -l.x, c = -l.z;
            trivec3dp const pl(m[0][0] * a + m[1][0] * b + m[2][0] * c,
                               m[0][1] * a + m[1][1] * b + m[2][1] * c,
                               m[0][2] * a + m[1][2] * b + m[2][2] * c,
                               m[0][3] * a + m[1][3] * b + m[2][3] * c);
            // (its negative: a plane and a point anticommute under the wedge)
            CHECK(rel(back_project(cam, l), trivec3dp(-pl)) < tol);
        }
        // ... and the ray is the join of the center with P^+ p = P^T (P P^T)^-1 p
        {
            pinhole const ph = draw_pinhole(d);
            camera3dp const cam(ph.M, 1.5, 1.2, 0.1, -0.2);
            auto const m = cam.matrix();
            linear_map2dp const PPt([&m] {
                std::array<std::array<value_t, 3>, 3> s{};
                for (size_t i = 0; i < 3; ++i)
                    for (size_t j = 0; j < 3; ++j)
                        for (size_t q = 0; q < 4; ++q)
                            s[i][j] += m[i][q] * m[j][q];
                return s;
            }());
            vec2dp const p(0.4, -0.3, 1.0), y = apply(inverse(PPt), p);
            vec3dp const Pp(m[0][0] * y.x + m[1][0] * y.y + m[2][0] * y.z,
                            m[0][1] * y.x + m[1][1] * y.y + m[2][1] * y.z,
                            m[0][2] * y.x + m[1][2] * y.y + m[2][2] * y.z,
                            m[0][3] * y.x + m[1][3] * y.y + m[2][3] * y.z);
            CHECK(rel(project(cam, Pp), p) < scaled_tol(1.0e-12));
            CHECK(is_congruent(back_project(cam, p), bivec3dp(join(center(cam), Pp)),
                               scaled_tol(1.0e-10)));
        }

        // the figure: K = Id, the center (0, 1, -2), looking along z
        vec3dp const C(0.0, 1.0, -2.0, 1.0), X(1.0, 1.5, 0.0, 1.0);
        camera3dp const cam(get_motor(vec3dp(0.0, 1.0, -2.0, 0.0)), value_t(1.0),
                            value_t(1.0), value_t(0.0), value_t(0.0));
        CHECK(rel(center(cam), C) < tol);
        CHECK(rel(project(cam, X), vec2dp(1.0, 0.5, 2.0)) < tol);
        vec2dp const p(0.5, 0.25, 1.0), p2(-0.25, 0.5, 1.0);
        bivec3dp const ray = back_project(cam, p);
        CHECK(rel(ray, bivec3dp{0.5, 0.25, 1.0, 1.5, -1.0, -0.5}) < tol);
        CHECK(cn(trivec3dp(wdg(ray, X))) < tol);
        trivec3dp const plane = back_project(cam, bivec2dp(join(p, p2)));
        CHECK(rel(plane, trivec3dp(-0.25, -0.75, 0.3125, 1.375)) < tol);
        CHECK(cn(vec3dp(rwdg(plane, ray))) < tol);
        CHECK(std::abs(value_t(project(cam, plane))) < tol);

        // a pose that looks along -z, as in computer graphics, composed from the right
        // with half a turn about its x axis
        camera3dp const back(mvec3dp_e(rgpr(get_motor(vec3dp(0.0, 1.0, -2.0, 0.0)),
                                            get_motor(x_axis_3dp, value_t(pi)))),
                             value_t(1.0), value_t(1.0), value_t(0.0), value_t(0.0));
        vec2dp const seen = project(back, vec3dp(0.0, 1.0, -5.0, 1.0)); // 3 in front
        CHECK(rel(seen, vec2dp(0.0, 0.0, 3.0)) < tol);
    }
}
