// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

/////////////////////////////////////////////////////////////////////////////////////////
// The formulas of ga_docu.pdf, section "Motion", in CGA that the other headers of this
// suite do not check: the closed form of the exponential for every kind of simple
// generator, what the motors do to the point at infinity, the loxodromic motors as
// products of two exponentials, the screw, the lift of a rigid motor from PGA, and the
// numbers of the figure
/////////////////////////////////////////////////////////////////////////////////////////

#include <array>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

#include "doctest/doctest.h"

#include "ga/ga_pga.hpp" // the rigid motors that are lifted

#include "ga/ga_cga.hpp"
#include "ga_test_tolerance.hpp" // scaled_tol, per_precision

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::cga; // use specific operations of CGA (Conformal Algebra)

namespace cga_motion {

// the size of a difference: the root of the summed squares of the coefficients
template <typename A, typename B> value_t off(A const& a, B const& b)
{
    return std::sqrt(value_t(hd::ga::detail::coeff_sq(B(a - b))));
}
template <typename A> value_t size(A const& a)
{
    return std::sqrt(value_t(hd::ga::detail::coeff_sq(a)));
}

// a printed number: right to half a unit of its last digit
inline bool shown(value_t x, double printed, double half_unit)
{
    return std::abs(double(x) - printed) <= half_unit;
}

inline mvec2dc_e motor2(value_t s, bivec2dc const& B, value_t ps)
{
    return mvec2dc_e(scalar2dc(s), B, pscalar2dc(ps));
}
inline mvec3dc_u motor3(trivec3dc const& t, value_t ps)
{
    return mvec3dc_u(vec3dc{}, t, pscalar3dc(ps));
}
inline mvec3dc_u product3(mvec3dc_u const& a, mvec3dc_u const& b)
{
    auto const p = rgpr(a, b);
    return mvec3dc_u(gr1(p), gr3(p), gr5(p));
}
inline mvec2dc_e product2(mvec2dc_e const& a, mvec2dc_e const& b)
{
    auto const p = rgpr(a, b);
    return mvec2dc_e(gr0(p), gr2(p), gr4(p));
}

// cosh(w) and sinh(w) / w for w = sqrt(alpha), real for either sign of alpha
inline std::array<value_t, 2> even_functions(value_t alpha)
{
    if (alpha > value_t(0.0)) {
        value_t const w = std::sqrt(alpha);
        return {std::cosh(w), std::sinh(w) / w};
    }
    if (alpha < value_t(0.0)) {
        value_t const w = std::sqrt(-alpha);
        return {std::cos(w), std::sin(w) / w};
    }
    return {1.0, 1.0};
}

// a round point's position
inline vec2d position(vec2dc const& q) { return vec2d(q.x / q.z, q.y / q.z); }
inline vec3d position(vec3dc const& q) { return vec3d(q.x / q.w, q.y / q.w, q.z / q.w); }

} // namespace cga_motion

TEST_SUITE("CGA motion")
{
    TEST_CASE("cga2dc / cga3dc: the exponential of a simple generator in closed form")
    {
        // t (v) t = alpha I, and exp(t) = cosh(w) I + sinh(w) / w t with w = sqrt(alpha):
        // elliptic for alpha < 0, hyperbolic for alpha > 0, two terms for alpha = 0.
        // Against the series, whose powers are taken with the regressive product.
        using namespace cga_motion;
        value_t const tol = scaled_tol(1.0e-13);
        value_t const h = 0.5;
        struct kind2 {
            std::string name;
            bivec2dc t;
            int sign;
        };
        std::vector<kind2> const kinds2{
            {"a flat point", bivec2dc(h * flat_point2dc(0.4, -0.7)), -1},
            {"the dual of a flat point", r_dual(bivec2dc(h * flat_point2dc(0.4, -0.7))),
             1},
            {"a dipole", bivec2dc(h * dipole2dc(0.3, 0.2, 1.1, 0.6, 0.8)), -1},
            {"the dual of a dipole",
             r_dual(bivec2dc(h * dipole2dc(0.3, 0.2, 1.1, 0.6, 0.8))), 1},
            {"a translation", bivec2dc(gr2(get_translation(0.4, -1.1))), 0}};
        for (auto const& k : kinds2) {
            CAPTURE(k.name);
            mvec2dc_e const t = motor2(0.0, k.t, 0.0), sq = product2(t, t);
            value_t const alpha = value_t(gr4(sq));
            CHECK(off(sq, motor2(0.0, bivec2dc{}, alpha)) < tol);
            if (k.sign == 0) CHECK(std::abs(alpha) < scaled_tol(1.0e-15));
            else CHECK(value_t(k.sign) * alpha > 0.05);
            auto const [ch, sh_w] = even_functions(alpha);
            CHECK(off(rexp(k.t), motor2(0.0, sh_w * k.t, ch)) < tol);
            mvec2dc_e sum = motor2(0.0, bivec2dc{}, 1.0), term = sum;
            for (int n = 1; n <= 30; ++n) {
                term = (value_t(1.0) / value_t(n)) * product2(term, t);
                sum = sum + term;
            }
            CHECK(off(sum, rexp(k.t)) < tol);
        }
        struct kind3 {
            std::string name;
            trivec3dc t;
            int sign;
        };
        auto const round_circle = wdg(
            wdg(round_point3dc(1.3, 0.2, 0.1, 0.0), round_point3dc(0.2, 1.1, -0.3, 0.0)),
            round_point3dc(-0.7, 0.3, 0.6, 0.0));
        std::vector<kind3> const kinds3{
            {"a line", trivec3dc(h * line3dc(0.4, -0.7, 0.2, 0.6, 0.0, 0.8)), -1},
            {"a circle", trivec3dc(h * round_circle), -1},
            {"the dual of a flat point",
             dual(bivec3dc(h * flat_point3dc(0.4, -0.7, 0.2))), 1},
            {"the dual of a dipole",
             dual(bivec3dc(h * dipole3dc(0.3, 0.2, -0.1, 1.1, 0.0, 0.6, 0.8))), 1},
            {"a translation", trivec3dc(gr3(get_translation(0.4, -1.1, 0.3))), 0}};
        for (auto const& k : kinds3) {
            CAPTURE(k.name);
            mvec3dc_u const t = motor3(k.t, 0.0), sq = product3(t, t);
            value_t const alpha = value_t(gr5(sq));
            CHECK(off(sq, motor3(trivec3dc{}, alpha)) < tol);
            if (k.sign == 0) CHECK(std::abs(alpha) < scaled_tol(1.0e-15));
            else CHECK(value_t(k.sign) * alpha > 0.05);
            auto const [ch, sh_w] = even_functions(alpha);
            mvec3dc_u const M = rexp(k.t);
            CHECK(off(M, motor3(sh_w * k.t, ch)) < tol);
            mvec3dc_u sum = motor3(trivec3dc{}, 1.0), term = sum;
            for (int n = 1; n <= 30; ++n) {
                term = (value_t(1.0) / value_t(n)) * product3(term, t);
                sum = sum + term;
            }
            CHECK(off(sum, M) < tol);
            // what rlog reads: V (v) V = sinh(w)^2 I
            mvec3dc_u const V = motor3(gr3(M), 0.0);
            CHECK(off(product3(V, V), motor3(trivec3dc{}, sh_w * sh_w * alpha)) < tol);
        }
    }

    TEST_CASE("cga2dc / cga3dc: what the motors do to the point at infinity")
    {
        // a rigid motion leaves its vector unchanged, a dilation multiplies it by the
        // scale factor, a transversion moves it
        using namespace cga_motion;
        value_t const tol = scaled_tol(1.0e-13);
        value_t const sigma = 1.7;
        vec3dc const inf3 = e5_3dc;
        CHECK(off(transform(inf3, get_translation(0.4, -1.1, 0.3)), inf3) < tol);
        CHECK(off(transform(inf3, get_rotation(1.0, 2.0, 0.5, 0.6, 0.0, 0.8, 0.9)),
                  inf3) < tol);
        CHECK(off(transform(inf3, get_dilation(value_t(0.4), value_t(-0.7), value_t(0.2),
                                               sigma)),
                  vec3dc(sigma * inf3)) < tol);
        CHECK_FALSE(
            is_congruent(transform(inf3, get_transversion(0.3, 0.5, -0.2)), inf3));
        vec2dc const inf2 = e4_2dc;
        CHECK(off(transform(inf2, get_translation(0.4, -1.1)), inf2) < tol);
        CHECK(off(transform(inf2, get_rotation(1.0, 2.0, 0.9)), inf2) < tol);
        CHECK(off(transform(inf2, get_dilation(value_t(0.4), value_t(-0.7), sigma)),
                  vec2dc(sigma * inf2)) < tol);

        // the inversion as a sandwich with the sphere itself, and a transversion as a
        // translation between two inversions in the unit sphere
        quadvec3dc const s = sphere3dc(0.3, -0.2, 0.5, 1.4);
        vec3dc const q = round_point3dc(1.0, 2.0, -0.4, 0.0);
        CHECK(off(invert_on(q, s), vec3dc(-gr1(rgpr(rgpr(s, q), rrev(s))))) == 0.0);
        vec3d const c(0.3, -0.2, 0.5), arm = position(q) - c;
        CHECK(off(position(invert_on(q, s)),
                  vec3d(c + (value_t(1.96) / value_t(ega::nrm_sq(arm))) * arm)) < tol);
        quadvec3dc const unit = sphere3dc(0.0, 0.0, 0.0, 1.0);
        vec3dc const there = invert_on(
            transform(invert_on(q, unit), get_translation(0.3, 0.5, -0.2)), unit);
        CHECK(off(position(there),
                  position(transform(q, get_transversion(0.3, 0.5, -0.2)))) < tol);
    }

    TEST_CASE("cga3dc: a dilation, a screw and a loxodromic motor from exponentials")
    {
        using namespace cga_motion;
        value_t const tol = scaled_tol(1.0e-13);
        // the dilation: the antidual of the flat point at its center, with the rapidity
        // zeta = -1/2 ln(sigma); repeated, the factors multiply
        value_t const sigma = 1.7, zeta_d = value_t(-0.5) * std::log(sigma);
        bivec3dc const m = flat_point3dc(0.4, -0.7, 0.2);
        mvec3dc_u const D = rexp(trivec3dc(zeta_d * antidual(m)));
        CHECK(off(D, get_dilation(value_t(0.4), value_t(-0.7), value_t(0.2), sigma)) <
              tol);
        CHECK(off(product3(D, D), rexp(trivec3dc(value_t(-0.5) * std::log(sigma * sigma) *
                                                 antidual(m)))) < tol);
        vec3dc const q = round_point3dc(1.4, 0.3, -0.8, 0.0);
        vec3d const center(0.4, -0.7, 0.2);
        CHECK(off(position(transform(q, D)),
                  vec3d(center + sigma * (position(q) - center))) < tol);

        // a screw: the rotation about l and the translation along it, e5 (v) l its
        // generator; the sum of the two generators is not simple and is refused
        value_t const phi = 0.9, delta = 0.7;
        trivec3dc const l = line3dc(0.4, -0.7, 0.2, 0.6, 0.0, 0.8);
        trivec3dc const along(gr3(rgpr(e5_3dc, l)));
        CHECK(
            off(motor3(along, 0.0), mvec3dc_u(gr1(rgpr(e5_3dc, l)), gr3(rgpr(e5_3dc, l)),
                                              gr5(rgpr(e5_3dc, l)))) < tol);
        mvec3dc_u const turn = rexp(trivec3dc(value_t(0.5) * phi * l));
        mvec3dc_u const shift = rexp(trivec3dc(value_t(0.5) * delta * along));
        CHECK(off(turn, get_rotation(value_t(0.4), value_t(-0.7), value_t(0.2),
                                     value_t(0.6), value_t(0.0), value_t(0.8), phi)) <
              tol);
        CHECK(off(shift, get_translation(value_t(0.6) * delta, value_t(0.0),
                                         value_t(0.8) * delta)) < tol);
        CHECK(off(product3(turn, shift), product3(shift, turn)) < tol);
        trivec3dc const both(value_t(0.5) * phi * l + value_t(0.5) * delta * along);
        CHECK_THROWS_AS((void)rexp(both), std::invalid_argument);

        // the loxodromic motor: phi/2 about the carrier line of the dipole and zeta along
        // its dual, scaled to h (v) h = I; the two commute
        value_t const zeta = 0.35;
        bivec3dc const d = dipole3dc(0.3, 0.2, -0.1, 1.1, 0.0, 0.6, 0.8);
        trivec3dc const carrier = car(d);
        trivec3dc const l_d =
            (value_t(1.0) / std::sqrt(-value_t(gr5(rgpr(carrier, carrier))))) * carrier;
        trivec3dc const d_dual = dual(d);
        trivec3dc const h_d =
            (value_t(1.0) / std::sqrt(value_t(gr5(rgpr(d_dual, d_dual))))) * d_dual;
        mvec3dc_u const elliptic = rexp(trivec3dc(value_t(0.5) * phi * l_d));
        mvec3dc_u const hyperbolic = rexp(trivec3dc(zeta * h_d));
        mvec3dc_u const M = product3(elliptic, hyperbolic);
        CHECK(off(M, get_loxodromic(d, phi, zeta)) < tol);
        CHECK(off(M, product3(hyperbolic, elliptic)) < tol);
        for (value_t const r : {value_t(1.1), value_t(-1.1)}) {
            vec3dc const fixed =
                round_point3dc(value_t(0.3), value_t(0.2) + r * value_t(0.6),
                               value_t(-0.1) + r * value_t(0.8), value_t(0.0));
            CHECK(off(position(transform(fixed, M)), position(fixed)) < tol);
        }
    }

    TEST_CASE("cga3dc: a rigid motor is the one of PGA3DP times e5")
    {
        using namespace cga_motion;
        namespace pga = hd::ga::pga;
        value_t const tol = scaled_tol(1.0e-13);
        // a blade of pga3dp wedged with e5: grade two to three, e1234 to the pseudoscalar
        mvec3dp_e const P = pga::rexp(bivec3dp{0.4, -0.7, 0.9, 1.1, 0.2, -0.6});
        bivec3dp const B = hd::ga::gr2(P);
        bivec3dc const B_c(B.vx * e41_3dc + B.vy * e42_3dc + B.vz * e43_3dc +
                           B.mx * e23_3dc + B.my * e31_3dc + B.mz * e12_3dc);
        mvec3dc_u const M(value_t(hd::ga::gr0(P)) * e5_3dc, wdg(B_c, e5_3dc),
                          pscalar3dc(value_t(hd::ga::gr4(P))));
        for (vec3d const& x :
             {vec3d(0.0, 0.0, 0.0), vec3d(1.0, 2.0, -0.5), vec3d(-3.0, 0.4, 0.7)}) {
            vec3dc const q = round_point3dc(x.x, x.y, x.z, value_t(0.0));
            vec3dp const moved = pga::move3dp(vec3dp(x, 1.0), P);
            CHECK(off(position(transform(q, M)), pga::to_vec3d(moved)) < tol);
        }
        // a line, a flat object of both algebras
        bivec3dp const L =
            pga::wdg(vec3dp(1.0, 2.0, -0.5, 1.0), vec3dp(0.6, 0.0, 0.8, 0.0));
        bivec3dp const L_moved = pga::move3dp(L, P);
        auto const lifted = [](bivec3dp const& X) {
            return trivec3dc(
                wdg(bivec3dc(X.vx * e41_3dc + X.vy * e42_3dc + X.vz * e43_3dc +
                             X.mx * e23_3dc + X.my * e31_3dc + X.mz * e12_3dc),
                    e5_3dc));
        };
        CHECK(off(transform(lifted(L), M), lifted(L_moved)) < tol);
        // a pure rotation and a translation, as the builders give them
        mvec3dp_e const T = pga::get_motor(vec3dp(0.4, -1.1, 0.3, 0.0));
        bivec3dp const B_t = hd::ga::gr2(T);
        CHECK(off(motor3(lifted(B_t), 1.0), get_translation(0.4, -1.1, 0.3)) < tol);
    }

    TEST_CASE("cga2dc: the loxodromic motor of a dipole, and the figure of its flows")
    {
        using namespace cga_motion;
        value_t const tol = scaled_tol(1.0e-13);
        auto const unit_dipole = [](value_t cx, value_t cy, value_t r, value_t ux,
                                    value_t uy) {
            // the dipole with the points c -+ r u, scaled to d (v) d = -I
            bivec2dc const w = wdg(
                round_point2dc(value_t(cx - r * ux), value_t(cy - r * uy), value_t(0.0)),
                round_point2dc(value_t(cx + r * ux), value_t(cy + r * uy), value_t(0.0)));
            value_t const sq = value_t(gr4(rgpr(w, w)));
            return bivec2dc((value_t(1.0) / std::sqrt(-sq)) * w);
        };
        mvec2dc_e const I = motor2(0.0, bivec2dc{}, 1.0),
                        one = motor2(1.0, bivec2dc{}, 0.0);
        bivec2dc const d = unit_dipole(0.3, -0.2, 1.4, 0.6, 0.8);
        bivec2dc const h = r_dual(d);
        mvec2dc_e const d_m = motor2(0.0, d, 0.0), h_m = motor2(0.0, h, 0.0);
        CHECK(off(product2(d_m, d_m), value_t(-1.0) * I) < tol);
        CHECK(off(product2(h_m, h_m), I) < tol);
        CHECK(off(product2(d_m, h_m), value_t(-1.0) * one) < tol);
        CHECK(off(product2(h_m, d_m), value_t(-1.0) * one) < tol);
        CHECK(off(h, bivec2dc(-r_antidual(d))) < tol);
        for (auto const& [zeta_d, half_d] :
             {std::pair{0.4, 0.9}, {-0.7, 1.3}, {0.3, 0.0}, {0.0, 0.8}}) {
            CAPTURE(zeta_d);
            value_t const zeta = value_t(zeta_d), half = value_t(half_d);
            // the exponent (zeta 1 + phi/2 I) (v) d is a bivector
            mvec2dc_e const exponent = product2(motor2(zeta, bivec2dc{}, half), d_m);
            CHECK(off(exponent, motor2(0.0, zeta * h + half * d, 0.0)) < tol);
            mvec2dc_e const M = rexp(bivec2dc(gr2(exponent)));
            mvec2dc_e const hyperbolic = rexp(bivec2dc(zeta * h));
            mvec2dc_e const elliptic = rexp(bivec2dc(half * d));
            CHECK(off(product2(hyperbolic, elliptic), M) < tol);
            CHECK(off(product2(elliptic, hyperbolic), M) < tol);
            CHECK(off(elliptic, motor2(0.0, std::sin(half) * d, std::cos(half))) < tol);
            CHECK(off(hyperbolic, motor2(0.0, std::sinh(zeta) * h, std::cosh(zeta))) <
                  tol);
            // both points stay
            for (value_t const r : {value_t(1.4), value_t(-1.4)}) {
                vec2d const p(value_t(0.3) + r * value_t(0.6),
                              value_t(-0.2) + r * value_t(0.8));
                CHECK(off(position(transform(round_point2dc(p.x, p.y, value_t(0.0)), M)),
                          p) < value_t(10.0) * tol);
            }
        }

        // the figure: the dipole with the points (-1, 0) and (1, 0)
        bivec2dc const e = unit_dipole(0.0, 0.0, 1.0, 1.0, 0.0);
        auto const flow = [&e](value_t zeta, value_t half, vec2d const& p) {
            mvec2dc_e const M = rexp(bivec2dc(zeta * r_dual(e) + half * e));
            return position(transform(round_point2dc(p.x, p.y, value_t(0.0)), M));
        };
        // (a) circles through (x, 0) and (1/x, 0), counterclockwise about (1, 0) and
        // clockwise about (-1, 0); close to a fixed point by the full angle
        for (double const xd : {1.2, 1.4, 1.86, 3.43, -1.2, -1.86}) {
            CAPTURE(xd);
            value_t const x = value_t(xd), mid = value_t(0.5) * (x + value_t(1.0) / x);
            value_t const radius = value_t(0.5) * std::abs(x - value_t(1.0) / x);
            for (double const half : {0.2, 0.7, 1.3}) {
                vec2d const p = flow(0.0, value_t(half), vec2d(x, 0.0));
                CHECK(std::abs(std::hypot(p.x - mid, p.y) - radius) < tol);
            }
            vec2d const across = flow(0.0, value_t(0.5 * pi), vec2d(x, 0.0));
            CHECK(off(across, vec2d(value_t(1.0) / x, 0.0)) < tol);
        }
        CHECK(flow(0.0, 0.1, vec2d(1.2, 0.0)).y > 0.0);
        CHECK(flow(0.0, 0.1, vec2d(-1.2, 0.0)).y > 0.0); // clockwise, left of (-1, 0)
        CHECK(std::abs(flow(0.0, 0.1, vec2d(0.0, 0.4)).x) < tol); // the axis x = 0
        value_t const step = per_precision(1.0e-5, 1.0e-2);
        vec2d const turned = flow(0.0, 0.35, vec2d(value_t(1.0) + step, 0.0));
        CHECK(std::abs(std::atan2(turned.y, turned.x - value_t(1.0)) - value_t(0.7)) <
              value_t(2.0) * step);
        // (b) from (-1, 0) to (1, 0): the center moves to (tanh zeta, 0), and a point
        // stays on its circle through both fixed points
        vec2d const moved = flow(0.3, 0.0, vec2d(0.0, 0.0));
        CHECK(off(moved, vec2d(std::tanh(value_t(0.3)), 0.0)) < tol);
        CHECK(shown(moved.x, 0.29, 0.005));
        for (value_t const y : {value_t(0.268), value_t(0.577), value_t(1.732)}) {
            // the circle through (-1, 0), (1, 0) and (0, y) has its center at (0, c)
            value_t const c = value_t(0.5) * (y - value_t(1.0) / y);
            vec2d const p = flow(0.4, 0.0, vec2d(0.0, y));
            CHECK(p.x > 0.1);
            CHECK(std::abs(std::hypot(p.x, p.y - c) - std::hypot(value_t(1.0), c)) < tol);
        }
        // (c) zeta / (phi/2) = 0.3: a turn about a fixed point changes the distance to it
        // by exp(2 pi 0.3) = 6.6, inward at (1, 0), outward at (-1, 0)
        value_t const factor = std::exp(value_t(2.0 * pi * 0.3));
        CHECK(shown(factor, 6.6, 0.05));
        value_t const zeta = value_t(0.3 * pi), half = value_t(pi);
        value_t const rough = per_precision(1.0e-3, 0.2);
        vec2d const in = flow(zeta, half, vec2d(value_t(1.0) + step, 0.0));
        CHECK(std::abs(step / (in.x - value_t(1.0)) / factor - value_t(1.0)) < rough);
        vec2d const out = flow(zeta, half, vec2d(value_t(-1.0) - step, 0.0));
        CHECK(std::abs((value_t(-1.0) - out.x) / step / factor - value_t(1.0)) < rough);
    }
}
