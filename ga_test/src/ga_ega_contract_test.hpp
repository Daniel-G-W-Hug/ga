// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "ga_test_arith_check.hpp"
#include "ga_test_transwedge.hpp"

#include <array>
#include <cmath>
#include <type_traits>
#include <vector>

/////////////////////////////////////////////////////////////////////////////////////////
// EGA contracts: the arithmetic of every value type, and the operations of
// ga_ega{2,3}d_ops*.hpp that the topical tests did not reach, each pinned against an
// independently known answer
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("EGA contracts")
{
    TEST_CASE("ega2d: arithmetic contract of every value type")
    {
        arith_check::check<scalar2d>("scalar2d");
        arith_check::check<vec2d>("vec2d");
        arith_check::check<pscalar2d>("pscalar2d");
        arith_check::check<mvec2d_e>("mvec2d_e");
        arith_check::check<mvec2d>("mvec2d");
    }

    TEST_CASE("ega2d: an even multivector is built from (scalar, pseudoscalar) only")
    {
        static_assert(std::is_constructible_v<mvec2d_e, scalar2d, pscalar2d>);
        CHECK(mvec2d_e(scalar2d(1.0), pscalar2d(2.0)) == mvec2d_e(1.0, 2.0));
        // swapped parts, or parts of another algebra, do not compile
        static_assert(!std::is_constructible_v<mvec2d_e, pscalar2d, scalar2d>);
        static_assert(!std::is_constructible_v<mvec2d_e, scalar3d, pscalar3d>);
    }

    TEST_CASE("ega3d: arithmetic contract of every value type")
    {
        arith_check::check<scalar3d>("scalar3d");
        arith_check::check<vec3d>("vec3d");
        arith_check::check<bivec3d>("bivec3d");
        arith_check::check<pscalar3d>("pscalar3d");
        arith_check::check<mvec3d_e>("mvec3d_e");
        arith_check::check<mvec3d_u>("mvec3d_u");
        arith_check::check<mvec3d>("mvec3d");

        // the even multivector from a scalar and a pseudoscalar alone
        CHECK(mvec3d(scalar3d(2.0), pscalar3d(-3.0)) ==
              mvec3d(scalar3d(2.0)) + mvec3d(pscalar3d(-3.0)));
    }

    TEST_CASE("ega3d: angle between planes, and between a vector and a plane")
    {
        // the e12 plane and the e23 plane meet at a right angle; e12 against a plane
        // tilted by 30 deg about e1 encloses 30 deg
        value_t const a = deg2rad(30.0);
        bivec3d const tilted = wdg(e1_3d, vec3d(0.0, std::cos(a), std::sin(a)));
        CHECK(angle(e12_3d, e23_3d) == doctest::Approx(pi / 2));
        CHECK(angle(e12_3d, tilted) == doctest::Approx(a));
        CHECK(angle(e12_3d, e12_3d) == doctest::Approx(0.0));

        // a vector against a plane: the SIGNED angle between the line and the plane, the
        // same in both argument orders -- 0 in the plane, +pi/2 along its normal
        // cmpl(e12) = e3, -pi/2 against it, so the range is [-pi/2, pi/2]; reversing
        // the vector or the plane flips the sign
        vec3d const v(std::cos(a), 0.0, std::sin(a)); // 30 deg out of the e12 plane
        CHECK(angle(v, e12_3d) == doctest::Approx(a));
        CHECK(angle(e12_3d, v) == doctest::Approx(a));
        CHECK(angle(-v, e12_3d) == doctest::Approx(-a));
        CHECK(angle(e12_3d, -v) == doctest::Approx(-a));
        CHECK(angle(v, -e12_3d) == doctest::Approx(-a));
        CHECK(angle(e3_3d, e12_3d) == doctest::Approx(pi / 2));
        CHECK(angle(-e3_3d, e12_3d) == doctest::Approx(-pi / 2));
        CHECK(angle(e1_3d, e12_3d) == doctest::Approx(0.0));
        // scale-free, and pi/2 minus the angle to the plane's normal for every pair
        CHECK(angle(5.0 * v, 0.25 * e12_3d) == doctest::Approx(a));
        vec3d const w(0.3, -1.7, -0.6);
        bivec3d const B(-0.8, 0.4, 1.1);
        CHECK(angle(w, B) == doctest::Approx(pi / 2 - angle(w, vec3d(cmpl(B)))));
        CHECK(angle(-w, B) == doctest::Approx(pi / 2 - angle(-w, vec3d(cmpl(B)))));
    }

    TEST_CASE("ega3d: rotate_opt on a batch of bivectors is rotate, element-wise")
    {
        auto const R = get_rotor(e12_3d, deg2rad(40.0));
        std::vector<bivec3d> const B{e23_3d, e31_3d, e12_3d, bivec3d(1.0, -2.0, 0.5)};
        auto const rotated = rotate_opt(B, R);
        REQUIRE(rotated.size() == B.size());
        for (size_t i = 0; i < B.size(); ++i)
            CHECK(rotated[i] == rotate(B[i], R));
    }

    TEST_CASE("ega: is_close on scalars, pseudoscalars and even multivectors")
    {
        // a relative tolerance: a difference of 1e-14 is close at any scale, 1e-6 is not
        CHECK(is_close(scalar2d(3.0), scalar2d(3.0 + scaled_tol(3.0e-14))));
        CHECK_FALSE(is_close(scalar2d(3.0), scalar2d(3.0 + scaled_tol(3.0e-6))));
        CHECK(
            is_close(pscalar2d(-2.0e6), pscalar2d(-2.0e6 * (1.0 + scaled_tol(1.0e-14)))));
        CHECK_FALSE(is_close(pscalar2d(1.0), pscalar2d(-1.0)));
        CHECK(is_close(mvec2d_e(1.0, -2.0), mvec2d_e(1.0, -2.0 + 1.0e-14)));
        CHECK_FALSE(is_close(mvec2d_e(1.0, -2.0), mvec2d_e(1.0, 2.0)));
        // a tolerance can be widened explicitly
        CHECK(is_close(mvec2d_e(1.0, -2.0), mvec2d_e(1.0, -2.001), 1.0e-3));

        CHECK(is_close(scalar3d(3.0), scalar3d(3.0 + 3.0e-14)));
        CHECK_FALSE(is_close(scalar3d(3.0), scalar3d(3.1)));
        CHECK(is_close(pscalar3d(0.5), pscalar3d(0.5 + 1.0e-15)));
        CHECK_FALSE(is_close(pscalar3d(0.5), pscalar3d(0.6)));
        mvec3d_e const R = get_rotor(e12_3d, 0.3);
        CHECK(is_close(R, R * (1.0 + 1.0e-14)));
        CHECK_FALSE(is_close(R, -R)); // the same rotation, but not the same value
    }

    TEST_CASE("ega2d: exp of a bivector angle is the unit complex number")
    {
        // exp(I theta) = cos(theta) + I sin(theta); its square is the double angle
        value_t const theta = 0.7;
        auto const z = exp(I_2d, theta);
        CHECK(z == mvec2d_e(std::cos(theta), std::sin(theta)));
        CHECK(z * z == exp(I_2d, 2 * theta));
        CHECK(nrm(z) == doctest::Approx(1.0));
    }

    TEST_CASE("ega2d calculus: time derivative and gradient of a travelling wave")
    {
        // u(q, t) = cos(k.q - w t), |k| = w: du/dt = w sin(ph), grad u = -sin(ph) k,
        // d2u/dt2 = -w^2 cos(ph)
        value_t const w = 1.3;
        vec2d const k(0.6 * w, 0.8 * w);
        auto wave = [&](vec2d const& q, value_t t) {
            return scalar2d(std::cos(value_t(dot(k, q)) - w * t));
        };
        vec2d const r0(0.37, -0.62);
        value_t const t0 = 0.29;
        value_t const ph = value_t(dot(k, r0)) - w * t0;

        // the steps are chosen for double; in float their round-off dominates
        if constexpr (value_t_is_double) {
            CHECK(value_t(gr0(d_dt(wave, r0, t0, 1.0e-5))) ==
                  doctest::Approx(w * std::sin(ph)));
            CHECK(value_t(gr0(d_dt(wave, r0, t0, central_scheme(2, 2), 1.0e-3))) ==
                  doctest::Approx(-w * w * std::cos(ph)).epsilon(1.0e-5));
            auto const g = nabla(wave, r0, t0, 1.0e-5);
            CHECK(nrm(mvec2d(g) - mvec2d(-std::sin(ph) * k)) < 1.0e-8);
        }
    }

    TEST_CASE("ega: exp, log and sqrt at the identity")
    {
        // a zero angle or a zero plane is no rotation; log of no rotation is zero; and
        // the square root of the 2 pi rotor (-1, the identity rotation) is the identity
        mvec3d_e const id3(scalar3d(1.0), bivec3d{});
        CHECK(exp(e12_3d, 0.0) == id3);
        CHECK(exp(bivec3d{}, 1.2) == id3);
        CHECK(log(id3) == bivec3d{});
        CHECK(sqrt(mvec3d_e(-1.0, 0.0, 0.0, 0.0)) == id3);
        CHECK(sqrt(mvec2d_e(-1.0, 0.0)) == mvec2d_e(1.0, 0.0));
    }

    TEST_CASE("ega2d / ega3d: log round-trips on both sheets, through both roots")
    {
        // A versor M and -M are ONE transformation (the double cover). exp(log(M)) must
        // perform M's transformation at every angle -- across pi and 2 pi, where the
        // sine of the half angle passes 0 -- and on BOTH sheets; it is checked by the
        // transformation, not the representation. A systematic check of every
        // algebra's logarithm, made 2026-10-27 after a far-sheet defect in one of them:
        // it found the far sheet wrong in the pga2dp rlog, in sta4ds for boosts and null
        // rotors, and in both cga rlogs, and a screw near a full turn 1e-7 off in pga3dp.
        bivec3d const B = bivec3d{0.3, -0.4, 0.866} / nrm(bivec3d{0.3, -0.4, 0.866});
        for (double const a :
             {0.3, pi - 1.0e-9, pi, pi + 1.0e-9, 2.0 * pi - 1.0e-9, 2.0 * pi,
              2.0 * pi + 1.0e-9, 2.0 * pi + 0.3, 3.0 * pi, 4.0 * pi - 1.0e-9})
            for (double const s : {1.0, -1.0}) {
                CAPTURE(a);
                CAPTURE(s);
                auto const R2 = s * get_rotor(pscalar2d(1.0), a);
                CHECK(is_same_rotation(exp(log(R2)), R2));
                auto const R3 = s * get_rotor(B, a);
                CHECK(is_same_rotation(exp(log(R3)), R3));
            }
    }

    TEST_CASE("ega2d / ega3d: a small target, angle or frame is not a degenerate one")
    {
        // A SMALL object is not a degenerate one (2026-10-27). The storage types'
        // operator/ refused any divisor below 5.5e-16, absolutely, and overruled the
        // relative guards in front of it; the projections, angles and reciprocal frames
        // carried their own absolute floors. Each answer here is the unit-size one,
        // scaled as the contract says, and a ZERO object is still refused.
        double const s = 1.0e-8;
        vec3d const v{0.3, -0.7, 0.5}, w{1.0, 2.0, -0.5};
        bivec3d const B{0.2, -0.4, 0.9};
        CHECK(is_close(project_onto(v, vec3d(s * w)), project_onto(v, w)));
        CHECK(is_close(project_onto(v, bivec3d(s * B)), project_onto(v, B)));
        CHECK(std::abs(angle(vec3d(s * v), vec3d(s * w)) - angle(v, w)) <
              scaled_tol(1.0e-12));
        CHECK(std::abs(angle(vec3d(s * v), bivec3d(s * B)) - angle(v, B)) <
              scaled_tol(1.0e-12));
        vec2d const v2{0.3, -0.7}, w2{1.0, 2.0};
        CHECK(is_close(project_onto(v2, vec2d(s * w2)), project_onto(v2, w2)));
        CHECK(std::abs(angle(vec2d(s * v2), vec2d(s * w2)) - angle(v2, w2)) <
              scaled_tol(1.0e-12));
        // a frame of vectors 1e-6 long: its reciprocal frame is 1e6 times the unit one's
        auto const F = reciprocal_frame(vec3d(1.0e-6 * w), vec3d(1.0e-6 * v),
                                        vec3d{0.0, 0.0, 1.0e-6});
        auto const U = reciprocal_frame(w, v, vec3d{0.0, 0.0, 1.0});
        for (size_t i = 0; i < 3; ++i)
            CHECK(is_close(vec3d(1.0e-6 * F[i]), U[i]));
        CHECK(is_close(reciprocal_frame(vec2d(1.0e-6 * v2), vec2d(1.0e-6 * w2))[0],
                       vec2d(1.0e6 * reciprocal_frame(v2, w2)[0])));
        // ... and zero, or a dependent frame, is refused
        CHECK_THROWS(project_onto(v, vec3d{}));
        CHECK_THROWS(angle(v, vec3d{}));
        CHECK_THROWS(reciprocal_frame(w, vec3d(2.0 * w), v));
    }

    TEST_CASE("ega3d: the rate of a rotor and the rate of its generator")
    {
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the rates are central differences at "
                    "h = 1e-6, below float's resolution");
            return;
        }
        fmt::println("ega3d: the rate of a rotor against the rate of its generator");

        // R(t) = exp(-1/2 B(t)) R_0 in the world frame, R_0 exp(-1/2 B(t)) in the body
        // frame, with B(t) = B_0 + t B_1 (ga_docu.pdf, "Motion in EGA"). The rate of the
        // rotor is DEFINED by Rdot = -1/2 Omega_w R = -1/2 R Omega_b, and it is the rate
        // of the generator, Bdot = B_1, only where B and Bdot commute: a FIXED plane of
        // rotation. When the plane turns, to first order in B,
        //
        //     Omega_w = Bdot - 1/2 cmt(B, Bdot) + ...
        //     Omega_b = Bdot + 1/2 cmt(B, Bdot) + ...
        //
        // -- the signs of PGA's reversed, since the exponent carries -1/2 B. The rates
        // are taken from the rotor by central differences, Omega_w = -2 Rdot rev(R) and
        // Omega_b = -2 rev(R) Rdot; each formula is checked by its ORDER: halving B_0
        // cuts the residual by ~4 when it is right, by ~2 when it is not.
        value_t const h = 1.0e-6;
        mvec3d_e const R0 = exp(-0.5 * bivec3d{0.2, -0.4, 0.3});
        auto n = [](bivec3d const& b) {
            return std::sqrt(b.x * b.x + b.y * b.y + b.z * b.z);
        };
        auto residuals = [&](bivec3d const& B0, bivec3d const& B1) {
            auto Rw = [&](value_t t) { return exp(-0.5 * (B0 + t * B1)) * R0; };
            auto Rb = [&](value_t t) { return R0 * exp(-0.5 * (B0 + t * B1)); };
            mvec3d_e const dRw = (0.5 / h) * (Rw(h) - Rw(-h));
            mvec3d_e const dRb = (0.5 / h) * (Rb(h) - Rb(-h));
            bivec3d const Ow = gr2(-2.0 * (dRw * rev(Rw(0.0))));
            bivec3d const Ob = gr2(-2.0 * (rev(Rb(0.0)) * dRb));
            bivec3d const c = cmt(B0, B1);
            return std::array<value_t, 4>{n(Ow - B1), n(Ow - B1 + 0.5 * c), n(Ob - B1),
                                          n(Ob - B1 - 0.5 * c)};
        };
        struct rate_case {
            char const* name;
            bivec3d B0, B1;
            bool commute;
        };
        std::vector<rate_case> const cases{{"a fixed plane", 0.4 * bivec3d{0.6, 0.0, 0.8},
                                            1.2 * bivec3d{0.6, 0.0, 0.8}, true},
                                           {"a turning plane", bivec3d{0.36, 0.16, -0.12},
                                            bivec3d{0.3, -0.2, 0.5}, false}};
        fmt::println("    {:18s} {:>9s}  {:>17s}  {:>17s}  {:>17s}  {:>17s}", "rotation",
                     "cmt", "Omega_w - Bdot", "... + 1/2 cmt", "Omega_b - Bdot",
                     "... - 1/2 cmt");
        for (auto const& k : cases) {
            CAPTURE(k.name);
            auto const r1 = residuals(k.B0, k.B1);
            auto const r2 = residuals(0.5 * k.B0, k.B1);
            value_t const c = n(cmt(k.B0, k.B1));
            if (k.commute) {
                CHECK(c < 1.0e-15);
                for (value_t const r : r1)
                    CHECK(r < 1.0e-8);
            }
            else {
                CHECK(c > 0.05);
                CHECK(r1[0] / r2[0] < 2.5); // Omega_w = Bdot: first order
                CHECK(r1[1] / r2[1] > 3.5); // Omega_w = Bdot - 1/2 cmt: second order
                CHECK(r1[2] / r2[2] < 2.5); // Omega_b = Bdot: first order
                CHECK(r1[3] / r2[3] > 3.5); // Omega_b = Bdot + 1/2 cmt: second order
            }
            fmt::println(
                "    {:18s} {:9.2e}  {:9.2e} ({:4.1f})  {:9.2e} ({:4.1f})  {:9.2e} "
                "({:4.1f})  {:9.2e} ({:4.1f})",
                k.name, c, r1[0], r1[0] / r2[0], r1[1], r1[1] / r2[1], r1[2],
                r1[2] / r2[2], r1[3], r1[3] / r2[3]);
        }
        fmt::println("");
    }

    TEST_CASE(
        "ega2d / ega3d: the transwedge sum is the geometric product on every basis pair")
    {
        fmt::println("ega2d / ega3d: the transwedge sum is the geometric product on "
                     "every basis pair");

        // eqn. (grp_twdg) of the documentation from the algebra's own wedge, regressive
        // wedge, complements and dual, on every pair of basis blades; the regressive form
        // where the algebra has a regressive geometric product. The falsifiers: the
        // other sign pattern, (-1)^(k(k+1)/2), and the complement in place of the dual,
        // which only an identity metric cannot tell apart
        struct twdg_ega2d {
            static mvec2d lc(mvec2d const& x) { return l_cmpl(x); }
            static mvec2d rc(mvec2d const& x) { return r_cmpl(x); }
            static mvec2d rd(mvec2d const& x) { return r_dual(x); }
            static mvec2d w(mvec2d const& x, mvec2d const& y)
            {
                return hd::ga::ega::wdg(x, y);
            }
            static mvec2d rw(mvec2d const& x, mvec2d const& y)
            {
                return hd::ga::ega::rwdg(x, y);
            }
            static mvec2d gp(mvec2d const& x, mvec2d const& y) { return x * y; }
        };
        struct twdg_ega3d {
            static mvec3d lc(mvec3d const& x) { return cmpl(x); }
            static mvec3d rc(mvec3d const& x) { return cmpl(x); }
            static mvec3d rd(mvec3d const& x) { return dual(x); }
            static mvec3d w(mvec3d const& x, mvec3d const& y)
            {
                return hd::ga::ega::wdg(x, y);
            }
            static mvec3d rw(mvec3d const& x, mvec3d const& y)
            {
                return hd::ga::ega::rwdg(x, y);
            }
            static mvec3d gp(mvec3d const& x, mvec3d const& y) { return x * y; }
        };
        CHECK(transwedge::gpr_mismatches<mvec2d, 2, twdg_ega2d>() == 0);
        CHECK(transwedge::gpr_mismatches<mvec2d, 2, twdg_ega2d>(true) > 0);
        // identity metric: the complement in place of the dual changes nothing
        CHECK(transwedge::gpr_mismatches<mvec2d, 2, twdg_ega2d>(false, true) == 0);
        CHECK(transwedge::gpr_mismatches<mvec3d, 3, twdg_ega3d>() == 0);
        CHECK(transwedge::gpr_mismatches<mvec3d, 3, twdg_ega3d>(true) > 0);
        // identity metric: the complement in place of the dual changes nothing
        CHECK(transwedge::gpr_mismatches<mvec3d, 3, twdg_ega3d>(false, true) == 0);
    }
}
