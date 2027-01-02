// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include "ga/ga_sta.hpp"
#include "ga_test_tolerance.hpp" // value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::sta; // use specific operations of STA (Space-Time Algebra)

/////////////////////////////////////////////////////////////////////////////////////////
// closed-form motions from the spacetime-algebra literature (Doran & Lasenby,
// Geometric Algebra for Physicists; Hestenes), pinned on the library
//
// The books write g0 for the time direction (the library's g4), s_k = g_k g0 for the
// relative vectors (g14, g24, g34) and I = g0 g1 g2 g3 for the pseudoscalar, which is
// the NEGATIVE of the library's I_4ds = g1 g2 g3 g4. Their I B of a bivector B is the
// dual r_dual(B).
/////////////////////////////////////////////////////////////////////////////////////////

TEST_SUITE("STA literature: motion")
{
    // the largest coefficient magnitude: a componentwise zero test, since nrm_sq is
    // null-capable in a Minkowski metric
    inline value_t lit_cmax(mvec4ds const& M)
    {
        value_t r = 0.0;
        for (value_t const c : {M.c0, M.c1, M.c2, M.c3, M.c4, M.c5, M.c6, M.c7, M.c8,
                                M.c9, M.c10, M.c11, M.c12, M.c13, M.c14, M.c15})
            r = std::max<value_t>(r, std::abs(c));
        return r;
    }

    // a value type lifted into the full multivector, for the books' literal products
    template <typename A> inline mvec4ds lit_mv(A const& a) { return mvec4ds{a}; }

    // the books' pseudoscalar I = g0 g1 g2 g3, as the literal product
    inline mvec4ds lit_book_pseudoscalar()
    {
        return lit_mv(g4_4ds) * lit_mv(g1_4ds) * lit_mv(g2_4ds) * lit_mv(g3_4ds);
    }

    TEST_CASE("sta4ds: velocity addition, Doppler shift and aberration -- Doran & "
              "Lasenby (5.71)-(5.86)")
    {
        // Doran & Lasenby, Geometric Algebra for Physicists, sec. 5.3.1-5.3.2;
        // get_boost(g14, a) is their exp(a s1 / 2) (5.70).
        //
        // (5.71)-(5.75): two objects fly apart along g1, v1 = exp(a1 s1) g0 and
        // v2 = exp(-a2 s1) g0 (the corrected printing of (5.72)); each sees the other
        // at the relative velocity v1^v2 / v1.v2 = tanh(a1 + a2) s1, Einstein's
        // (u1 + u2) / (1 + u1 u2). Built once from the rotors and once from the speeds
        // (four_velocity); rapidity() returns a1 + a2.
        //
        // (5.76)-(5.79): an emitter receding along g1, v1 = cosh(a) g0 - sinh(a) g1,
        // a receiver at rest, a photon k = w2 (g0 + g1): 1 + z = v1.k / v2.k = e^a =
        // ((1 + b) / (1 - b))^(1/2), b = tanh(a).
        //
        // (5.81)-(5.86): a photon arriving at the angle th to the 1 axis, n = g0 -
        // cos(th) g1 - sin(th) g2, seen by an observer moving along g1 with the frame
        // e_k = R g_k rev(R): tan(th') = n.e2 / n.e1 (5.85) and
        // cos(th') = (cos(th) + b) / (1 + b cos(th)) (5.86), over 0.1 <= th <= 3.0.
        //
        // Measured with and without fused multiply-add: velocity addition at most
        // 2.2e-16 / 2.2e-16, Doppler 0 / 2.2e-16, aberration 2.8e-16 / 2.8e-16.
        //
        // FALSIFICATION: the uncorrected (5.72), both objects moving the same way,
        // misses the relative velocity by 0.63; an approaching emitter misses the
        // Doppler factor by 1.04; the observer moving the other way misses the
        // aberration by 0.92.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        // the relative velocity of a seen from b, a^b / a.b (5.73)
        auto rel_velocity = [](vec4ds const& a, vec4ds const& b) {
            return bivec4ds((1.0 / value_t(time_split(a, b))) * space_split(a, b));
        };

        // velocity addition
        value_t const a1 = 0.6, a2 = 0.45;
        value_t const u1 = std::tanh(a1), u2 = std::tanh(a2);
        bivec4ds const einstein = ((u1 + u2) / (1.0 + u1 * u2)) * g14_4ds; // (5.75)
        vec4ds const v1 = transform(g4_4ds, get_boost(g14_4ds, a1));       // (5.71)
        vec4ds const v2 = transform(g4_4ds, get_boost(g14_4ds, -a2));      // (5.72)
        vec4ds const w1 = four_velocity(vec3d{u1, 0.0, 0.0}, 1.0);
        vec4ds const w2 = four_velocity(vec3d{-u2, 0.0, 0.0}, 1.0);
        CHECK(lit_cmax(lit_mv(rel_velocity(v1, v2) - einstein)) < 3.0e-15);
        CHECK(lit_cmax(lit_mv(rel_velocity(w1, w2) - einstein)) < 3.0e-15);
        CHECK(std::abs(value_t(rapidity(v1, v2)) - (a1 + a2)) < 3.0e-15);

        // the Doppler shift
        value_t const a = 0.5, w2_freq = 1.7, b = std::tanh(a);
        vec4ds const k{w2_freq, 0.0, 0.0, w2_freq};                      // (5.77)
        vec4ds const v_emit = transform(g4_4ds, get_boost(g14_4ds, -a)); // (5.77)
        auto one_plus_z = [&k](vec4ds const& v_e) {
            return value_t(dot(v_e, k)) / value_t(dot(g4_4ds, k)); // (5.76)
        };
        CHECK(std::abs(one_plus_z(v_emit) - std::exp(a)) < 3.0e-15); // (5.78)
        CHECK(std::abs(one_plus_z(v_emit) - std::sqrt((1.0 + b) / (1.0 - b))) < 3.0e-15);

        // aberration, the largest miss over the angles of arrival
        auto aberration_miss = [&](mvec4ds_e const& R) {
            vec4ds const e1_obs = transform(g1_4ds, R), e2_obs = transform(g2_4ds, R);
            value_t r = 0.0;
            for (int j = 1; j <= 30; ++j) {
                value_t const th = 0.1 * j;
                vec4ds const n = g4_4ds - std::cos(th) * g1_4ds - std::sin(th) * g2_4ds;
                value_t const th_obs = std::atan2(value_t(dot(n, e2_obs)),
                                                  value_t(dot(n, e1_obs))); // (5.85)
                r = std::max<value_t>(
                    r, std::abs(std::cos(th_obs) -
                                (std::cos(th) + b) / (1.0 + b * std::cos(th))));
            }
            return r;
        };
        CHECK(aberration_miss(get_boost(g14_4ds, a)) < 3.0e-15); // (5.83)-(5.86)

        // FALSIFICATION
        vec4ds const v2_old = transform(g4_4ds, get_boost(g14_4ds, a2));
        CHECK(lit_cmax(lit_mv(rel_velocity(v1, v2_old) - einstein)) > 0.5);
        vec4ds const v_appr = transform(g4_4ds, get_boost(g14_4ds, a));
        CHECK(std::abs(one_plus_z(v_appr) - std::exp(a)) > 0.5);
        CHECK(aberration_miss(get_boost(g14_4ds, -a)) > 0.5);
    }

    TEST_CASE("sta4ds: a sphere seen by a moving observer stays a circle -- Doran & "
              "Lasenby (5.115)-(5.122)")
    {
        // Doran & Lasenby, Geometric Algebra for Physicists, sec. 5.4.3 (Terrell and
        // Penrose 1959). A sphere at rest in the g0 frame shows its edge as the circle of
        // relative unit vectors n_rel = sin(th)(cos(ph) s1 + sin(ph) s2) + cos(th) s3
        // (5.115); its photons arrive along the null vectors n = (1 - n_rel) g0 (5.116).
        // An observer moving along g1 with v = R g0 rev(R), R = exp(a s1 / 2) (5.117),
        // sees them along n' = rev(R) n R (5.118), at the outward relative directions
        //
        //     n'_rel = -(n' ^ g0) / (n' . g0)                                    (5.119)
        //
        // All of them make the same angle with c = s3 + sinh(a) cos(th) s1 (5.120):
        // c.n'_rel = cosh(a) cos(th) (5.121), so the edge is still a circle, of angular
        // radius th' with cos(th') = cosh(a) cos(th) / (1 + sinh(a)^2 cos(th)^2)^(1/2)
        // and tan(th') = tan(th) / cosh(a) (5.122). The dot of two relative vectors is
        // D&L's (5.38), gr0(c n'_rel); the library's dot(c, n'_rel) is its negative.
        //
        // Measured with and without fused multiply-add: (5.118) 4.4e-16 / 4.4e-16,
        // (5.119) 2.2e-16 / 3.3e-16, (5.121) 4.4e-16 / 4.4e-16 and its spread over ph
        // 3.3e-16 / 3.3e-16, (5.122) 2.2e-16 / 2.2e-16, its tangent form 1.7e-16 /
        // 1.7e-16, the two dots 0 / 0.
        //
        // FALSIFICATION: the sandwich on the other side, R n rev(R) (an observer moving
        // along -g1), misses (5.118) by 1.78 and spreads the angle to c by 0.59.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        value_t const th = 0.4, a = 0.8;
        value_t const b = std::tanh(a), ch = std::cosh(a), sh = std::sinh(a);
        auto const R = get_boost(g14_4ds, a);                       // (5.117)
        bivec4ds const c = g34_4ds + (sh * std::cos(th)) * g14_4ds; // (5.120)
        value_t const c_len = std::sqrt(value_t(gr0(c * c)));

        // the relative unit vectors an observer with the rotor R_obs sees
        auto seen = [](vec4ds const& n_ph, mvec4ds_e const& R_obs) {
            vec4ds const np = transform(n_ph, rev(R_obs)); // (5.118)
            return bivec4ds((-1.0 / value_t(time_split(np, g4_4ds))) *
                            space_split(np, g4_4ds)); // (5.119)
        };

        value_t r118 = 0.0, r119 = 0.0, r121 = 0.0, r122 = 0.0, r_dot = 0.0;
        value_t ang_lo = 2.0, ang_hi = -2.0, f_lo = 2.0, f_hi = -2.0, f118 = 0.0;
        for (int j = 0; j < 17; ++j) {
            value_t const ph = 0.37 * j;
            value_t const sc = std::sin(th) * std::cos(ph),
                          ss = std::sin(th) * std::sin(ph);
            bivec4ds const n_rel = sc * g14_4ds + ss * g24_4ds + std::cos(th) * g34_4ds;
            vec4ds const n =
                gr1((lit_mv(scalar4ds(1.0)) - lit_mv(n_rel)) * lit_mv(g4_4ds)); // (5.116)
            vec4ds const book118{value_t(-ch * (sc + b)), -ss, -std::cos(th),
                                 value_t(ch * (1.0 + b * sc))};
            r118 =
                std::max<value_t>(r118, lit_cmax(lit_mv(transform(n, rev(R)) - book118)));
            bivec4ds const book119 =
                (1.0 / (ch * (1.0 + b * sc))) *
                (ch * (sc + b) * g14_4ds + ss * g24_4ds + std::cos(th) * g34_4ds);
            bivec4ds const n_obs = seen(n, R);
            r119 = std::max<value_t>(r119, lit_cmax(lit_mv(n_obs - book119)));
            value_t const c_dot_n = value_t(gr0(c * n_obs)); // D&L's relative dot (5.38)
            r121 = std::max<value_t>(r121, std::abs(c_dot_n - ch * std::cos(th)));
            r_dot = std::max<value_t>(r_dot, std::abs(value_t(dot(c, n_obs)) + c_dot_n));
            ang_lo = std::min<value_t>(ang_lo, c_dot_n / c_len);
            ang_hi = std::max<value_t>(ang_hi, c_dot_n / c_len);
            r122 = std::max<value_t>(
                r122,
                std::abs(c_dot_n / c_len -
                         std::cos(th) * ch /
                             std::sqrt(1.0 + sh * sh * std::cos(th) * std::cos(th))));
            // FALSIFICATION: the other side of the sandwich
            f118 = std::max<value_t>(f118, lit_cmax(lit_mv(transform(n, R) - book118)));
            value_t const f_dot = value_t(gr0(c * seen(n, rev(R)))) / c_len;
            f_lo = std::min<value_t>(f_lo, f_dot);
            f_hi = std::max<value_t>(f_hi, f_dot);
        }
        value_t const th_obs = std::acos(ang_lo);
        CHECK(r118 < 5.0e-15);
        CHECK(r119 < 5.0e-15);
        CHECK(r121 < 5.0e-15);
        CHECK(ang_hi - ang_lo < 5.0e-15);
        CHECK(r122 < 5.0e-15);
        CHECK(std::abs(std::tan(th_obs) - std::tan(th) / ch) < 5.0e-15);
        CHECK(r_dot < 1.0e-15); // dot(c, n'_rel) == -gr0(c n'_rel)
        CHECK(f118 > 0.5);
        CHECK(f_hi - f_lo > 0.1);
    }

    TEST_CASE("sta4ds: Thomas precession of a Fermi-transported frame -- Doran & "
              "Lasenby (5.158) and (5.161)")
    {
        // Doran & Lasenby, Geometric Algebra for Physicists, sec. 5.5.2. A particle on
        // the circle x = t g0 + r (cos(w t) g1 + sin(w t) g2) (5.145), turning from g1
        // towards g2 at the speed r w = tanh(a), carries the frame e_k = R g_k rev(R)
        // with
        //
        //     R = exp(-w t I s3 / 2) exp(a s2 / 2) exp(cosh(a) w t I s3 / 2)     (5.158)
        //
        // in D&L's notation; with I s3 = -g12, exp(-th I s3 / 2) is get_rotor(g12, th).
        // Checked: its velocity R g0 rev(R) is (5.148); the frame is Fermi-transported,
        // 2 (dR/dtau) rev(R) = (dv/dtau) v (5.138), with d/dtau = cosh(a) d/dt and dR/dt
        // by a fourth-order central difference (step 1e-3); after one orbit, t = 2 pi /
        // w, e1 has turned within the rest frame through 2 pi (cosh(a) - 1) (5.161).
        //
        // The SENSE, which D&L leave out: the frame turns AGAINST the orbit, from e1(0)
        // towards -e2(0) -- the Thomas precession is retrograde. At r w = 0.6, where
        // cosh(a) = 1.25, the signed angle is -pi/2.
        //
        // Measured with and without fused multiply-add: (5.148) 2.2e-16 / 6.7e-16, the
        // Fermi condition 8.0e-13 / 6.7e-13 (the difference quotient's rounding), the
        // signed angle 3.3e-16 / 2.8e-16.
        //
        // FALSIFICATION: the Newtonian internal rate w in the place of cosh(a) w breaks
        // the Fermi condition by 0.037 (r w = 0.3) and 0.27 (r w = 0.6); the prograde
        // sense misses the angle by 2 theta, 0.61 and 3.14.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the finite-difference step and the "
                    "tolerances are placed in double's units");
            return;
        }
        value_t const w = 0.7; // the orbital rate in g0 time
        for (value_t const rw : {0.3, 0.6}) {
            CAPTURE(rw);
            value_t const a = std::atanh(rw), ch = std::cosh(a), sh = std::sinh(a);
            // (5.158), with the internal rate `rate` (cosh(a) w for Fermi transport)
            auto rotor = [&](value_t t, value_t rate) {
                return get_rotor(g12_4ds, w * t) * get_boost(g24_4ds, a) *
                       get_rotor(g12_4ds, -rate * t);
            };
            // the velocity (5.148) and its proper-time derivative
            auto v_book = [&](value_t t) {
                return ch * g4_4ds +
                       sh * (-std::sin(w * t) * g1_4ds + std::cos(w * t) * g2_4ds);
            };
            auto vdot_book = [&](value_t t) {
                return (ch * sh * w) *
                       (-std::cos(w * t) * g1_4ds - std::sin(w * t) * g2_4ds);
            };
            // 2 (dR/dtau) rev(R) - (dv/dtau) v, the Fermi residual (5.138)
            auto fermi_miss = [&](value_t t, value_t rate) {
                value_t const h = 1.0e-3;
                mvec4ds_e const dRdt =
                    (1.0 / (12.0 * h)) *
                    (rotor(t - 2.0 * h, rate) - 8.0 * rotor(t - h, rate) +
                     8.0 * rotor(t + h, rate) - rotor(t + 2.0 * h, rate));
                return lit_cmax((2.0 * ch) * lit_mv(dRdt) * lit_mv(rev(rotor(t, rate))) -
                                lit_mv(vdot_book(t)) * lit_mv(v_book(t)));
            };
            value_t r148 = 0.0, r138 = 0.0, f138 = 0.0;
            for (int j = 0; j < 8; ++j) {
                value_t const t = 0.3 + 1.1 * j;
                r148 = std::max<value_t>(
                    r148,
                    lit_cmax(lit_mv(transform(g4_4ds, rotor(t, ch * w)) - v_book(t))));
                r138 = std::max<value_t>(r138, fermi_miss(t, ch * w));
                f138 = std::max<value_t>(
                    f138, fermi_miss(t, w)); // FALSIFICATION: Newtonian rate
            }
            // the frame after one orbit, against the comoving frame at its start
            value_t const t_orbit = 2.0 * pi / w;
            vec4ds const e1_end = transform(g1_4ds, rotor(t_orbit, ch * w));
            vec4ds const e1_start = transform(g1_4ds, rotor(0.0, ch * w));
            vec4ds const e2_start = transform(g2_4ds, rotor(0.0, ch * w));
            // signed angle from e1(0) towards e2(0); e_k . e_k = -1 for the spatial frame
            value_t const ang = std::atan2(-value_t(dot(e1_end, e2_start)),
                                           -value_t(dot(e1_end, e1_start)));
            value_t const theta = 2.0 * pi * (ch - 1.0); // (5.161)
            CHECK(r148 < 1.0e-14);
            CHECK(r138 < 1.0e-11);
            CHECK(std::abs(ang + theta) < 5.0e-15); // retrograde
            CHECK(f138 > 0.01);
            CHECK(std::abs(ang - theta) > 0.5); // FALSIFICATION: prograde
        }
    }

    TEST_CASE("sta4ds: a charge in a constant field -- Doran & Lasenby (5.182)")
    {
        // Doran & Lasenby, Geometric Algebra for Physicists, sec. 5.5.4. The rotor
        // equation dR/dtau = (q / 2m) F R (lorentz_rotor_rate) integrates in a constant
        // field to R = exp(q F tau / 2m) R0 (5.176). With the invariant decomposition
        // F = al F^ + be I F^, F^ F^ = 1 (5.177)-(5.178) -- the library's boost_part(F)
        // and rot_part(F), D&L's I F^ the dual r_dual(F^) -- the world line is
        //
        //     x - x0 = (exp(k al F^ tau) - 1) / (k al) F^.v0
        //            - (exp(k be I F^ tau) - 1) / (k be) (I F^).v0 ,   k = q / m  (5.182)
        //
        // and in library terms, with no I and no orientation to choose,
        //
        //     x - x0 = sum over G in {boost_part(F), rot_part(F)} of
        //              (exp(k G tau) - 1) gr1(G v0) / (k <G G>_0) .
        //
        // Both are pinned against an RK4 integration (rk4_step) of the rotor equation and
        // dx/dtau = R g0 rev(R), for a field with E.b != 0 (both parts present) and a
        // generic start. Measured with and without fused multiply-add: the two closed
        // forms agree to 8.9e-16 / 1.8e-15; the RK4 error falls from 5.3e-9 to 3.3e-10,
        // by 15.99 / 15.99, when the step halves (N = 40 -> 80), and is 4.4e-15 /
        // 3.1e-15 at N = 1000.
        //
        // FALSIFICATION: the second term of (5.182) with a plus misses by 2.09.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the convergence order and the "
                    "tolerances need double's resolution");
            return;
        }
        value_t const q = 0.8, m = 1.3, k = q / m, tau = 2.5;
        bivec4ds const F{0.4, -0.3, 0.5, 0.2, 0.6, -0.35};
        mvec4ds_e const R0 = exp(bivec4ds{0.2, -0.15, 0.1, 0.25, -0.1, 0.3});
        vec4ds const v0 = transform(g4_4ds, R0);
        mvec4ds const one = lit_mv(scalar4ds(1.0));

        // (5.177)-(5.178)
        bivec4ds const Fb = boost_part(F), Fr = rot_part(F);
        value_t const al = std::sqrt(value_t(gr0(Fb * Fb)));
        bivec4ds const Fh = (1.0 / al) * Fb;
        bivec4ds const IFh = gr2(lit_book_pseudoscalar() * lit_mv(Fh)); // D&L's I F^
        value_t const be = -value_t(gr0(IFh * Fr));                     // (I F^)^2 = -1
        CHECK(lit_cmax(lit_mv(IFh - r_dual(Fh))) < 1.0e-15);
        CHECK(lit_cmax(lit_mv(F - (al * Fh + be * IFh))) < 3.0e-15);

        // (5.182); sign2 = -1 is the falsifier
        auto x_book = [&](value_t sign2) {
            mvec4ds const t1 =
                (1.0 / (k * al)) *
                ((lit_mv(exp((k * al * tau) * Fh)) - one) * lit_mv(gr1(Fh * v0)));
            mvec4ds const t2 =
                (1.0 / (k * be)) *
                ((lit_mv(exp((k * be * tau) * IFh)) - one) * lit_mv(gr1(IFh * v0)));
            return gr1(t1 - sign2 * t2);
        };
        vec4ds x_lib{};
        for (bivec4ds const& G : {Fb, Fr}) {
            x_lib =
                x_lib + gr1((1.0 / (k * value_t(gr0(G * G)))) *
                            ((lit_mv(exp((k * tau) * G)) - one) * lit_mv(gr1(G * v0))));
        }

        // RK4 on the 12-component state (rotor: 8, world line: 4), x0 = 0
        auto x_rk4 = [&](int nsteps) {
            value_t const dtau = tau / nsteps;
            std::array<value_t, 12> u_mem{R0.c0, R0.c1, R0.c2, R0.c3, R0.c4, R0.c5,
                                          R0.c6, R0.c7, 0.0,   0.0,   0.0,   0.0};
            std::array<value_t, 12> rhs_mem{};
            std::array<value_t, 24> uh_mem{};
            auto uv = mdspan<value_t, dextents<size_t, 1>>(u_mem.data(), 12);
            auto uh = mdspan<value_t, dextents<size_t, 2>>(uh_mem.data(), 2, 12);
            auto rhs = mdspan<value_t const, dextents<size_t, 1>>(rhs_mem.data(), 12);
            for (int n = 0; n < nsteps; ++n) {
                for (size_t rk = 1; rk <= 4; ++rk) {
                    mvec4ds_e const R{u_mem[0], u_mem[1], u_mem[2], u_mem[3],
                                      u_mem[4], u_mem[5], u_mem[6], u_mem[7]};
                    mvec4ds_e const dR = lorentz_rotor_rate(F, R, q, m);
                    vec4ds const u = transform(g4_4ds, R);
                    rhs_mem = {dR.c0, dR.c1, dR.c2, dR.c3, dR.c4, dR.c5,
                               dR.c6, dR.c7, u.x,   u.y,   u.z,   u.w};
                    rk4_step(uv, uh, rhs, dtau, rk);
                }
            }
            return vec4ds{u_mem[8], u_mem[9], u_mem[10], u_mem[11]};
        };
        CHECK(lit_cmax(lit_mv(x_book(1.0) - x_lib)) < 2.0e-14);
        value_t const e40 = lit_cmax(lit_mv(x_rk4(40) - x_lib));
        value_t const e80 = lit_cmax(lit_mv(x_rk4(80) - x_lib));
        CHECK(e40 / e80 > 14.0);
        CHECK(e40 / e80 < 18.0);
        CHECK(lit_cmax(lit_mv(x_rk4(1000) - x_lib)) < 5.0e-14);
        CHECK(lit_cmax(lit_mv(x_book(-1.0) - x_lib)) > 1.0); // FALSIFICATION
    }

    TEST_CASE("sta4ds: a charge in a null field -- Doran & Lasenby Ex. 5.4")
    {
        // Doran & Lasenby, Geometric Algebra for Physicists, Ex. 5.4. In a null field,
        // F F = 0, the rotor exp(q F tau / 2m) R0 is (1 + (q tau / 2m) F) R0, and the
        // velocity is the polynomial
        //
        //     v = v0 + tau (q / m) F.v0 - tau^2 (q^2 / 4m^2) F v0 F .
        //
        // The book's field F = s1 + I s2 is g14 + r_dual(g24) here. A charge starting at
        // rest moves in the g1 g3 plane, as the exercise's sketch asks. The library's
        // exp of a null bivector and its sandwich give the polynomial to 1.8e-15 /
        // 8.9e-16 with and without fused multiply-add, for a generic start and for the
        // start at rest.
        //
        // FALSIFICATION: without the tau^2 term the velocity misses by 2.08.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        value_t const q = 0.9, m = 1.2, k = q / m;
        bivec4ds const F = g14_4ds + r_dual(g24_4ds); // s1 + I s2
        CHECK(lit_cmax(lit_mv(F) - lit_mv(g14_4ds) -
                       lit_book_pseudoscalar() * lit_mv(g24_4ds)) == 0.0);
        CHECK(lit_cmax(lit_mv(F * F)) == 0.0);
        value_t r_poly = 0.0, f_poly = 0.0, r_plane = 0.0;
        for (bool const at_rest : {false, true}) {
            mvec4ds_e const R0 = at_rest
                                     ? mvec4ds_e(scalar4ds(1.0))
                                     : exp(bivec4ds{0.3, -0.2, 0.15, 0.1, 0.25, -0.2});
            vec4ds const v0 = transform(g4_4ds, R0);
            vec4ds const Fv0F = gr1(lit_mv(F) * lit_mv(v0) * lit_mv(F));
            for (value_t const t : {0.3, 1.1, 2.5}) {
                vec4ds const v = transform(g4_4ds, exp((0.5 * k * t) * F) * R0);
                vec4ds const linear = v0 + (t * k) * gr1(F * v0);
                vec4ds const poly = linear - (0.25 * t * t * k * k) * Fv0F;
                r_poly = std::max<value_t>(r_poly, lit_cmax(lit_mv(v - poly)));
                f_poly = std::max<value_t>(f_poly, lit_cmax(lit_mv(v - linear)));
                if (at_rest) r_plane = std::max<value_t>(r_plane, std::abs(v.y));
            }
        }
        CHECK(r_poly < 2.0e-14);
        CHECK(r_plane < 1.0e-15);
        CHECK(f_poly > 1.0); // FALSIFICATION
    }

    TEST_CASE(
        "sta4ds: a charge in a Coulomb field -- Doran & Lasenby (5.195) and (5.204)")
    {
        // Doran & Lasenby, Geometric Algebra for Physicists, sec. 5.5.5, in units with
        // 4 pi eps0 = c = 1. A charge q in the field F = Q x / r^3 of a fixed charge Q
        // (5.183), x = x ^ g0, starts at x0 = r0 g1 with v0 = cosh(a0) g0 + sinh(a0) g2
        // (5.201). With l = m r0 sinh(a0), kappa = q Q / l (5.191) and the orbit angle
        // th, the rotor and the bound orbit are closed forms in th:
        //
        //     R = exp(-I s3 th / 2) exp(A th / 2) R0 ,   A = kappa s1 + I s3   (5.195)
        //     l |A|^2 / r = -kappa E + m (kappa cosh(a0) + sinh(a0)) cos(|A| th) (5.204)
        //
        // with |A| = (1 - kappa^2)^(1/2) (5.200), the energy E = m v.g0 + q Q / r (5.184)
        // and l = m r^2 dth/dtau conserved; exp(-I s3 th / 2) is get_rotor(g12, th). The
        // coefficient of the cosine is (5.203)'s root (E^2 - m^2 |A|^2)^(1/2), signed:
        // negative here, where the start is the apoapsis. cos(|A| th) is the precession:
        // the perihelion advances by 2 pi (1 / |A| - 1) per orbit.
        //
        // Pinned against an RK4 integration (rk4_step) of lorentz_rotor_rate in the
        // position-dependent field over one radial period, th up to 2 pi / |A|; the
        // largest miss over the run falls by the order, 16, when the step halves.
        // Measured at dtau = 0.01, the same with and without fused multiply-add: rotor
        // 1.1e-9, orbit 1.8e-9, energy 2.7e-10, angular momentum 3.4e-11; from dtau =
        // 0.02 they fall by 16.0, 16.4, 15.3 and 16.4.
        //
        // FALSIFICATION: the rotor without its first factor misses by 1.85; the orbit
        // without the precession, cos(th), by 0.136.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the convergence order and the "
                    "tolerances need double's resolution");
            return;
        }
        value_t const m = 1.0, q = 1.0, qQ = -0.25, r0 = 1.0, sh0 = 0.45;
        value_t const a0 = std::asinh(sh0), ch0 = std::cosh(a0);
        value_t const l_mom = m * r0 * sh0;                 // l = m r0 sinh(a0)
        value_t const kap = qQ / l_mom;                     // (5.191)
        value_t const A_len = std::sqrt(1.0 - kap * kap);   // (5.200)
        value_t const En = m * ch0 + qQ / r0;               // (5.184)
        value_t const cos_coeff = m * (kap * ch0 + sh0);    // (5.203), signed
        bivec4ds const A = kap * g14_4ds + r_dual(g34_4ds); // (5.196): kappa s1 + I s3
        mvec4ds_e const R0 = get_boost(g24_4ds, a0);        // (5.201)
        CHECK(lit_cmax(lit_mv(r_dual(g34_4ds)) -
                       lit_book_pseudoscalar() * lit_mv(g34_4ds)) == 0.0);
        CHECK(std::abs(cos_coeff * cos_coeff - (En * En - m * m * A_len * A_len)) <
              1.0e-15); // (5.203)

        struct misses {
            value_t rotor, orbit, energy, ang_mom, f_rotor, f_orbit;
        };
        auto run = [&](value_t dtau) {
            std::array<value_t, 12> u_mem{R0.c0, R0.c1, R0.c2, R0.c3, R0.c4, R0.c5,
                                          R0.c6, R0.c7, r0,    0.0,   0.0,   0.0};
            std::array<value_t, 12> rhs_mem{};
            std::array<value_t, 24> uh_mem{};
            auto uv = mdspan<value_t, dextents<size_t, 1>>(u_mem.data(), 12);
            auto uh = mdspan<value_t, dextents<size_t, 2>>(uh_mem.data(), 2, 12);
            auto rhs = mdspan<value_t const, dextents<size_t, 1>>(rhs_mem.data(), 12);
            auto rotor_of = [&u_mem]() {
                return mvec4ds_e{u_mem[0], u_mem[1], u_mem[2], u_mem[3],
                                 u_mem[4], u_mem[5], u_mem[6], u_mem[7]};
            };
            misses res{};
            value_t th = 0.0; // the orbit angle, continued past pi
            while (th < 2.0 * pi / A_len) {
                for (size_t rk = 1; rk <= 4; ++rk) {
                    mvec4ds_e const R = rotor_of();
                    vec4ds const x{u_mem[8], u_mem[9], u_mem[10], u_mem[11]};
                    value_t const r = std::sqrt(x.x * x.x + x.y * x.y + x.z * x.z);
                    bivec4ds const Fx =
                        (qQ / (q * r * r * r)) * space_split(x, g4_4ds); // (5.183)
                    mvec4ds_e const dR = lorentz_rotor_rate(Fx, R, q, m);
                    vec4ds const u = transform(g4_4ds, R);
                    rhs_mem = {dR.c0, dR.c1, dR.c2, dR.c3, dR.c4, dR.c5,
                               dR.c6, dR.c7, u.x,   u.y,   u.z,   u.w};
                    rk4_step(uv, uh, rhs, dtau, rk);
                }
                mvec4ds_e const R = rotor_of();
                vec4ds const x{u_mem[8], u_mem[9], u_mem[10], u_mem[11]};
                value_t const r = std::sqrt(x.x * x.x + x.y * x.y + x.z * x.z);
                th += std::remainder(std::atan2(x.y, x.x) - th, 2.0 * pi);
                vec4ds const v = transform(g4_4ds, R);
                mvec4ds_e const turn = get_rotor(g12_4ds, th);
                mvec4ds_e const precess = exp((0.5 * th) * A);
                res.rotor = std::max<value_t>(res.rotor,
                                              lit_cmax(lit_mv(R - turn * precess * R0)));
                res.f_rotor =
                    std::max<value_t>(res.f_rotor, lit_cmax(lit_mv(R - precess * R0)));
                value_t const lhs = l_mom * A_len * A_len / r;
                res.orbit = std::max<value_t>(
                    res.orbit,
                    std::abs(lhs - (-kap * En + cos_coeff * std::cos(A_len * th))));
                res.f_orbit = std::max<value_t>(
                    res.f_orbit, std::abs(lhs - (-kap * En + cos_coeff * std::cos(th))));
                res.energy =
                    std::max<value_t>(res.energy, std::abs(m * v.w + qQ / r - En));
                res.ang_mom = std::max<value_t>(
                    res.ang_mom, std::abs(m * (x.x * v.y - x.y * v.x) - l_mom));
            }
            return res;
        };
        misses const coarse = run(0.02), fine = run(0.01);
        CHECK(coarse.rotor / fine.rotor > 14.0);
        CHECK(coarse.rotor / fine.rotor < 18.0);
        CHECK(coarse.orbit / fine.orbit > 14.0);
        CHECK(coarse.orbit / fine.orbit < 18.0);
        CHECK(fine.rotor < 1.5e-8);
        CHECK(fine.orbit < 2.0e-8);
        CHECK(fine.energy < 3.0e-9);
        CHECK(fine.ang_mom < 4.0e-10);
        CHECK(fine.f_rotor > 1.0); // FALSIFICATION
        CHECK(fine.f_orbit > 0.1); // FALSIFICATION
    }

    TEST_CASE("sta4ds: Hestenes' canonical form of the field bivector is the invariant "
              "decomposition")
    {
        // Hestenes, A Unified Language for Mathematics and Physics (1986), (3.10) and
        // (3.15)-(3.20): with the pseudoscalar i = g0 g1 g2 g3 (= -I_4ds), the field
        // F = E + i B has F F = F.F + F^F with F.F = E^2 - B^2 and F^F = 2 E.B i, and
        // takes the canonical form
        //
        //     F = f exp(i phi) ,   f^2 = [(F.F)^2 + |F^F|^2]^(1/2) ,
        //     exp(2 i phi) = F F / f^2 ,   f = F exp(-i phi) ,
        //
        // f a timelike (boost) bivector. The library's invariant decomposition is this
        // form: boost_part(F) = f cos(phi), rot_part(F) = (i f) sin(phi), where i f is
        // r_dual(f); exp(PScalar4ds(-phi)) is exp(i phi). phi is taken from E and B
        // alone, so the sign of i matters.
        //
        // The same parts by Hestenes & Sobczyk, Clifford Algebra to Geometric Calculus
        // (1984), sec. 3-4, as printed, with the library's nrm_sq for |X|^2 (which is
        // -<F F>_0 for F and (F^F)^2 = -(2 E.B)^2 for F^F):
        //
        //     lambda_k = F_k^2 = (-|F|^2 +- (|F|^4 - |F^F|^2)^(1/2)) / 2      (3-4.16)
        //     F_k = F (1 + F^F / (2 lambda_k))^-1                             (3-4.17)
        //
        // Three fields: E.B < 0, E.B > 0, and E^2 ~ B^2 (phi near pi/4). Measured with
        // and without fused multiply-add: at most 2.2e-16 / 2.2e-16 for every identity.
        //
        // FALSIFICATION: exp(-i phi) built with the library's I_4ds in the place of i
        // misses boost_part by 0.33 or more; |F^F|^2 in (3-4.16) read as the positive
        // magnitude (2 E.B)^2 misses it by 4.6e-5 (E^2 ~ B^2) to 0.36.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the tolerances are placed in double's "
                    "units");
            return;
        }
        mvec4ds const i_h = lit_book_pseudoscalar();
        mvec4ds const one = lit_mv(scalar4ds(1.0));
        CHECK(lit_cmax(i_h + lit_mv(I_4ds)) == 0.0);
        value_t r_sq = 0.0, r_f = 0.0, r_boost = 0.0, r_rot = 0.0, r_dual_f = 0.0,
                r_exp = 0.0, r_hs = 0.0, f_boost = 2.0, f_hs = 2.0;
        for (auto const& [E, B] :
             {std::pair{vec3d{0.3, -0.5, 0.2}, vec3d{0.4, 0.1, -0.6}},
              std::pair{vec3d{0.7, 0.2, -0.1}, vec3d{0.3, 0.4, 0.2}},
              std::pair{vec3d{0.1, 0.6, 0.3}, vec3d{-0.2, 0.5, 0.4}}}) {
            bivec4ds const F = faraday_bivector(E, B, 1.0); // (3.10)
            value_t const ff = E.x * E.x + E.y * E.y + E.z * E.z -
                               (B.x * B.x + B.y * B.y + B.z * B.z);       // F.F
            value_t const fw = 2.0 * (E.x * B.x + E.y * B.y + E.z * B.z); // F^F / i
            r_sq = std::max<value_t>(r_sq, lit_cmax(lit_mv(F * F) - ff * one - fw * i_h));
            value_t const f_sq = std::sqrt(ff * ff + fw * fw); // (3.16)
            value_t const phi = 0.5 * std::atan2(fw, ff);      // (3.17)
            bivec4ds const f =
                gr2(lit_mv(F) * (std::cos(phi) * one - std::sin(phi) * i_h)); // (3.20)
            // f is timelike and simple, of square f^2
            r_f = std::max<value_t>(r_f, lit_cmax(lit_mv(f * f) - f_sq * one));
            r_boost = std::max<value_t>(
                r_boost, lit_cmax(lit_mv(boost_part(F) - std::cos(phi) * f)));
            bivec4ds const i_f = gr2(i_h * lit_mv(f));
            r_rot = std::max<value_t>(
                r_rot, lit_cmax(lit_mv(rot_part(F) - std::sin(phi) * i_f)));
            r_dual_f = std::max<value_t>(r_dual_f, lit_cmax(lit_mv(i_f - r_dual(f))));
            r_exp = std::max<value_t>(r_exp, lit_cmax(lit_mv(exp(pscalar4ds(-phi))) -
                                                      std::cos(phi) * one -
                                                      std::sin(phi) * i_h));
            // FALSIFICATION: the library's I_4ds in the place of Hestenes' i
            bivec4ds const f_wrong =
                gr2(lit_mv(F) * (std::cos(phi) * one - std::sin(phi) * lit_mv(I_4ds)));
            f_boost = std::min<value_t>(
                f_boost, lit_cmax(lit_mv(boost_part(F) - std::cos(phi) * f_wrong)));

            // Hestenes & Sobczyk (3-4.16)-(3-4.17)
            pscalar4ds const W = wdg(F, F);
            value_t const nF = value_t(nrm_sq(F)), nW = value_t(nrm_sq(W));
            auto hs_part = [&](value_t lambda) { // (3-4.17)
                mvec4ds_e const d =
                    mvec4ds_e(scalar4ds(1.0)) + mvec4ds_e((0.5 / lambda) * W);
                return gr2(lit_mv(F) * lit_mv(inv(d)));
            };
            value_t const lam_p = 0.5 * (-nF + std::sqrt(nF * nF - nW)); // (3-4.16)
            value_t const lam_m = 0.5 * (-nF - std::sqrt(nF * nF - nW));
            r_hs =
                std::max<value_t>(r_hs, lit_cmax(lit_mv(hs_part(lam_p) - boost_part(F))));
            r_hs =
                std::max<value_t>(r_hs, lit_cmax(lit_mv(hs_part(lam_m) - rot_part(F))));
            r_hs = std::max<value_t>(
                r_hs, std::abs(value_t(gr0(boost_part(F) * boost_part(F))) - lam_p));
            r_hs = std::max<value_t>(
                r_hs, std::abs(value_t(gr0(rot_part(F) * rot_part(F))) - lam_m));
            // FALSIFICATION: |F^F|^2 as the positive magnitude fw^2
            value_t const lam_euc = 0.5 * (-nF + std::sqrt(std::abs(nF * nF - fw * fw)));
            f_hs = std::min<value_t>(f_hs,
                                     lit_cmax(lit_mv(hs_part(lam_euc) - boost_part(F))));
        }
        CHECK(r_sq < 3.0e-15);
        CHECK(r_f < 3.0e-15);
        CHECK(r_boost < 3.0e-15);
        CHECK(r_rot < 3.0e-15);
        CHECK(r_dual_f < 3.0e-15);
        CHECK(r_exp < 3.0e-15);
        CHECK(r_hs < 3.0e-15);
        CHECK(f_boost > 0.1);
        CHECK(f_hs > 1.0e-6);
    }
}
