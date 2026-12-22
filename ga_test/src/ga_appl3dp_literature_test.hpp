// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm> // std::max
#include <array>
#include <cmath>
#include <utility> // std::pair
#include <vector>

#include "ga/ga_ega.hpp"
#include "ga/ga_pga.hpp"

#include "ga_test_tolerance.hpp" // value_t_is_double

using namespace hd::ga;      // use ga types, constants, etc.
using namespace hd::ga::ega; // use specific operations of EGA (Euclidean GA)
using namespace hd::ga::pga; // use specific operations of PGA (Projective GA)

/////////////////////////////////////////////////////////////////////////////////////////
// closed-form rigid-body motions and impacts from the literature (Hestenes, New
// Foundations for Classical Mechanics; Doran & Lasenby), pinned on the library
/////////////////////////////////////////////////////////////////////////////////////////

namespace lit_rigid3dp {

// A torque-free body with principal moments (i1, i2, i3) about its centre of mass,
// released with its axes along the world's and body rates w0: per step the world
// images of the body axes and the body rates (the world angular velocity projected on
// them), and the angular momentum about the centre of mass (the bulk of the momentum).
struct free_body_run {
    std::vector<std::array<vec3d, 3>> axes;
    std::vector<vec3d> w_body;
    bivec3d l;
};

inline free_body_run run_free_body(value_t i1, value_t i2, value_t i3, vec3d const& w0,
                                   value_t dt, int nsteps)
{
    dynamic_system3dp sys;
    sys.set_gravity(vec3dp{});
    sys.add_frame(static_frame3dp("W"));
    sys.add_body(static_frame3dp("B"), make_body_from_inertia(2.0, i1, i2, i3),
                 kin_state3dp{.omega = vec3dp{w0.x, w0.y, w0.z, 0.0}});
    size_t const b = sys.index_of("B");
    bivec3dp const P = sys.momentum_world(b);
    free_body_run r;
    r.l = bivec3d{P.mx, P.my, P.mz};
    for (int n = 0; n <= nsteps; ++n) {
        if (n > 0) sys.step(dt);
        auto const M = sys.get_pos_trafo(b, 0);
        std::array<vec3d, 3> ax;
        std::array<vec3dp, 3> const ek{e1_3dp, e2_3dp, e3_3dp};
        for (size_t k = 0; k < 3; ++k) {
            vec3dp const f = move3dp(ek[k], M);
            ax[k] = vec3d{f.x, f.y, f.z};
        }
        twist3dp const V = sys.twist_world(b);
        vec3d const w{V.vx, V.vy, V.vz};
        r.w_body.push_back(vec3d{value_t(dot(w, ax[0])), value_t(dot(w, ax[1])),
                                 value_t(dot(w, ax[2]))});
        r.axes.push_back(ax);
    }
    return r;
}

// A homogeneous ball (mass m, radius a, moment alpha m a^2) at the world origin with
// centre velocity v and angular velocity w meets a fixed point at its surface point
// c_b (body frame = world frame at this instant): the coincidence loop there is
// switched on with restitution e. Returns the centre's velocity and the angular
// velocity after the impact, and the kinetic energy before and after.
struct ball_state {
    vec3d v;
    vec3d w;
    value_t K0;
    value_t K1;
};

inline ball_state ball_impact(value_t m, value_t a, value_t alpha, vec3d const& v,
                              vec3d const& w, vec3dp const& c_b, value_t e)
{
    value_t const I = alpha * m * a * a;
    closed_loop_system3dp cl;
    cl.system().set_gravity(vec3dp{});
    cl.add_frame(static_frame3dp("W"));
    cl.add_body(static_frame3dp("ball"), make_body_from_inertia(m, I, I, I),
                kin_state3dp{.vel = vec3dp{v.x, v.y, v.z, 0.0},
                             .omega = vec3dp{w.x, w.y, w.z, 0.0}});
    size_t const ball = cl.index_of("ball");
    size_t const c = cl.add_loop_constraint(
        loop_constraint3dp{ball, c_b, cl.index_of("W"), c_b, constraint3dp::coincidence});
    cl.set_loop_active(c, false);
    ball_state s;
    s.K0 = cl.system().total_energy();
    cl.activate_loop_with_impact(c, e);
    s.K1 = cl.system().total_energy();
    twist3dp const V = cl.system().twist_world(ball);
    vec3dp const vc = cl.system().point_velocity(O_3dp, ball);
    s.v = vec3d{vc.x, vc.y, vc.z};
    s.w = vec3d{V.vx, V.vy, V.vz};
    return s;
}

} // namespace lit_rigid3dp

TEST_SUITE("PGA3DP literature: rigid bodies and impacts")
{

    TEST_CASE("pga3dp: the torque-free symmetric top in closed form -- Doran & Lasenby "
              "(3.162)")
    {
        // Doran & Lasenby, Geometric Algebra for Physicists, (3.162): a torque-free
        // symmetric body (i1 = i2) released with its axes along the world's turns as
        //
        //     R(t) = exp(-1/2 Omega_l t) R0 exp(-1/2 Omega_r t),
        //     Omega_l = L / i1,   Omega_r = w3 (i1 - i3) / i1 e12,
        //
        // (e12 the dual of e3, the book's I e3), L the angular-momentum bivector (the
        // bulk of the library's momentum), w3 the constant body rate about the symmetry
        // axis, R0 = 1: a precession of the axis about L on the left, a spin about the
        // body axis on the right. The book's rotor is the library's (rotate(x, R) =
        // R x rev(R)), so the formula is used as printed. The library's free body
        // (dynamic_system3dp, RK4 on the group) is compared on all three body axes over
        // 3 s, an oblate and a prolate top; the error falls by 16 when dt halves (RK4),
        // measured 6.1e-12 -> 3.8e-13 (oblate) and 5.5e-12 -> 3.4e-13 (prolate), the
        // same with and without fused multiply-add.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the residuals are placed in double's "
                    "units");
            return;
        }
        using namespace lit_rigid3dp;
        auto axes_closed_form = [](value_t t, bivec3d const& Lb, value_t i1, value_t i3,
                                   value_t w3, bool swapped) {
            bivec3d const Om_l = (1.0 / i1) * Lb;
            bivec3d const Om_r = (w3 * (i1 - i3) / i1) * bivec3d{0.0, 0.0, 1.0};
            mvec3d_e const Rl = exp(-0.5 * t * Om_l);
            mvec3d_e const Rr = exp(-0.5 * t * Om_r);
            mvec3d_e const R = swapped ? Rr * Rl : Rl * Rr;
            return std::array<vec3d, 3>{rotate(e1_3d, R), rotate(e2_3d, R),
                                        rotate(e3_3d, R)};
        };
        vec3d const w0{0.4, -0.3, 5.0};
        value_t const T = 3.0;
        for (auto const& [i1, i3] : {std::pair{0.7, 1.1}, std::pair{1.1, 0.7}}) {
            CAPTURE(i1);
            CAPTURE(i3);
            value_t err[2] = {0.0, 0.0};
            value_t err_swapped = 0.0;
            for (int pass = 0; pass < 2; ++pass) {
                value_t const dt = (pass == 0) ? 2.0e-3 : 1.0e-3;
                int const nsteps = int(std::round(T / dt));
                free_body_run const run = run_free_body(i1, i1, i3, w0, dt, nsteps);
                for (size_t n = 0; n < run.axes.size(); ++n) {
                    value_t const t = value_t(n) * dt;
                    auto const cf = axes_closed_form(t, run.l, i1, i3, w0.z, false);
                    auto const sw = axes_closed_form(t, run.l, i1, i3, w0.z, true);
                    for (size_t k = 0; k < 3; ++k) {
                        err[pass] = std::max(err[pass],
                                             value_t(nrm(vec3d(cf[k] - run.axes[n][k]))));
                        err_swapped = std::max(
                            err_swapped, value_t(nrm(vec3d(sw[k] - run.axes[n][k]))));
                    }
                }
            }
            CHECK(err[1] < 5.0e-12);
            CHECK(err[0] / err[1] > 14.0); // fourth order: 16
            CHECK(err[0] / err[1] < 18.0);
            // FALSIFICATION: the two sides swapped, exp(-1/2 Omega_r t) exp(-1/2 Omega_l
            // t), misses by 0.25 (oblate) and 0.51 (prolate)
            CHECK(err_swapped > 0.1);
        }
    }

    TEST_CASE("pga3dp: Euler's equations hold on the body rates -- Doran & Lasenby "
              "(3.146)")
    {
        // Doran & Lasenby (3.146): in the body frame of the principal axes
        //
        //     i1 dw1/dt - w2 w3 (i2 - i3) = 0   (and cyclically),
        //
        // here for an asymmetric body (0.7, 1.0, 1.4) over 3 s. The body rates are the
        // world angular velocity of the library's free body projected on its axes; their
        // derivative is a central difference of the steps. The residual is that
        // difference's error, O(dt^2): measured 3.2e-8 against terms of size 0.45, with
        // and without fused multiply-add. The magnitudes (3.149) |L|^2 = sum i_k^2 w_k^2
        // and the kinetic energy (3.150) sum i_k w_k^2 / 2 stay at their initial values,
        // measured at most 9.1e-15 and 3.6e-15.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the residuals are placed in double's "
                    "units");
            return;
        }
        using namespace lit_rigid3dp;
        value_t const i1 = 0.7, i2 = 1.0, i3 = 1.4, dt = 1.0e-3;
        free_body_run const run =
            run_free_body(i1, i2, i3, vec3d{0.6, -0.4, 0.9}, dt, 3000);
        auto const& w0 = run.w_body.front();
        value_t const LL0 =
            i1 * i1 * w0.x * w0.x + i2 * i2 * w0.y * w0.y + i3 * i3 * w0.z * w0.z;
        value_t const K0 = 0.5 * (i1 * w0.x * w0.x + i2 * w0.y * w0.y + i3 * w0.z * w0.z);
        value_t res = 0.0, res_flipped = 0.0, dLL = 0.0, dT = 0.0;
        for (size_t n = 1; n + 1 < run.w_body.size(); ++n) {
            vec3d const& w = run.w_body[n];
            vec3d const wd = (0.5 / dt) * (run.w_body[n + 1] - run.w_body[n - 1]);
            res = std::max({res, std::abs(i1 * wd.x - w.y * w.z * (i2 - i3)),
                            std::abs(i2 * wd.y - w.z * w.x * (i3 - i1)),
                            std::abs(i3 * wd.z - w.x * w.y * (i1 - i2))});
            // the gyroscopic term with the opposite sign
            res_flipped =
                std::max(res_flipped, std::abs(i1 * wd.x + w.y * w.z * (i2 - i3)));
            dLL = std::max(dLL, std::abs(i1 * i1 * w.x * w.x + i2 * i2 * w.y * w.y +
                                         i3 * i3 * w.z * w.z - LL0));
            dT = std::max(dT, std::abs(value_t(0.5) * (i1 * w.x * w.x + i2 * w.y * w.y +
                                                       i3 * w.z * w.z) -
                                       K0));
        }
        CHECK(res < 5.0e-7);
        CHECK(dLL < 1.0e-13);
        CHECK(dT < 1.0e-13);
        // FALSIFICATION: the gyroscopic term's sign flipped misses by 0.48
        CHECK(res_flipped > 0.1);
    }

    TEST_CASE("pga3dp: the heavy symmetric top's steady precession on both roots -- "
              "Hestenes NFCM (7-3.48)")
    {
        // Hestenes, New Foundations for Classical Mechanics, (7-3.48): a heavy
        // symmetric top on a fixed point, its axis e at the angle theta from the
        // vertical, precesses steadily about the vertical when
        //
        //     w2 = [I3 w'.e +- sqrt(I3^2 (w'.e)^2 + 4 I^2 G.e)] / (2 I G^.e),
        //     G = (r m g / I) G^,   G^ = -e3 (gravity down),
        //
        // I the transverse moment about the fixed point, I3 the axial one, w' the body's
        // angular velocity (here, not the body-frame one of (7-1.8)) and w3 = w'.e its
        // rate about e. The rate about the upward vertical is -w2, i.e. the classical I
        // cos(theta) W^2 - I3 w3 W + m g r = 0, with a slow and a fast root. The
        // library's top is a body on a spherical joint started on each root; over 2 s its
        // axis stays at theta (nutation) and its azimuth advances as W t (phase). Both
        // residuals fall at least fourth order when dt halves, so neither is a model
        // error: measured from dt = 2e-3 to 1e-3 nutation 3.2e-7 -> 9.8e-9 (slow)
        // and 6.8e-7 -> 3.8e-8 (fast), phase 1.4e-5 -> 9.0e-7 and 4.0e-6
        // -> 8.4e-8, with and without fused multiply-add. (The fast root's phase error
        // changes sign near dt = 1e-3, so its ratio is erratic below that step.)
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the residuals are placed in double's "
                    "units");
            return;
        }
        value_t const m = 1.0, r = 0.1, Icm = 0.003, I3 = 0.00605, g = 9.81;
        value_t const I = Icm + m * r * r, theta = pi / 6.0, w3 = 60.0, T = 2.0;
        value_t const Ge = -(r * m * g / I) * std::cos(theta); // G.e
        value_t const Ghe = -std::cos(theta);                  // G^.e
        value_t const disc = std::sqrt(I3 * I3 * w3 * w3 + 4.0 * I * I * Ge);
        value_t const W_slow = -(I3 * w3 - disc) / (2.0 * I * Ghe);
        value_t const W_fast = -(I3 * w3 + disc) / (2.0 * I * Ghe);
        REQUIRE(W_slow == doctest::Approx(2.977426669).epsilon(1.0e-9));
        REQUIRE(W_fast == doctest::Approx(29.265365287).epsilon(1.0e-9));

        // started on the cone with precession rate W: max |e.z - cos(theta)|, max
        // |azimuth - W t| over the run, and the azimuth at its end (unwrapped)
        struct top_run {
            value_t nut, phase, az_end;
        };
        auto run = [&](value_t W, value_t dt) {
            dynamic_system3dp sys;
            sys.set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            sys.add_frame(static_frame3dp("W"));
            sys.add_spherical_body(static_frame3dp("top",
                                                   vec3dp{0.0, r * std::sin(theta),
                                                          r * std::cos(theta), 1.0},
                                                   vec3dp{-theta, 0.0, 0.0, 0.0}),
                                   make_body_from_inertia(m, Icm, Icm, I3),
                                   vec3dp{0.0, 0.0, -r, 1.0}, sys.index_of("W"));
            size_t const top = sys.index_of("top");
            // body rates: -W sin(theta) about the body y axis, w3 about the axis e
            sys.set_joint_rates(top, {0.0, -W * std::sin(theta), w3});
            top_run o{0.0, 0.0, 0.0};
            value_t az_prev = 0.0; // the azimuth of e from +e2 about +e3, 0 at the start
            int const nsteps = int(std::round(T / dt));
            for (int n = 1; n <= nsteps; ++n) {
                sys.step(dt);
                vec3dp const ew = move3dp(e3_3dp, sys.get_pos_trafo(top, 0));
                o.nut = std::max(o.nut, std::abs(ew.z - std::cos(theta)));
                value_t const az = std::atan2(-ew.x, ew.y);
                o.az_end += std::remainder(az - az_prev, 2.0 * pi);
                az_prev = az;
                o.phase = std::max(o.phase, std::abs(o.az_end - W * value_t(n) * dt));
            }
            return o;
        };
        for (auto const& [W, W_other] :
             {std::pair{W_slow, W_fast}, std::pair{W_fast, W_slow}}) {
            CAPTURE(W);
            top_run const r1 = run(W, 2.0e-3);
            top_run const r2 = run(W, 1.0e-3);
            CHECK(r2.nut < 4.0e-7);
            CHECK(r2.phase < 1.0e-5);
            CHECK(r1.nut / r2.nut > 12.0); // at least fourth order
            CHECK(r1.phase / r2.phase > 12.0);
            // FALSIFICATION 1: the other root is not the rate this top runs at; its
            // azimuth after 2 s misses W_other T by (W_fast - W_slow) T = 52.6 rad
            CHECK(std::abs(r2.az_end - W_other * T) > 1.0);
            // FALSIFICATION 2: a precession rate 5 % off a root is no steady precession,
            // whatever the step: the axis nutates by 3.2e-3 (slow) and 2.3e-2 (fast)
            CHECK(run(1.05 * W, 2.0e-3).nut > 1.0e-3);
        }
    }

    TEST_CASE("pga3dp: the Super-Ball bounces as a perfectly rough elastic ball -- "
              "Hestenes NFCM (7-6.41)")
    {
        // Hestenes, NFCM (7-6.38)-(7-6.44): a ball (I = alpha m a^2) bouncing on a plane
        // with no slip and no loss of energy reverses its contact point's velocity, the
        // tangential part included, so that, in the plane of incidence,
        //
        //     V' = -(alpha - 1)/(alpha + 1) V - 2 alpha/(alpha + 1) u,
        //     u' =  (alpha - 1)/(alpha + 1) u - 2/(alpha + 1) V          (7-6.41)
        //
        // with V the tangential velocity of the centre and u = a omega the spin term of
        // the contact point's tangential velocity V + u. This is the library's impact()
        // with e = 1 on a point contact (a coincidence loop): e acts on every row, the
        // tangential ones included. Measured deviation at most 2.9e-16 (alpha = 2/5 and
        // 2/3, with and without spin), the energy kept to 2.2e-16. Exercise 6.7: floor,
        // ceiling, floor with no initial spin returns V3 = -(333/343) V0 for alpha =
        // 2/5, and the path exactly reversed for alpha = 1/3.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the residuals are placed in double's "
                    "units");
            return;
        }
        using namespace lit_rigid3dp;
        value_t const m = 1.3, a = 0.2;
        vec3dp const floor_pt{0.0, 0.0, -a, 1.0}; // the floor's normal is +e3
        vec3dp const ceiling_pt{0.0, 0.0, a, 1.0};
        // (7-6.41) in the x-z plane of incidence on the floor: the contact point's
        // tangential velocity is v_x - a w_y, so V = v_x and u = -a w_y
        auto hestenes = [](value_t alpha, value_t V, value_t u) {
            return std::array<value_t, 2>{
                value_t(-(alpha - 1.0) / (alpha + 1.0) * V -
                        2.0 * alpha / (alpha + 1.0) * u),
                value_t((alpha - 1.0) / (alpha + 1.0) * u - 2.0 / (alpha + 1.0) * V)};
        };
        for (value_t const alpha : {0.4, 2.0 / 3.0}) {
            CAPTURE(alpha);
            for (auto const& [v, w] :
                 {std::pair{vec3d{0.7, 0.0, -1.1}, vec3d{0.0, 3.0, 0.0}},
                  std::pair{vec3d{1.0, 0.0, -1.0}, vec3d{}}}) {
                ball_state const s = ball_impact(m, a, alpha, v, w, floor_pt, 1.0);
                auto const [V1, u1] = hestenes(alpha, v.x, -a * w.y);
                CHECK(std::abs(s.v.x - V1) < 1.0e-14);
                CHECK(std::abs(-a * s.w.y - u1) < 1.0e-14);
                CHECK(std::abs(s.v.z + v.z) < 1.0e-14); // the normal velocity reversed
                CHECK(std::abs(s.v.y) + std::abs(s.w.x) + std::abs(s.w.z) < 1.0e-14);
                CHECK(std::abs(s.K1 - s.K0) < 1.0e-14 * s.K0);
                // FALSIFICATION: a restitution of the normal velocity alone keeps the
                // tangential velocity; the library's differs from it by 0.057 to 0.8
                CHECK(std::abs(s.v.x - v.x) > 0.01);
            }
        }
        // Exercise 6.7: no initial spin, floor -> ceiling -> floor (no gravity between)
        auto three_bounces = [&](value_t alpha) {
            ball_state const b1 =
                ball_impact(m, a, alpha, vec3d{1.0, 0.0, -1.0}, vec3d{}, floor_pt, 1.0);
            ball_state const b2 = ball_impact(m, a, alpha, b1.v, b1.w, ceiling_pt, 1.0);
            return ball_impact(m, a, alpha, b2.v, b2.w, floor_pt, 1.0);
        };
        ball_state const b25 = three_bounces(0.4);
        CHECK(std::abs(b25.v.x + 333.0 / 343.0) < 1.0e-14);
        CHECK(std::abs(b25.v.z - 1.0) < 1.0e-14);
        ball_state const b13 = three_bounces(1.0 / 3.0);
        CHECK(std::abs(b13.v.x + 1.0) < 1.0e-14); // returns along its path
        CHECK(std::abs(b13.v.z - 1.0) < 1.0e-14);
        CHECK(nrm(b13.w) < 1.0e-14);
        // FALSIFICATION: alpha = 2/5 does not return exactly (3 % off)
        CHECK(std::abs(b25.v.x + 1.0) > 0.01);
    }

    TEST_CASE(
        "pga3dp: a plastic impact stops the contact point -- Hestenes NFCM (7-6.21)")
    {
        // Hestenes, NFCM (7-6.17)-(7-6.21): an impact that stops the contact point r of a
        // body with I = m k^2 about its centre leaves
        //
        //     omega' = (k^2 omega + r x (-V) + r (r.omega)) / (k^2 + r^2)     (7-6.21)
        //
        // (the spin about r is kept: r.(I delta omega) = 0). This is the library's
        // impact() with e = 0 on a point contact. A ball with a general velocity and
        // spin: omega' and the contact point's velocity (zero) measured at most 3e-17,
        // with and without fused multiply-add.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the residuals are placed in double's "
                    "units");
            return;
        }
        using namespace lit_rigid3dp;
        value_t const m = 1.3, a = 0.2, alpha = 0.4, k2 = alpha * a * a;
        vec3d const V{0.7, -0.4, -1.1}, w{0.9, 3.0, -2.5}, rc{0.0, 0.0, -a};
        ball_state const s =
            ball_impact(m, a, alpha, V, w, vec3dp{rc.x, rc.y, rc.z, 1.0}, 0.0);
        // r x (-V) = dual(r ^ (-V)) in ega3d; written in components
        vec3d const rxV{rc.y * -V.z - rc.z * -V.y, rc.z * -V.x - rc.x * -V.z,
                        rc.x * -V.y - rc.y * -V.x};
        value_t const r2 = value_t(dot(rc, rc));
        vec3d const w_hestenes =
            (1.0 / (k2 + r2)) * (k2 * w + rxV + value_t(dot(rc, w)) * rc);
        CHECK(nrm(vec3d(s.w - w_hestenes)) < 1.0e-14);
        // the contact point at rest: v + omega x r
        vec3d const vcp{s.v.x + s.w.y * rc.z - s.w.z * rc.y,
                        s.v.y + s.w.z * rc.x - s.w.x * rc.z,
                        s.v.z + s.w.x * rc.y - s.w.y * rc.x};
        CHECK(nrm(vcp) < 1.0e-14);
        // FALSIFICATION: without the term r (r.omega) the spin about r is lost; misses
        // by 1.79
        vec3d const w_wrong = (1.0 / (k2 + r2)) * (k2 * w + rxV);
        CHECK(nrm(vec3d(s.w - w_wrong)) > 1.0);
    }

    TEST_CASE(
        "pga3dp: the cue ball rolls at once when struck at h = 2a/5 -- Hestenes NFCM "
        "(7-6.15)")
    {
        // Hestenes, NFCM (7-6.10)-(7-6.15): a horizontal blow J on a ball at rest
        // (I = 2/5 m a^2), at the height h above its centre, gives V = J/m and
        // omega = J h / I; the contact point on the table, at -a e3, moves with
        // V - omega a, which vanishes at h = 2a/5: the ball rolls at once. The blow is
        // the line wdg(P, J) (the momentum change), the twist it imparts the library's
        // inverse inertia map of it. Measured: the contact velocity 2.2e-16 at h = 2a/5,
        // the speed and spin to 4.4e-16; at h = a/4 and 3a/5 the contact point slides at
        // +0.26 and -0.35.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the residuals are placed in double's "
                    "units");
            return;
        }
        value_t const m = 1.3, a = 0.2, J = 0.9;
        value_t const I = 0.4 * m * a * a;
        body3dp const ball = make_body_from_inertia(m, I, I, I);
        auto struck_at = [&](value_t h) {
            twist3dp const V = ball.I_inv(wdg(vec3dp{0.0, 0.0, h, 1.0}, J * e1_3dp));
            vec3dp const v_cm = kinematic_system3dp::velocity_field(V, O_3dp);
            vec3dp const v_cp =
                kinematic_system3dp::velocity_field(V, vec3dp{0.0, 0.0, -a, 1.0});
            return std::array<value_t, 3>{v_cm.x, V.vy, v_cp.x};
        };
        auto const [v, wy, v_cp] = struck_at(0.4 * a);
        CHECK(std::abs(v - J / m) < 1.0e-14);
        CHECK(std::abs(wy - J * 0.4 * a / I) < 1.0e-14);
        CHECK(std::abs(v_cp) < 1.0e-14);
        // FALSIFICATION: struck at any other height the ball slides
        for (value_t const h : {0.25 * a, 0.6 * a}) {
            CAPTURE(h);
            CHECK(std::abs(struck_at(h)[2]) > 0.1);
        }
    }

    TEST_CASE("pga3dp: a Foucault pendulum on a driven turntable -- Hestenes NFCM 5-6")
    {
        // Hestenes, NFCM 5-6: in a frame turning at Omega about the vertical, a
        // pendulum's swing plane precesses at -Omega sin(latitude), -Omega at the pole.
        // Here the frame is a turntable driven at the constant rate Omega
        // (set_driven_rate), carrying a pendulum on a spherical joint on its axis: a
        // small ball (radius rb) with its centre L below the pivot, released at rest on
        // the turntable at the angle th0. The swing plane's azimuth is read on the
        // turntable at each turning point (each maximum of the distance from the axis);
        // its rate is -Omega to first order. The two second-order corrections are known
        // in closed form, so the rate is pinned beyond first order:
        //
        //     rate = -Omega (1 - 3/8 (a/L)^2 - I3 / (2 I1)),   a = L sin(th0)
        //
        // Airy's precession of the elliptic swing the release leaves in the inertial
        // frame, 3/8 a b w0 / L^2 with b = Omega a / w0, and the gyroscopic term of the
        // ball's spin about its own axis, I3 the ball's moment about it and I1 the
        // transverse moment about the pivot. Measured (rate + Omega)/Omega = 1.699791e-4
        // against 1.699792e-4 predicted, a residual of 1.4e-10 of Omega with and
        // without fused multiply-add, below the next order (a/L)^4 = 1.6e-7. The
        // turntable's motion reaches the pendulum only as the moving base of the driven
        // joint: nothing in the model adds the Coriolis or centrifugal force by hand.
        if constexpr (!value_t_is_double) {
            MESSAGE("skipped with value_t = float: the residuals are placed in double's "
                    "units");
            return;
        }
        value_t const g = 9.81, L = 1.0, m = 1.0, rb = 0.01, th0 = 0.02, Om = 0.3;
        value_t const I3 = 0.4 * m * rb * rb, I1 = m * L * L + I3;
        value_t const dt = 1.0e-3, T = 6.5; // seven turning points

        // the precession rate measured on the turntable, of turntable mass m_table
        auto precession = [&](value_t m_table) {
            dynamic_system3dp sys;
            sys.set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            sys.add_frame(static_frame3dp("W"));
            sys.add_revolute_body(static_frame3dp("table"),
                                  make_cuboid_body(m_table, 2.0, 2.0, 0.1), O_3dp,
                                  e3_3dp);
            size_t const table = sys.index_of("table");
            // the ball's frame turned by th0 about x: its centre at L (0, sin, -cos)
            // from the pivot, the pivot at the turntable's origin
            sys.add_spherical_body(
                static_frame3dp("bob",
                                vec3dp{0.0, L * std::sin(th0), -L * std::cos(th0), 1.0},
                                vec3dp{th0, 0.0, 0.0, 0.0}),
                make_body_from_inertia(m, I3, I3, I3), vec3dp{0.0, 0.0, L, 1.0}, table);
            size_t const bob = sys.index_of("bob");
            sys.set_driven_rate(table, Om);
            // samples of the squared distance from the axis and of the azimuth, on the
            // turntable; a turning point by a parabola through three samples
            std::vector<value_t> rho2, phi, t_turn, phi_turn;
            auto sample = [&]() {
                vec3dp const c = unitize(move3dp(O_3dp, sys.get_pos_trafo(bob, table)));
                rho2.push_back(c.x * c.x + c.y * c.y);
                phi.push_back(std::atan2(c.y, c.x));
            };
            sample();
            t_turn.push_back(0.0); // released at rest: a turning point
            phi_turn.push_back(phi.front());
            int const nsteps = int(std::round(T / dt));
            for (int n = 1; n <= nsteps; ++n) {
                sys.step(dt);
                sample();
                size_t const k = rho2.size() - 2;
                if (k >= 1 && rho2[k] > rho2[k - 1] && rho2[k] >= rho2[k + 1]) {
                    value_t const c2 = 0.5 * (rho2[k + 1] - 2.0 * rho2[k] + rho2[k - 1]);
                    value_t const c1 = 0.5 * (rho2[k + 1] - rho2[k - 1]);
                    value_t const s = -c1 / (2.0 * c2); // in steps, |s| <= 1/2
                    value_t const p0 =
                        phi[k] + std::remainder(phi[k - 1] - phi[k], 2.0 * pi);
                    value_t const p2 =
                        phi[k] + std::remainder(phi[k + 1] - phi[k], 2.0 * pi);
                    t_turn.push_back((value_t(k) + s) * dt);
                    phi_turn.push_back(phi[k] + 0.5 * (p2 - p0) * s +
                                       0.5 * (p2 - 2.0 * phi[k] + p0) * s * s);
                }
            }
            // the swing plane's azimuth is defined modulo pi
            for (size_t i = 1; i < phi_turn.size(); ++i)
                phi_turn[i] =
                    phi_turn[i - 1] + std::remainder(phi_turn[i] - phi_turn[i - 1], pi);
            REQUIRE(t_turn.size() == 7);
            return (phi_turn.back() - phi_turn.front()) /
                   (t_turn.back() - t_turn.front());
        };
        value_t const rate = precession(5.0);
        value_t const a = L * std::sin(th0);
        value_t const corr = 0.375 * (a / L) * (a / L) + I3 / (2.0 * I1);
        CHECK(std::abs(rate / -Om - (1.0 - corr)) < 1.0e-8);
        // the drive is ideal: the turntable's inertia does not reach the pendulum
        CHECK(precession(5000.0) == rate);
        // FALSIFICATION: the opposite sense misses by 2 Omega, a turntable whose motion
        // does not reach the pendulum (no precession on it) by Omega, and the first-order
        // rate -Omega alone by the second-order corrections, 1.7e-4 Omega
        CHECK(std::abs(rate - Om) > 1.9 * Om);
        CHECK(std::abs(rate) > 0.9 * Om);
        CHECK(std::abs(rate / -Om - 1.0) > 1.0e-4);
    }
}
