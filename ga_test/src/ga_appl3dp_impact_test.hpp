// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm> // std::max
#include <array>
#include <cmath>
#include <random>
#include <stdexcept>
#include <type_traits> // std::remove_cvref_t
#include <utility>
#include <vector>

#include "ga/detail/ga_impact.hpp"
#include "ga/ga_pga.hpp"

/////////////////////////////////////////////////////////////////////////////////////////
// Impacts with restitution and friction: the energetic restitution (Stronge) followed
// over the normal impulse, detail::stronge_impact(), against closed forms, an independent
// integration and its energy bound; and the landings of the ground contacts that use it,
// one contact and several.
/////////////////////////////////////////////////////////////////////////////////////////

namespace impact_checks {

using mat3 = std::array<std::array<double, 3>, 3>;
using arr3 = std::array<double, 3>;

// the kinetic energy the contact's velocity v stands for, v . B^-1 v / 2
inline double energy(mat3 const& B, arr3 const& v)
{
    std::vector<double> const A{B[0][0], B[0][1], B[0][2], B[1][0], B[1][1],
                                B[1][2], B[2][0], B[2][1], B[2][2]};
    std::vector<double> const x = hd::ga::lu_solve(A, {v[0], v[1], v[2]}, 3);
    return 0.5 * (v[0] * x[0] + v[1] * x[1] + v[2] * x[2]);
}

// the impulse behind a velocity jump
inline arr3 impulse(mat3 const& B, arr3 const& v0, arr3 const& v1)
{
    std::vector<double> const A{B[0][0], B[0][1], B[0][2], B[1][0], B[1][1],
                                B[1][2], B[2][0], B[2][1], B[2][2]};
    auto const x = hd::ga::lu_solve(A, {v1[0] - v0[0], v1[1] - v0[1], v1[2] - v0[2]}, 3);
    return {x[0], x[1], x[2]};
}

// the inverse inertia of a free body (mass 1, principal moments I, not turned) at the
// point r from its centre: B = 1 - [r] I^-1 [r]
inline mat3 body_at(arr3 const& I, arr3 const& r)
{
    double const X[3][3] = {{0.0, -r[2], r[1]}, {r[2], 0.0, -r[0]}, {-r[1], r[0], 0.0}};
    mat3 B{};
    for (size_t i = 0; i < 3; ++i)
        for (size_t j = 0; j < 3; ++j) {
            B[i][j] = (i == j) ? 1.0 : 0.0;
            for (size_t k = 0; k < 3; ++k)
                B[i][j] -= X[i][k] * X[k][j] / I[k];
        }
    return B;
}

// the uniform rod (mass 1, length 1) landing on its lower end, th above the floor
inline mat3 rod_at(double th)
{
    double const I = 1.0 / 12.0;
    return body_at({I, I, I}, {-0.5 * std::cos(th), 0.0, -0.5 * std::sin(th)});
}

} // namespace impact_checks

TEST_SUITE("PGA3DP: impacts with restitution and friction")
{
    using namespace hd::ga;
    using namespace hd::ga::pga;
    using namespace impact_checks;
    using hd::ga::detail::stronge_impact;

    TEST_CASE("impact: a rod landing on one end, slip and stick by pieces")
    {
        // The rod's inertia couples the slip and the normal direction, so every course
        // occurs. Known answers from an independent implementation (piecewise in the
        // normal impulse, written in another language).
        struct known {
            double th, mu, e, vt, vn, vt_after, vn_after;
        };
        for (known const& k :
             {known{0.758, 0.1, 0.8, 0.9, -0.5, 0.32693226278122645, 0.4}, // slides
              known{0.758, 0.738, 0.997, 0.477, -0.879, 0.0,
                    0.6395882336078782}, // stops and sticks
              known{1.1, 0.2, 0.6, 0.1, -1.0, -0.5798914473774882,
                    0.5851692871819164}, // stops and turns back
              known{0.758, 0.3, 0.6, -0.4, -1.0, -0.9794329850211312, 0.6},
              known{0.5, 1.2, 0.5, 1.0, -0.2, 0.7954657009969365, 0.1}}) {
            CAPTURE(k.th);
            CAPTURE(k.mu);
            auto const r =
                stronge_impact(rod_at(k.th), {k.vt, 0.0, k.vn}, k.mu, k.mu, k.e);
            CHECK(std::abs(r[0] - k.vt_after) < 1e-12);
            CHECK(std::abs(r[1]) < 1e-15);
            CHECK(std::abs(r[2] - k.vn_after) < 1e-12);
        }
        // FALSIFICATION: Newton's ratio returns 0.997 x 0.879 in the second case, and the
        // rod then has more energy than it landed with
        mat3 const B = rod_at(0.758);
        CHECK(energy(B, {0.0, 0.0, 0.997 * 0.879}) >
              1.1 * energy(B, {0.477, 0.0, -0.879}));
        // not closing: nothing happens
        auto const still = stronge_impact(B, {0.3, 0.1, 0.2}, 0.5, 0.5, 0.5);
        CHECK(still[0] == 0.3);
        CHECK(still[2] == 0.2);
    }

    TEST_CASE("impact: a slip that turns during the impact")
    {
        // A body landing on a corner, its slip skew to every axis: the slip's direction
        // turns. Reference: the same laws stepped in the normal impulse itself (midpoint
        // rule, 400000 steps), the restitution ended at the work's return.
        mat3 const B = body_at({0.02, 0.06, 0.05}, {0.15, 0.1, -0.2});
        auto reference = [&B](arr3 v, double mu, double e) {
            double const dp = 4.0 / 400000.0;
            double W = 0.0, W_min = 0.0;
            auto rate = [&](arr3 const& y) {
                double const n = std::hypot(y[0], y[1]);
                arr3 a{};
                for (size_t i = 0; i < 3; ++i)
                    a[i] = B[i][2] - mu * (B[i][0] * y[0] + B[i][1] * y[1]) / n;
                return a;
            };
            while (W_min == 0.0 || v[2] < 0.0 || W < (1.0 - e * e) * W_min) {
                arr3 const a = rate(v);
                arr3 mid = v;
                for (size_t i = 0; i < 3; ++i)
                    mid[i] += 0.5 * dp * a[i];
                arr3 const b = rate(mid);
                W += mid[2] * dp;
                W_min = std::min(W_min, W);
                for (size_t i = 0; i < 3; ++i)
                    v[i] += dp * b[i];
            }
            return v;
        };
        arr3 const v0{1.2, -0.9, -1.0};
        for (double const mu : {0.05, 0.15}) {
            CAPTURE(mu);
            auto const r = stronge_impact(B, v0, mu, mu, 0.6);
            auto const ref = reference(v0, mu, 0.6);
            double const off = std::hypot(r[0] - ref[0], r[1] - ref[1], r[2] - ref[2]);
            CHECK(off < 1e-4); // the reference ends on a whole step, 1e-5 in P_n
            // it did turn: the angle between the slips before and after
            double const turn = std::abs(std::atan2(r[1], r[0]) - std::atan2(-0.9, 1.2));
            CHECK(turn > 0.05);
            fmt::println(
                "  a turning slip, mu {}: by {:.1f} deg, off the reference {:.1e}", mu,
                rad2deg(turn), off);
            // the same scene turned about the normal
            for (double const ps : {0.7, 2.5, 4.0}) {
                double const c = std::cos(ps), s = std::sin(ps);
                double const R[3][3] = {{c, -s, 0.0}, {s, c, 0.0}, {0.0, 0.0, 1.0}};
                mat3 Bt{};
                arr3 vt{}, want{};
                for (size_t i = 0; i < 3; ++i)
                    for (size_t j = 0; j < 3; ++j) {
                        vt[i] += R[i][j] * v0[j];
                        want[i] += R[i][j] * r[j];
                        for (size_t k = 0; k < 3; ++k)
                            for (size_t l = 0; l < 3; ++l)
                                Bt[i][j] += R[i][k] * B[k][l] * R[j][l];
                    }
                auto const q = stronge_impact(Bt, vt, mu, mu, 0.6);
                CHECK(std::hypot(q[0] - want[0], q[1] - want[1], q[2] - want[2]) < 1e-10);
            }
        }
    }

    TEST_CASE("impact: the energy never increases, the ground only pushes")
    {
        // random bodies, contact points, velocities and laws
        std::mt19937_64 rng(11);
        auto draw = [&rng](double lo, double hi) { // the same numbers on every platform
            return lo + (hi - lo) * double(rng() >> 11) * 0x1.0p-53;
        };
        double gain = -1.0, pull = 0.0, cone = -1.0;
        int stuck = 0, slid = 0, newton = 0;
        for (int i = 0; i < 1500; ++i) {
            double const a = draw(0.05, 1.0), b = draw(0.05, 1.0);
            // moments of a real body: each at most the sum of the others
            arr3 const I{a, b, draw(std::abs(a - b), a + b) + 1e-3};
            mat3 const B =
                body_at(I, {draw(-1.0, 1.0), draw(-1.0, 1.0), draw(-1.0, -0.05)});
            arr3 const v{draw(-2.0, 2.0), draw(-2.0, 2.0), -draw(0.01, 2.0)};
            double const mu = draw(0.0, 1.5), e = draw(0.0, 1.0);
            auto const r = stronge_impact(B, v, mu, mu, e);
            double const T0 = energy(B, v);
            gain = std::max(gain, energy(B, r) / T0 - 1.0);
            auto const P = impulse(B, v, r);
            pull = std::max(pull, -P[2]);
            cone = std::max(cone, std::hypot(P[0], P[1]) - mu * P[2]);
            CHECK(r[2] >= 0.0);
            (std::hypot(r[0], r[1]) == 0.0 ? stuck : slid) += 1;
            // FALSIFICATION: the same slip with Newton's normal velocity
            newton += energy(B, {r[0], r[1], -e * v[2]}) > T0;
        }
        CHECK(gain < 1e-12);
        CHECK(pull <= 0.0);
        CHECK(cone < 1e-9);
        CHECK(stuck > 100); // both courses occurred
        CHECK(slid > 100);
        CHECK(newton > 0);
        fmt::println(
            "  1500 random impacts: energy change at most {:+.1e} of it, {} stuck, "
            "{} slid; Newton's ratio gains energy in {}",
            gain, stuck, slid, newton);
    }

    TEST_CASE("pga2dp / pga3dp: ground contact - a rod landing on one end loses energy")
    {
        // A rod translating at (0.477, -0.879) m/s lands on its lower end at 0.758 rad:
        // it sticks along the ground, and with e = 0.997 Newton's ratio would give it 16
        // % more energy than it had. The contacts of both dimensions, on a floor and on a
        // slope of 30 degrees (the scene turned), against the closed form: the slip
        // stopped first, then the normal velocity returned times e.
        double const th = 0.758, l = 0.5, J = 1.0 / 12.0, d = 1e-4;
        mat3 const B = rod_at(th);
        for (double const ph : {0.0, double(pi) / 6.0})
            for (double const e : {0.5, 0.8, 0.997}) {
                CAPTURE(ph);
                CAPTURE(e);
                double const c = std::cos(ph), s = std::sin(ph);
                // (along, up) in the ground's frame to the world's (x, height)
                auto X = [c, s](double x, double y) { return value_t(c * x - s * y); };
                auto Y = [c, s](double x, double y) { return value_t(s * x + c * y); };
                double const ex = -l * std::cos(th), ey = -l * std::sin(th);
                double const vn = e * (0.879 + B[0][2] / B[0][0] * 0.477);
                value_t const want = value_t(energy(B, {0.477, 0.0, -0.879}) -
                                             energy(B, {0.0, 0.0, vn})); // lost

                closed_loop_system3dp cl;
                cl.system().set_gravity(vec3dp{});
                cl.add_frame(static_frame3dp("W"));
                cl.add_body(static_frame3dp(
                                "rod", vec3dp{X(0.0, d - ey), 0.0, Y(0.0, d - ey), 1.0}),
                            make_body_from_inertia(1.0, J, J, J),
                            kin_state3dp{.vel = vec3dp{X(0.477, -0.879), 0.0,
                                                       Y(0.477, -0.879), 0.0}},
                            0);
                ground_contact3dp gc(cl, ground_contact3dp::ground_plane(
                                             O_3dp,
                                             vec3dp{X(1.0, 0.0), 0.0, Y(1.0, 0.0), 1.0},
                                             vec3dp{0.0, 1.0, 0.0, 1.0}));
                gc.add({.frame = 1,
                        .point_b = vec3dp{X(ex, ey), 0.0, Y(ex, ey), 1.0},
                        .restitution = e});
                value_t const T0 = cl.system().kinetic_energy();
                while (gc.events().empty())
                    gc.step(1e-4);
                value_t const T1 = cl.system().kinetic_energy();
                CHECK(gc.events().size() == 2);
                CHECK(std::abs(T0 - T1 - want) < 1e-10);
                CHECK(T1 < T0);

                closed_loop_system2dp cl2;
                cl2.system().set_gravity(vec2dp{});
                cl2.add_frame(static_frame2dp("W"));
                cl2.add_body(
                    static_frame2dp("rod", vec2dp{X(0.0, d - ey), Y(0.0, d - ey), 1.0},
                                    0.0),
                    make_body_from_inertia(1.0, J),
                    kin_state2dp{.vel = vec2dp{X(0.477, -0.879), Y(0.477, -0.879), 0.0},
                                 .omega = 0.0});
                ground_contact2dp gc2(cl2,
                                      ground_contact2dp::ground_line(
                                          O_2dp, vec2dp{X(1.0, 0.0), Y(1.0, 0.0), 1.0}));
                gc2.add({.frame = 1,
                         .point_b = vec2dp{X(ex, ey), Y(ex, ey), 1.0},
                         .restitution = e});
                while (gc2.events().empty())
                    gc2.step(1e-4);
                CHECK(gc2.events().size() == 2);
                CHECK(std::abs(T0 - cl2.system().kinetic_energy() - want) < 1e-10);
            }
    }

    TEST_CASE("pga2dp / pga3dp: ground contact - how slow a rebound still leaves")
    {
        // A body dropped from the height H lands with v0 = sqrt(2 g H) and leaves with
        // e v0, e^2 v0, ... after each landing, as long as that is faster than
        // bounce_threshold(); the first slower one ends the bouncing, and the body stays.
        // So the threshold sets how many bounces there are, their times and impulses do
        // not depend on it: the k-th landing comes 2 e^k v0 / g after the one before,
        // with m (1 + e) e^k v0, and the last one, plastic, with m e^k v0.
        value_t const g = 9.81, H = 0.2, m = 0.17, e = 0.6, J = 2e-4, r = 0.05;
        value_t const v0 = std::sqrt(2.0 * g * H);
        auto check = [&](auto& cl, auto& gc, value_t threshold) {
            CAPTURE(threshold);
            using kind = std::remove_cvref_t<decltype(gc.events()[0].kind)>;
            int bounces = 0;
            for (value_t v = e * v0; v > threshold; v *= e)
                ++bounces;
            for (int i = 0; i < 1000; ++i)
                gc.step(1e-3);
            // the landings and lift-offs in turn, the last landing without a lift-off
            REQUIRE(gc.events().size() == size_t(2 * bounces + 1));
            value_t t = v0 / g, v = v0;
            value_t t_off = 0.0, J_off = 0.0;
            for (int k = 0; k <= bounces; ++k) {
                auto const& land = gc.events()[size_t(2 * k)];
                bool const leaves = k < bounces;
                CHECK(land.kind == kind::touchdown);
                t_off = std::max(t_off, std::abs(land.t - t));
                J_off = std::max(J_off, std::abs(land.impulse.back() +
                                                 m * (leaves ? 1.0 + e : 1.0) * v));
                if (leaves) CHECK(gc.events()[size_t(2 * k + 1)].kind == kind::lift_off);
                v *= e;
                t += 2.0 * v / g;
            }
            CHECK(t_off < 1e-9);
            CHECK(J_off < 1e-9);
            CHECK(gc.active(0));
            CHECK(std::abs(gc.normal_force(0) - m * g) < 1e-9);
            CHECK(cl.system().kinetic_energy() < 1e-20);
            return bounces;
        };
        auto plane = [&]() {
            closed_loop_system2dp cl;
            cl.system().set_gravity(vec2dp{0.0, -g, 0.0});
            cl.add_frame(static_frame2dp("W"));
            cl.add_body(static_frame2dp("b", vec2dp{0.0, r + H, 1.0}),
                        make_body_from_inertia(m, J), kin_state2dp{}, 0);
            return cl;
        };
        auto space = [&]() {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("b", vec3dp{0.0, 0.0, r + H, 1.0}),
                        make_body_from_inertia(m, J, J, J), kin_state3dp{}, 0);
            return cl;
        };
        auto floor2 = [](closed_loop_system2dp& cl) {
            return ground_contact2dp(
                cl, ground_contact2dp::ground_line(O_2dp, vec2dp{1.0, 0.0, 1.0}));
        };
        auto floor3 = [](closed_loop_system3dp& cl) {
            return ground_contact3dp(
                cl, ground_contact3dp::ground_plane(O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0},
                                                    vec3dp{0.0, 1.0, 0.0, 1.0}));
        };
        ground_contact2dp::spec const foot2{
            .frame = 1, .point_b = vec2dp{0.0, -r, 1.0}, .restitution = e};
        ground_contact3dp::spec const foot3{
            .frame = 1, .point_b = vec3dp{0.0, 0.0, -r, 1.0}, .restitution = e};

        // from 1 cm/s, the default, over a slower and faster ones to none leaving at all;
        // and both sides of the first rebound's speed
        for (value_t const threshold :
             {value_t(1e-2), value_t(1e-3), value_t(0.1), value_t(1.0), value_t(2.0),
              value_t(e * v0 * (1.0 - 1e-6)), value_t(e * v0 * (1.0 + 1e-6))}) {
            closed_loop_system2dp cl2 = plane();
            ground_contact2dp gc2 = floor2(cl2);
            gc2.add(foot2);
            closed_loop_system3dp cl3 = space();
            ground_contact3dp gc3 = floor3(cl3);
            gc3.add(foot3);
            CHECK(gc2.bounce_threshold() == value_t(1e-2));
            CHECK(gc3.bounce_threshold() == value_t(1e-2));
            gc2.set_bounce_threshold(threshold);
            gc3.set_bounce_threshold(threshold);
            CHECK(gc2.bounce_threshold() == threshold);
            CHECK(gc3.bounce_threshold() == threshold);
            // a layer copied onto a copied system keeps it
            closed_loop_system2dp cl2c = cl2;
            ground_contact2dp gc2c(gc2, cl2c);
            closed_loop_system3dp cl3c = cl3;
            ground_contact3dp gc3c(gc3, cl3c);
            int const n2 = check(cl2, gc2, threshold);
            int const n3 = check(cl3, gc3, threshold);
            CHECK(n2 == n3);
            CHECK(check(cl2c, gc2c, threshold) == n2);
            CHECK(check(cl3c, gc3c, threshold) == n3);
        }

        // Without a threshold the bounces never end, but their times add up to
        // (v0 / g) (1 + e) / (1 - e): there the step is refused, not cut short.
        value_t const end = v0 / g * (1.0 + e) / (1.0 - e);
        auto endless = [&](auto& cl, auto& gc) {
            gc.set_bounce_threshold(0.0);
            while (cl.system().time() < end - 2e-3)
                gc.step(1e-3);
            CHECK_THROWS_AS(gc.step(3e-3), std::runtime_error);
            CHECK(std::abs(cl.system().time() - end) < 1e-6);
        };
        closed_loop_system2dp cl2 = plane();
        ground_contact2dp gc2 = floor2(cl2);
        gc2.add(foot2);
        endless(cl2, gc2);
        closed_loop_system3dp cl3 = space();
        ground_contact3dp gc3 = floor3(cl3);
        gc3.add(foot3);
        endless(cl3, gc3);
    }

    TEST_CASE("pga3dp: ground_contact3dp - a ball landing with a slip")
    {
        // A ball (2/5 m a^2) lands at (v_t, -v_n) without spin. The ground's impulse is
        // (1 + e) m v_n; the friction needs 2/7 m v_t to stop the slip, so below
        //
        //     mu* = 2/7 v_t / ((1 + e) v_n)
        //
        // it slides throughout, v_t' = v_t - mu (1 + e) v_n and a w = 5/2 mu (1 + e) v_n,
        // and above it leaves rolling at 5/7 v_t. At four headings, as a ball and as a
        // point contact.
        value_t const a = 0.1, vt = 2.0, vn = 1.5, e = 0.5, I = 0.4 * a * a;
        value_t const mu_star = 2.0 / 7.0 * vt / ((1.0 + e) * vn);
        auto land = [&](value_t mu, value_t e_in, value_t psi, bool ball,
                        value_t g = 0.0) {
            vec3dp const dir{std::cos(psi), std::sin(psi), 0.0, 0.0};
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("b", vec3dp{0.0, 0.0, a + 1e-3, 1.0}),
                        make_body_from_inertia(1.0, I, I, I),
                        kin_state3dp{.vel = vec3dp{vt * dir.x, vt * dir.y, -vn, 0.0}}, 0);
            ground_contact3dp gc(
                cl, ground_contact3dp::ground_plane(O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0},
                                                    vec3dp{0.0, 1.0, 0.0, 1.0}));
            if (ball)
                gc.add({.frame = 1,
                        .kind = contact_kind3dp::ball,
                        .restitution = e_in,
                        .mu = mu,
                        .radius = a});
            else
                gc.add({.frame = 1,
                        .point_b = vec3dp{0.0, 0.0, -a, 1.0},
                        .restitution = e_in,
                        .mu = mu});
            while (gc.events().empty())
                gc.step(1e-3);
            vec3dp const P = unitize(move3dp(O_3dp, cl.system().get_pos_trafo(1, 0)));
            vec3dp const v = cl.system().point_velocity(P, 1);
            vec3dp const w =
                cl.system().point_velocity(vec3dp{P.x, P.y, P.z + a, 1.0}, 1);
            struct outcome {
                value_t along, across, up, aw;
                bool active, sliding;
                size_t events;
            };
            return outcome{v.x * dir.x + v.y * dir.y,
                           v.y * dir.x - v.x * dir.y,
                           v.z,
                           (w.x - v.x) * dir.x + (w.y - v.y) * dir.y,
                           gc.active(0),
                           gc.sliding(0),
                           gc.events().size()};
        };
        for (value_t const psi :
             {value_t(0.0), value_t(pi / 2.0), value_t(pi), value_t(365.0 * pi / 180.0)})
            for (bool const ball : {true, false})
                for (value_t const mu :
                     {value_t(0.0), value_t(0.1), value_t(0.99) * mu_star,
                      value_t(1.01) * mu_star, value_t(0.8)}) {
                    CAPTURE(psi);
                    CAPTURE(ball);
                    CAPTURE(mu);
                    auto const r = land(mu, e, psi, ball);
                    bool const slides = mu < mu_star;
                    value_t const J = mu * (1.0 + e) * vn;
                    CHECK(std::abs(r.along - (slides ? vt - J : 5.0 / 7.0 * vt)) < 1e-10);
                    CHECK(std::abs(r.aw - (slides ? 2.5 * J : 5.0 / 7.0 * vt)) < 1e-10);
                    CHECK(std::abs(r.across) < 1e-10);
                    CHECK(std::abs(r.up - e * vn) < 1e-10);
                    CHECK(!r.active);
                    CHECK(r.events == 2);
                }
        // without a restitution the ball stays: it slides on below mu*, now 2/7 v_t /
        // v_n, and rolls above (under gravity: without any load rounding alone would
        // decide between sticking and slipping)
        auto const s = land(0.1, 0.0, 0.0, true);
        CHECK(s.active);
        CHECK(s.sliding);
        CHECK(s.events == 2); // the touchdown and the slip
        CHECK(std::abs(s.along - (vt - 0.1 * vn)) < 1e-10);
        CHECK(std::abs(s.up) < 1e-12);
        auto const q = land(0.8, 0.0, 0.0, true, 9.81);
        CHECK(q.active);
        CHECK(!q.sliding);
        CHECK(q.events == 1);
        CHECK(std::abs(q.along - 5.0 / 7.0 * vt) < 1e-10);
    }

    TEST_CASE("pga3dp: ground_contact3dp - several contacts landing together")
    {
        auto floor_plane = ground_contact3dp::ground_plane(
            O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 1.0});
        { // two balls at the same instant: each by its own laws, as if alone
            value_t const a = 0.1, I = 0.4 * a * a;
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{});
            cl.add_frame(static_frame3dp("W"));
            for (int i = 0; i < 2; ++i)
                cl.add_body(static_frame3dp(i ? "b" : "a",
                                            vec3dp{value_t(i), 0.0, a + 1e-3, 1.0}),
                            make_body_from_inertia(1.0, I, I, I),
                            kin_state3dp{.vel = vec3dp{2.0, 0.0, -1.5, 0.0}}, 0);
            ground_contact3dp gc(cl, floor_plane);
            gc.add({.frame = 1,
                    .kind = contact_kind3dp::ball,
                    .restitution = 0.5,
                    .mu = 0.1,
                    .radius = a});
            gc.add({.frame = 2,
                    .kind = contact_kind3dp::ball,
                    .restitution = 0.8,
                    .mu = 0.8,
                    .radius = a});
            gc.step(1e-3);
            CHECK(gc.events().size() == 4);
            auto v = [&cl](size_t f) {
                return cl.system().point_velocity(
                    unitize(move3dp(O_3dp, cl.system().get_pos_trafo(f, 0))), f);
            };
            CHECK(std::abs(v(1).x - (2.0 - 0.1 * 1.5 * 1.5)) < 1e-10);
            CHECK(std::abs(v(1).z - 0.75) < 1e-10);
            CHECK(std::abs(v(2).x - 10.0 / 7.0) < 1e-10);
            CHECK(std::abs(v(2).z - 1.2) < 1e-10);
        }
        // a box landing flat on its four corners: with one restitution it returns e v;
        // with different ones it turns, and has no more energy than it landed with
        auto box = [&](std::array<value_t, 4> const& e, value_t mu, value_t hx = 0.2) {
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{});
            cl.add_frame(static_frame3dp("W"));
            cl.add_body(static_frame3dp("box", vec3dp{0.0, 0.0, 0.05 + 1e-3, 1.0}),
                        make_cuboid_body(1.0, 0.4, 0.2, 0.1),
                        kin_state3dp{.vel = vec3dp{0.3, 0.0, -1.0, 0.0}}, 0);
            ground_contact3dp gc(cl, floor_plane);
            for (int i = 0; i < 4; ++i)
                gc.add({.frame = 1,
                        .point_b =
                            vec3dp{(i & 1) ? hx : -hx, (i & 2) ? 0.1 : -0.1, -0.05, 1.0},
                        .restitution = e[size_t(i)],
                        .mu = mu});
            value_t const T0 = cl.system().kinetic_energy();
            while (gc.events().empty())
                gc.step(1e-3);
            vec3dp const P = unitize(move3dp(O_3dp, cl.system().get_pos_trafo(1, 0)));
            return std::array<value_t, 3>{cl.system().point_velocity(P, 1).z,
                                          cl.system().kinetic_energy() / T0,
                                          value_t(gc.events().size())};
        };
        value_t const inf = std::numeric_limits<value_t>::infinity();
        for (value_t const mu : {inf, value_t(0.3)}) {
            CAPTURE(mu);
            auto const r = box({0.6, 0.6, 0.6, 0.6}, mu);
            CHECK(std::abs(r[0] - 0.6) < 1e-10);
            CHECK(r[2] == 8.0); // four touchdowns, four lift-offs
        }
        for (auto const& e : {std::array<value_t, 4>{1.0, 0.0, 1.0, 0.0},
                              std::array<value_t, 4>{1.0, 0.9, 0.2, 1.0}}) {
            auto const r = box(e, inf);
            CHECK(r[1] <= 1.0 + 1e-12);
            CHECK(r[0] > 0.0);
        }
        // Feet close together under a wide box, at x = -a and a, one pair elastic, the
        // other plastic. The first phase stops the box: the pairs take 1/2 -+ h v / (2 a)
        // of its momentum (v its slip, h the height of its center). In the second the
        // elastic pair gives back its share J and the plastic one, which leaves, nothing:
        // the box rises with J and turns about the line of the feet, which do not slip.
        value_t const a = 0.03, h = 0.05, slip = 0.3, Iy = (0.4 * 0.4 + 0.1 * 0.1) / 12.0;
        for (value_t const side : {value_t(-1.0), value_t(1.0)}) {
            CAPTURE(side);
            value_t const J = 0.5 + side * h * slip / (2.0 * a);
            auto const r = side < 0.0 ? box({1.0, 0.0, 1.0, 0.0}, inf, a)
                                      : box({0.0, 1.0, 0.0, 1.0}, inf, a);
            value_t const T = 0.5 * J * J * (1.0 + a * a / (Iy + h * h));
            CHECK(std::abs(r[0] - J) < 1e-10);
            CHECK(std::abs(r[1] - T / (0.5 * (1.0 + slip * slip))) < 1e-10);
        }
    }
}
