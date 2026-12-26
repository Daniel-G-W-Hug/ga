// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm> // std::max
#include <array>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "ga/ga_pga.hpp"

/////////////////////////////////////////////////////////////////////////////////////////
// Friction and rolling in the plane: the on_line and rolling_disc constraints of
// closed_loop_system2dp, and stick, slip, rolling and impacts with friction in
// ground_contact2dp -- against closed forms, and against the same scenes built with the
// layer in space, whose bodies then stay in a plane.
/////////////////////////////////////////////////////////////////////////////////////////

namespace friction2d {

using namespace hd::ga;
using namespace hd::ga::pga;

inline constexpr value_t grav = 9.81;

// a ground through the origin whose upward normal is turned by th (counterclockwise)
// against the world's y axis: its direction t = (n.y, -n.x) is (cos th, sin th)
inline bivec2dp ground(value_t th)
{
    return ground_contact2dp::ground_line(O_2dp, vec2dp{std::cos(th), std::sin(th), 1.0});
}

// one free body "b" at c, frame index 1, under the gravity g (world components)
inline closed_loop_system2dp one_body(body2dp const& body, vec2dp const& c, value_t angle,
                                      vec2dp const& v, value_t w, vec2dp const& g)
{
    closed_loop_system2dp cl;
    cl.system().set_gravity(g);
    cl.add_frame(static_frame2dp("W"));
    // (a body's own velocity components are given in its own axes)
    value_t const ca = std::cos(angle), sa = std::sin(angle);
    cl.add_body(
        static_frame2dp("b", c, angle), body,
        kin_state2dp{.vel = vec2dp{ca * v.x + sa * v.y, -sa * v.x + ca * v.y, 0.0},
                     .omega = w},
        0);
    return cl;
}

inline vec2dp origin_of(closed_loop_system2dp& cl, size_t frame = 1)
{
    return unitize(move2dp(O_2dp, cl.system().get_pos_trafo(frame, 0)));
}
inline vec2dp velocity_of(closed_loop_system2dp& cl, size_t frame = 1)
{
    return cl.system().point_velocity(origin_of(cl, frame), frame);
}
inline value_t omega_of(closed_loop_system2dp& cl, size_t frame = 1)
{
    vec2dp const P = origin_of(cl, frame);
    vec2dp const v = cl.system().point_velocity(P, frame);
    return cl.system().point_velocity(vec2dp{P.x, P.y + 1.0, 1.0}, frame).x * -1.0 + v.x;
}

// the time of the first event of a kind, -1 if there is none
inline value_t first(ground_contact2dp const& gc, contact_event2dp k)
{
    for (auto const& e : gc.events())
        if (e.kind == k) return e.t;
    return value_t(-1.0);
}

// The same scene in the plane and in space, for a test that runs on both layers: (x, y)
// there is (x, 0, z) here, a turn by th a turn by -th about y, a disc a ball
struct plane {
    using system = closed_loop_system2dp;
    using layer = ground_contact2dp;
    using event = contact_event2dp;
    static vec2dp at(value_t x, value_t y) { return vec2dp{x, y, 1.0}; }
    static value_t along(vec2dp const& v) { return v.x; }
    static value_t up(vec2dp const& v) { return v.y; }
    static system empty()
    {
        system cl;
        cl.system().set_gravity(vec2dp{0.0, -grav, 0.0});
        cl.add_frame(static_frame2dp("W"));
        return cl;
    }
    // a free body at rest, of the mass m and the moment J
    static void add(system& cl, char const* name, vec2dp const& c, value_t th, value_t m,
                    value_t J)
    {
        cl.add_body(static_frame2dp(name, c, th), make_body_from_inertia(m, J),
                    kin_state2dp{}, 0);
    }
    static layer contacts(system& cl, value_t th) { return layer(cl, ground(th)); }
    static vec2dp position(system& cl, size_t frame)
    {
        return unitize(move2dp(O_2dp, cl.system().get_pos_trafo(frame, 0)));
    }
    static constexpr auto round = contact_kind2dp::disc;
    static constexpr auto rolling = constraint2dp::rolling_disc;
};
struct space {
    using system = closed_loop_system3dp;
    using layer = ground_contact3dp;
    using event = contact_event3dp;
    static vec3dp at(value_t x, value_t y) { return vec3dp{x, 0.0, y, 1.0}; }
    static value_t along(vec3dp const& v) { return v.x; }
    static value_t up(vec3dp const& v) { return v.z; }
    static system empty()
    {
        system cl;
        cl.system().set_gravity(vec3dp{0.0, 0.0, -grav, 0.0});
        cl.add_frame(static_frame3dp("W"));
        return cl;
    }
    static void add(system& cl, char const* name, vec3dp const& c, value_t th, value_t m,
                    value_t J)
    {
        cl.add_body(static_frame3dp(name, c, vec3dp{0.0, -th, 0.0, 0.0}),
                    make_body_from_inertia(m, J, J, J), kin_state3dp{}, 0);
    }
    static layer contacts(system& cl, value_t th)
    {
        return layer(cl, layer::ground_plane(O_3dp,
                                             vec3dp{std::cos(th), 0.0, std::sin(th), 1.0},
                                             vec3dp{0.0, 1.0, 0.0, 1.0}));
    }
    static vec3dp position(system& cl, size_t frame)
    {
        return unitize(move3dp(O_3dp, cl.system().get_pos_trafo(frame, 0)));
    }
    static constexpr auto round = contact_kind3dp::ball;
    static constexpr auto rolling = constraint3dp::rolling_ball;
};

} // namespace friction2d

TEST_SUITE("PGA2DP: friction and rolling")
{
    using namespace hd::ga;
    using namespace hd::ga::pga;
    using namespace friction2d;

    TEST_CASE("pga2dp: closed_loop_system2dp - a point on a line, with friction")
    {
        fmt::println("pga2dp: closed_loop_system2dp - a point on a line, with friction");

        // The on_line constraint keeps a point of frame a on the line through anchor b
        // along frame b's x axis, or at a height above it (1 row). Two free bodies, A's
        // point (0, -0.1) at the height `h` above B's line, B turned and spinning.
        auto build = [](bool active, value_t h) {
            closed_loop_system2dp cl;
            cl.system().set_gravity(vec2dp{});
            cl.add_frame(static_frame2dp("W"));
            cl.add_body(static_frame2dp("B", O_2dp, 0.3),
                        make_body_from_inertia(3.0, 0.25),
                        kin_state2dp{.vel = vec2dp{0.1, -0.2, 0.0}, .omega = 0.7}, 0);
            cl.add_body(static_frame2dp("A", vec2dp{0.05, 0.1 + h, 1.0}),
                        make_body_from_inertia(1.0, 0.01),
                        kin_state2dp{.vel = vec2dp{0.4, -0.2, 0.0}, .omega = -0.4}, 0);
            size_t const c = cl.add_loop_constraint(
                loop_constraint2dp{cl.index_of("A"), vec2dp{0.0, -0.1, 1.0},
                                   cl.index_of("B"), O_2dp, constraint2dp::on_line, h});
            cl.set_loop_active(c, active);
            return std::pair{std::move(cl), c};
        };
        { // the row's velocity G q-dot against the central difference of the residual
          // along the free motion (the row read, not enforced)
            auto at = [&](value_t t) {
                auto [cl, c] = build(true, 0.15);
                for (int i = 0; i < 2000; ++i)
                    cl.system().step(t / 2000.0);
                return std::pair{cl.residual()[0], cl.constraint_rates()[0]};
            };
            value_t const h = 1e-5;
            value_t const fd = (at(0.2 + h).first - at(0.2 - h).first) / (2.0 * h);
            CHECK(std::abs(at(0.2).second - fd) < 1e-10);
            CHECK(std::abs(fd) > 0.1);
        }
        // gliding without friction, on the line and above it: momentum kept, the energy
        // to fourth order
        for (value_t const height : {value_t(0.0), value_t(0.15)}) {
            CAPTURE(height);
            auto run = [&](value_t dt) {
                auto [cl, c] = build(true, height);
                cl.assemble();
                cl.impact(0.0); // the closing velocity removed: a consistent start
                auto momentum = [&cl]() {
                    bivec2dp P{};
                    for (size_t i = 1; i < cl.system().size(); ++i)
                        P = P + cl.system().momentum_world(i);
                    return P;
                };
                value_t const E0 = cl.system().total_energy();
                bivec2dp const P0 = momentum();
                for (int i = 0; i < int(std::lround(1.0 / dt)); ++i)
                    cl.step(dt);
                bivec2dp const P1 = momentum();
                CHECK(cl.residual_norm() < 1e-12);
                return std::pair{std::abs(cl.system().total_energy() - E0),
                                 std::max({std::abs(P1.x - P0.x), std::abs(P1.y - P0.y),
                                           std::abs(P1.z - P0.z)})};
            };
            auto const [e8, p8] = run(8e-3);
            auto const [e4, p4] = run(4e-3);
            CHECK(e8 / e4 > 12.0);
            CHECK(e8 < 1e-9);
            CHECK(p8 < 1e-9);
            CHECK(p4 < 1e-10);
            fmt::println("  gliding, height {}: energy off by {:.1e} / {:.1e}, momentum "
                         "by {:.1e} / {:.1e}",
                         height, e8, e4, p8, p4);
        }
        { // with friction: a point mass slides down a 20 degree slope, mu = 0.2, at the
          // constant g (sin th - mu cos th); the multiplier is the normal force
            value_t const th = 20.0 * pi / 180.0, mu = 0.2, m = 1.0, v0 = 0.5;
            value_t const acc = grav * (std::sin(th) - mu * std::cos(th));
            closed_loop_system2dp cl =
                one_body(make_body_from_inertia(m, 0.01), O_2dp, 0.0,
                         vec2dp{v0 * std::cos(th), -v0 * std::sin(th), 0.0}, 0.0,
                         vec2dp{0.0, -grav, 0.0});
            cl.add_frame(static_frame2dp("slope", O_2dp, -th), 0);
            size_t const c = cl.add_loop_constraint(loop_constraint2dp{
                1, O_2dp, cl.index_of("slope"), O_2dp, constraint2dp::on_line});
            cl.set_loop_friction(c, mu);
            CHECK(cl.loop_friction(c) == mu);
            for (int i = 0; i < 1000; ++i)
                cl.step(1e-3);
            vec2dp const P = origin_of(cl);
            CHECK(std::abs(std::hypot(P.x, P.y) - (v0 + 0.5 * acc)) < 1e-12);
            CHECK(P.x > 0.0);
            CHECK(std::abs(cl.slip_velocity(c) - (v0 + acc)) < 1e-12);
            std::vector<value_t> lam;
            cl.joint_accelerations(&lam);
            CHECK(lam[0] == doctest::Approx(-m * grav * std::cos(th)).epsilon(1e-12));
            CHECK_THROWS_WITH_AS((void)cl.dynamics_response(),
                                 "closed_loop_system2dp::dynamics_response: not with "
                                 "sliding friction active (its solve is not symmetric)",
                                 std::runtime_error);
            // FALSIFICATION: without friction it slides at g sin th
            CHECK(std::hypot(P.x, P.y) < v0 + 0.5 * grav * std::sin(th) - 0.5);
        }
        fmt::println("");
    }

    TEST_CASE("pga2dp: closed_loop_system2dp - a disc rolling on a line")
    {
        fmt::println("pga2dp: closed_loop_system2dp - a disc rolling on a line");

        // A disc touches its line at its lowest point C = P - a n. Rolling holds C's
        // material velocity at zero along the line and its normal (2 rows), only the
        // normal row with a position residual. Exact answers: with I = k m a^2 it rolls
        // down a slope at g sin th / (1 + k): 2/3 for a disc, 1/2 for a hoop.
        value_t const m = 1.0, a = 0.1, th = 20.0 * pi / 180.0;
        auto disc = [&](value_t tilt, value_t k, vec2dp const& v, value_t w,
                        value_t g = grav) {
            closed_loop_system2dp cl =
                one_body(make_body_from_inertia(m, k * m * a * a),
                         vec2dp{a * std::sin(tilt), a * std::cos(tilt), 1.0}, 0.0, v, w,
                         vec2dp{0.0, -g, 0.0});
            cl.add_frame(static_frame2dp("line", O_2dp, -tilt), 0);
            (void)cl.add_loop_constraint(loop_constraint2dp{
                1, O_2dp, cl.index_of("line"), O_2dp, constraint2dp::rolling_disc, a});
            return cl;
        };
        for (value_t const k : {value_t(0.5), value_t(1.0)}) {
            CAPTURE(k);
            value_t err[2];
            for (int j = 0; j < 2; ++j) {
                value_t const dt = (j == 0) ? 2e-3 : 1e-3;
                closed_loop_system2dp cl = disc(th, k, vec2dp{}, 0.0);
                vec2dp const P0 = origin_of(cl);
                for (int i = 0; i < int(std::lround(1.0 / dt)); ++i)
                    cl.step(dt);
                vec2dp const P = origin_of(cl);
                err[j] = std::hypot(P.x - P0.x, P.y - P0.y) -
                         0.5 / (1.0 + k) * grav * std::sin(th);
                CHECK(cl.residual_norm() < 1e-12);
                // rolling: the centre moves at a times the turning rate, clockwise
                vec2dp const v = velocity_of(cl);
                CHECK(std::abs(std::hypot(v.x, v.y) + a * omega_of(cl)) < 1e-12);
                CHECK(std::abs(cl.slip_velocity(0)) < 1e-12);
            }
            CHECK(std::abs(err[1]) < 1e-8);
            CHECK(std::abs(err[0] / err[1]) > 14.0);
            fmt::println("  {} down 20 deg: off g sin th / {} by {:.2e} / {:.2e} m",
                         k == 0.5 ? "disc" : "hoop", 1.0 + k, err[0], err[1]);
        }
        { // on level ground: the velocity and the energy kept
            closed_loop_system2dp cl = disc(0.0, 0.5, vec2dp{1.0, 0.0, 0.0}, -1.0 / a);
            value_t const E0 = cl.system().total_energy();
            for (int i = 0; i < 1000; ++i)
                cl.step(1e-3);
            vec2dp const v = velocity_of(cl);
            CHECK(std::abs(v.x - 1.0) < 1e-10);
            CHECK(std::abs(v.y) < 1e-12);
            CHECK(std::abs(origin_of(cl).x - 1.0) < 1e-8);
            CHECK(std::abs(cl.system().total_energy() - E0) < 1e-10);
        }
        { // the rows along the free motion (read, not enforced): the normal one against
          // the central difference of its residual, the other one is the slip velocity
            auto at = [&](value_t t) {
                closed_loop_system2dp cl =
                    disc(th, 0.5, vec2dp{0.3, 0.2, 0.0}, 2.0, grav);
                for (int i = 0; i < 2000; ++i)
                    cl.system().step(t / 2000.0);
                auto const Gv = cl.constraint_rates();
                return std::array<value_t, 4>{cl.residual()[0], cl.residual()[1],
                                              Gv[0] - cl.slip_velocity(0), Gv[1]};
            };
            value_t const h = 1e-5;
            auto const x = at(0.1);
            value_t const fd = (at(0.1 + h)[1] - at(0.1 - h)[1]) / (2.0 * h);
            CHECK(x[0] == 0.0);
            CHECK(std::abs(x[2]) < 1e-14);
            CHECK(std::abs(x[3] - fd) < 1e-9);
            CHECK(std::abs(fd) > 0.1);
        }
        { // slip_rate against the central difference of slip_velocity: a disc sliding
          // with friction, its centre at its radius above the line
            auto slider = [&](value_t t) {
                closed_loop_system2dp cl = one_body(
                    make_body_from_inertia(m, 0.5 * m * a * a), vec2dp{0.0, a, 1.0}, 0.0,
                    vec2dp{0.8, 0.0, 0.0}, 5.0, vec2dp{0.0, -grav, 0.0});
                size_t const c = cl.add_loop_constraint(
                    loop_constraint2dp{1, O_2dp, 0, O_2dp, constraint2dp::on_line, a});
                cl.set_loop_friction(c, 0.3);
                for (int i = 0; i < 200; ++i)
                    cl.step(t / 200.0);
                cl.sync_accelerations();
                return std::pair{cl.slip_velocity(c), cl.slip_rate(c)};
            };
            value_t const h = 1e-5;
            value_t const fd =
                (slider(0.05 + h).first - slider(0.05 - h).first) / (2.0 * h);
            CHECK(std::abs(slider(0.05).second - fd) < 1e-8);
            // -mu g (1 + 1/k): the friction slows the centre and turns the disc
            CHECK(std::abs(slider(0.05).second + 3.0 * 0.3 * grav) < 1e-10);
        }
        fmt::println("");
    }

    TEST_CASE("pga2dp: ground_contact2dp - stick and slip with Coulomb friction")
    {
        fmt::println("pga2dp: ground_contact2dp - stick and slip with Coulomb friction");

        // A point mass whose contact point is its centre (no lever arm). Four cases with
        // exact answers:
        //   A  at rest on a 20 degree slope, mu = 0.5 > tan 20 deg: stays, to the bit
        //   B  the same with mu = 0.3 < tan 20 deg: slides at g (sin th - mu cos th)
        //   C  launched at v0 = 2 m/s on a level floor, mu = 0.2: sticks at v0 / (mu g)
        //      after v0^2 / (2 mu g)
        //   D  a horizontal force k t, mu_s = 0.5, mu = 0.4: slips at mu_s m g / k; the
        //      force ended at T = 1 s, it sticks at T + v(T) / (mu g)
        value_t const m = 1.0, th = 20.0 * pi / 180.0;
        body2dp const mass = make_body_from_inertia(m, 0.01);
        vec2dp const down{0.0, -grav, 0.0};
        { // A
            closed_loop_system2dp cl = one_body(mass, O_2dp, 0.0, vec2dp{}, 0.0, down);
            ground_contact2dp gc(cl, ground(-th));
            gc.add({.frame = 1, .mu = 0.5});
            gc.engage(0);
            for (int i = 0; i < 1000; ++i)
                gc.step(1e-3);
            vec2dp const P = origin_of(cl);
            CHECK(P.x == 0.0);
            CHECK(P.y == 0.0);
            CHECK(!gc.sliding(0));
            CHECK(gc.events().size() == 1); // the engagement only
        }
        // B, falling to either side, the whole scene -- gravity too -- turned to four
        // headings
        for (value_t const side : {value_t(1.0), value_t(-1.0)})
            for (value_t const psi : {value_t(0.0), value_t(pi / 2.0), value_t(pi),
                                      value_t(365.0 * pi / 180.0)}) {
                CAPTURE(side);
                CAPTURE(psi);
                closed_loop_system2dp cl =
                    one_body(mass, O_2dp, 0.0, vec2dp{}, 0.0,
                             vec2dp{grav * std::sin(psi), -grav * std::cos(psi), 0.0});
                ground_contact2dp gc(cl, ground(psi - side * th));
                gc.add({.frame = 1, .mu = 0.3});
                gc.engage(0);
                REQUIRE(gc.sliding(0)); // the cone cannot hold it: it slides at once
                CHECK(gc.events().back().kind == contact_event2dp::slip);
                CHECK(!gc.events().back().touchdown);
                for (int i = 0; i < 1000; ++i)
                    gc.step(1e-3);
                vec2dp const P = origin_of(cl);
                value_t const acc = grav * (std::sin(th) - 0.3 * std::cos(th));
                // downhill: along t = (cos, sin)(psi - side th), to the scene's side
                value_t const along =
                    P.x * std::cos(psi - side * th) + P.y * std::sin(psi - side * th);
                CHECK(std::abs(along - side * 0.5 * acc) < 1e-12);
                CHECK(std::abs(gc.contact_height(0)) < 1e-12);
                CHECK(gc.normal_force(0) ==
                      doctest::Approx(m * grav * std::cos(th)).epsilon(1e-12));
                // the friction pulls uphill with mu times the normal force
                vec2dp const f = gc.force(0);
                CHECK(std::abs(f.x * std::cos(psi - side * th) +
                               f.y * std::sin(psi - side * th) +
                               side * 0.3 * gc.normal_force(0)) < 1e-12);
            }
        { // C
            value_t const mu = 0.2, v0 = 2.0, ts = v0 / (mu * grav),
                          d = v0 * v0 / (2.0 * mu * grav);
            closed_loop_system2dp cl =
                one_body(mass, O_2dp, 0.0, vec2dp{v0, 0.0, 0.0}, 0.0, down);
            ground_contact2dp gc(cl, ground(0.0));
            gc.add({.frame = 1, .mu = mu});
            gc.engage(0);
            CHECK(gc.sliding(0)); // moving along the ground: engaged sliding
            for (int i = 0; i < 2000; ++i)
                gc.step(1e-3);
            CHECK(std::abs(first(gc, contact_event2dp::stick) - ts) < 1e-9);
            CHECK(std::abs(origin_of(cl).x - d) < 1e-12);
            CHECK(!gc.sliding(0));
            CHECK(std::abs(velocity_of(cl).x) < 1e-12);
            fmt::println("  C: stuck at {:.9f} s (v0 / (mu g) = {:.9f}) after {:.9f} m",
                         first(gc, contact_event2dp::stick), ts, origin_of(cl).x);
        }
        { // D: the force ends between two steps, so that no stage straddles its jump
            value_t const mus = 0.5, mu = 0.4, k = 10.0, T = 1.0;
            value_t const t1 = mus * m * grav / k;
            value_t const vT = k / (2.0 * m) * (T * T - t1 * t1) - mu * grav * (T - t1);
            value_t const t2 = T + vT / (mu * grav);
            closed_loop_system2dp cl = one_body(mass, O_2dp, 0.0, vec2dp{}, 0.0, down);
            cl.system().set_applied_wrench(1, [k](dynamic_system2dp const& q, value_t t) {
                vec2dp const P = unitize(move2dp(O_2dp, q.get_pos_trafo(1, 0)));
                return bivec2dp(wdg(P, vec2dp{k * t, 0.0, 0.0}));
            });
            ground_contact2dp gc(cl, ground(0.0));
            gc.add({.frame = 1, .mu = mu, .mu_static = mus});
            gc.engage(0);
            for (int i = 0; i < 1000; ++i)
                gc.step(1e-3);
            cl.system().set_applied_wrench(1, dynamic_system2dp::wrench_fn{});
            for (int i = 0; i < 2000; ++i)
                gc.step(1e-3);
            REQUIRE(gc.events().size() == 3);
            CHECK(gc.events()[1].kind == contact_event2dp::slip);
            CHECK(gc.events()[2].kind == contact_event2dp::stick);
            CHECK(std::abs(gc.events()[1].t - t1) < 1e-9);
            CHECK(std::abs(gc.events()[2].t - t2) < 1e-9);
            CHECK(!gc.sliding(0));
        }
        fmt::println("");
    }

    TEST_CASE("pga2dp: ground_contact2dp - Painleve's paradox is refused")
    {
        // A uniform rod (mass m, length 2 l) leans at th on a rough floor, its lower end
        // sliding at v along x. No acceleration is consistent with the contact law, or
        // two are, one pressing and one lifting off, once mu > (1 + 3 cos^2 th) / (3 sin
        // th cos th) for the end sliding away (-x, the rod rising toward +x) -- the bound
        // 4/3 at tan th = 2.
        value_t const m = 1.0, l = 0.5, th = std::atan(2.0);
        auto slide = [&](value_t mu, value_t v) {
            closed_loop_system2dp cl =
                one_body(make_body_from_inertia(m, m * l * l / 3.0),
                         vec2dp{l * std::cos(th), l * std::sin(th), 1.0}, th,
                         vec2dp{v, 0.0, 0.0}, 0.0, vec2dp{0.0, -grav, 0.0});
            ground_contact2dp gc(cl, ground(0.0));
            gc.add({.frame = 1, .point_b = vec2dp{-l, 0.0, 1.0}, .mu = mu});
            gc.engage(0);
            for (int i = 0; i < 10; ++i)
                gc.step(1e-3);
        };
        CHECK_NOTHROW(slide(4.0 / 3.0 - 0.01, 0.5));
        CHECK_NOTHROW(slide(4.0 / 3.0 - 0.01, -0.5));
        CHECK_NOTHROW(slide(4.0 / 3.0 + 0.01, 0.5));
        CHECK_THROWS_WITH_AS(slide(4.0 / 3.0 + 0.01, -0.5),
                             "closed_loop_system2dp: the sliding point of constraint 1 "
                             "has no consistent acceleration: its friction is too large "
                             "for the configuration (Painleve's paradox)",
                             std::runtime_error);
    }

    TEST_CASE("pga2dp: ground_contact2dp - a disc slides into rolling")
    {
        fmt::println("pga2dp: ground_contact2dp - a disc slides into rolling");

        // A disc (1/2 m a^2) launched at v0 without spin slides, the friction slowing its
        // centre and turning it, until it rolls: from t = v0 / (3 mu g), after
        // 5 v0^2 / (18 mu g), at 2/3 v0, with 2/3 of its kinetic energy.
        value_t const m = 1.0, a = 0.1, mu = 0.2, v0 = 2.0;
        body2dp const body = make_disc_body(m, a);
        vec2dp const down{0.0, -grav, 0.0};
        ground_contact2dp::spec const rough{.frame = 1,
                                            .point_b = O_2dp,
                                            .kind = contact_kind2dp::disc,
                                            .mu = mu,
                                            .radius = a};
        for (value_t const dir : {value_t(1.0), value_t(-1.0)}) {
            CAPTURE(dir);
            value_t const ts = v0 / (3.0 * mu * grav);
            value_t const ds = 5.0 * v0 * v0 / (18.0 * mu * grav);
            value_t err[2], err_x[2], err_e[2];
            for (int k = 0; k < 2; ++k) {
                value_t const dt = (k == 0) ? 2e-3 : 1e-3;
                int const half = int(std::lround(0.5 / dt));
                closed_loop_system2dp cl =
                    one_body(body, vec2dp{0.0, a, 1.0}, 0.0, vec2dp{dir * v0, 0.0, 0.0},
                             0.0, down);
                ground_contact2dp gc(cl, ground(0.0));
                gc.add(rough);
                CHECK(gc.contact_height(0) == 0.0);
                gc.engage(0);
                CHECK(gc.sliding(0));
                value_t const E0 = cl.system().total_energy();
                for (int i = 0; i < half; ++i)
                    gc.step(dt);
                value_t const E1 = cl.system().total_energy();
                for (int i = 0; i < half; ++i)
                    gc.step(dt);
                vec2dp const P = origin_of(cl), vP = velocity_of(cl);
                vec2dp const vC = cl.system().point_velocity(gc.contact_point(0), 1);
                err[k] = dir * vP.x - 2.0 / 3.0 * v0;
                err_x[k] = dir * P.x - (ds + 2.0 / 3.0 * v0 * (cl.system().time() - ts));
                err_e[k] = (E1 - E0) / (0.5 * m * v0 * v0) + 1.0 / 3.0;
                CHECK(!gc.sliding(0));
                CHECK(gc.events().size() == 3); // engaged, slip, stick
                CHECK(std::abs(first(gc, contact_event2dp::stick) - ts) < 1e-9);
                CHECK(std::hypot(vC.x, vC.y) < 1e-12);
                CHECK(std::abs(P.y - a) < 1e-12);
                CHECK(std::abs(cl.system().total_energy() - E1) < 1e-10);
                CHECK(std::abs(gc.normal_force(0) - m * grav) < 1e-9);
            }
            CHECK(std::abs(err[1]) < 1e-9);
            CHECK(std::abs(err_x[1]) < 1e-8);
            CHECK(std::abs(err_e[1]) < 1e-9);
            CHECK(std::abs(err_x[0] / err_x[1]) > 14.0);
            fmt::println("  launched: its speed off by {:.1e} / {:.1e}, the distance by "
                         "{:.1e} / {:.1e} m, the energy kept by {:.1e} / {:.1e}",
                         err[0], err[1], err_x[0], err_x[1], err_e[0], err_e[1]);
        }
        { // set down spinning in place, w0 a = 2 m/s: friction drives it until it rolls,
          // from t = a w0 / (3 mu g) at a w0 / 3
            value_t const w0 = 2.0 / a;
            closed_loop_system2dp cl =
                one_body(body, vec2dp{0.0, a, 1.0}, 0.0, vec2dp{}, -w0, down);
            ground_contact2dp gc(cl, ground(0.0));
            gc.add(rough);
            gc.engage(0);
            CHECK(gc.sliding(0));
            for (int i = 0; i < 500; ++i)
                gc.step(1e-3);
            CHECK(std::abs(first(gc, contact_event2dp::stick) -
                           a * w0 / (3.0 * mu * grav)) < 1e-9);
            CHECK(std::abs(velocity_of(cl).x - a * w0 / 3.0) < 1e-9);
        }
        { // with backspin w0 = -3 v0 / a the slip is 4 v0; it ends at 4 v0 / (3 mu g),
          // and the disc rolls back at -v0 / 3
            closed_loop_system2dp cl = one_body(body, vec2dp{0.0, a, 1.0}, 0.0,
                                                vec2dp{v0, 0.0, 0.0}, 3.0 * v0 / a, down);
            ground_contact2dp gc(cl, ground(0.0));
            gc.add(rough);
            gc.engage(0);
            for (int i = 0; i < 1500; ++i)
                gc.step(1e-3);
            CHECK(!gc.sliding(0));
            CHECK(std::abs(first(gc, contact_event2dp::stick) -
                           4.0 * v0 / (3.0 * mu * grav)) < 1e-8);
            CHECK(std::abs(velocity_of(cl).x + v0 / 3.0) < 1e-8);
        }
        // from rest on a 20 degree slope, falling to either side: it rolls when
        // mu >= tan th / 3, its friction m g sin th / 3; below, it slides
        value_t const th = 20.0 * pi / 180.0, mu_roll = std::tan(th) / 3.0;
        for (value_t const side : {value_t(1.0), value_t(-1.0)})
            for (value_t const mus : {value_t(0.5), value_t(1.01) * mu_roll,
                                      value_t(0.99) * mu_roll, value_t(0.05)}) {
                CAPTURE(side);
                CAPTURE(mus);
                bool const rolls = mus > mu_roll;
                closed_loop_system2dp cl =
                    one_body(body, vec2dp{side * a * std::sin(th), a * std::cos(th), 1.0},
                             0.0, vec2dp{}, 0.0, down);
                ground_contact2dp gc(cl, ground(-side * th));
                ground_contact2dp::spec sp = rough;
                sp.mu = mus;
                gc.add(sp);
                gc.engage(0);
                CHECK(gc.sliding(0) == !rolls);
                vec2dp const f = gc.force(0);
                value_t const uphill =
                    -side * (f.x * std::cos(th) - side * f.y * std::sin(th));
                CHECK(std::abs(uphill - (rolls ? m * grav * std::sin(th) / 3.0
                                               : mus * m * grav * std::cos(th))) < 1e-12);
                CHECK(std::abs(gc.normal_force(0) - m * grav * std::cos(th)) < 1e-12);
                vec2dp const P0 = origin_of(cl);
                for (int i = 0; i < 500; ++i)
                    gc.step(1e-3);
                vec2dp const P = origin_of(cl);
                value_t const acc = rolls ? 2.0 / 3.0 * grav * std::sin(th)
                                          : grav * (std::sin(th) - mus * std::cos(th));
                CHECK(std::abs(side * (P.x - P0.x) - 0.125 * acc * std::cos(th)) < 1e-9);
                CHECK(gc.sliding(0) == !rolls);
                CHECK(gc.events().size() == (rolls ? 1u : 2u));
            }
        // dropped from 5 cm at v0 without a friction coefficient: it rolls whatever pulls
        // along the ground, plastic and with a restitution
        for (value_t const e : {value_t(0.0), value_t(0.5)}) {
            CAPTURE(e);
            closed_loop_system2dp cl = one_body(body, vec2dp{0.0, a + 0.05, 1.0}, 0.0,
                                                vec2dp{v0, 0.0, 0.0}, 0.0, down);
            ground_contact2dp gc(cl, ground(0.0));
            gc.add({.frame = 1,
                    .kind = contact_kind2dp::disc,
                    .restitution = e,
                    .radius = a});
            value_t const vn = std::sqrt(2.0 * grav * 0.05), t0 = vn / grav;
            while (gc.events().empty())
                gc.step(1e-3);
            value_t const t = cl.system().time(), te = gc.events()[0].t;
            vec2dp const vP = velocity_of(cl);
            CHECK(std::abs(te - t0) < 1e-9);
            CHECK(std::abs(vP.x - 2.0 / 3.0 * v0) < 1e-12);
            CHECK(std::abs(vP.y - (e > 0.0 ? e * vn - grav * (t - te) : 0.0)) < 1e-9);
            CHECK(gc.active(0) == (e == 0.0));
        }
        fmt::println("");
    }

    TEST_CASE("pga2dp: ground_contact2dp - a disc landing with a slip")
    {
        // A disc lands at (v_t, -v_n) without spin. The ground's impulse is (1 + e) m
        // v_n; the friction needs m v_t / 3 to stop the slip, so below
        //
        //     mu* = v_t / (3 (1 + e) v_n)
        //
        // it slides throughout, v_t' = v_t - mu (1 + e) v_n and a w = 2 mu (1 + e) v_n,
        // and above it leaves rolling at 2/3 v_t. Towards both sides, on floors turned to
        // four headings, as a disc and as a point contact.
        value_t const a = 0.1, vt = 2.0, vn = 1.5, e = 0.5;
        value_t const mu_star = vt / (3.0 * (1.0 + e) * vn);
        struct outcome {
            value_t along, up, aw;
            bool active, sliding;
            size_t events;
        };
        auto land = [&](value_t mu, value_t e_in, value_t psi, value_t side, bool disc,
                        value_t g = 0.0) {
            vec2dp const t{std::cos(psi), std::sin(psi), 0.0};
            vec2dp const n{-t.y, t.x, 0.0};
            value_t const h = a + 1e-3;
            closed_loop_system2dp cl = one_body(
                make_disc_body(1.0, a), vec2dp{h * n.x, h * n.y, 1.0}, 0.0,
                vec2dp{side * vt * t.x - vn * n.x, side * vt * t.y - vn * n.y, 0.0}, 0.0,
                vec2dp{-g * n.x, -g * n.y, 0.0});
            ground_contact2dp gc(cl, ground(psi));
            if (disc)
                gc.add({.frame = 1,
                        .kind = contact_kind2dp::disc,
                        .restitution = e_in,
                        .mu = mu,
                        .radius = a});
            else
                gc.add({.frame = 1,
                        .point_b = vec2dp{-a * n.x, -a * n.y, 1.0},
                        .restitution = e_in,
                        .mu = mu});
            while (gc.events().empty())
                gc.step(1e-3);
            vec2dp const v = velocity_of(cl);
            return outcome{side * (v.x * t.x + v.y * t.y),
                           v.x * n.x + v.y * n.y,
                           -side * a * omega_of(cl),
                           gc.active(0),
                           gc.sliding(0),
                           gc.events().size()};
        };
        for (value_t const psi :
             {value_t(0.0), value_t(pi / 2.0), value_t(pi), value_t(365.0 * pi / 180.0)})
            for (value_t const side : {value_t(1.0), value_t(-1.0)})
                for (bool const disc : {true, false})
                    for (value_t const mu :
                         {value_t(0.0), value_t(0.1), value_t(0.99) * mu_star,
                          value_t(1.01) * mu_star, value_t(0.8)}) {
                        CAPTURE(psi);
                        CAPTURE(side);
                        CAPTURE(disc);
                        CAPTURE(mu);
                        auto const r = land(mu, e, psi, side, disc);
                        bool const slides = mu < mu_star;
                        value_t const J = mu * (1.0 + e) * vn;
                        CHECK(std::abs(r.along - (slides ? vt - J : 2.0 / 3.0 * vt)) <
                              1e-10);
                        CHECK(std::abs(r.aw - (slides ? 2.0 * J : 2.0 / 3.0 * vt)) <
                              1e-10);
                        CHECK(std::abs(r.up - e * vn) < 1e-10);
                        CHECK(!r.active);
                        CHECK(r.events == 2);
                    }
        // without a restitution it stays: it slides on below mu*, now v_t / (3 v_n), and
        // rolls above (under gravity: without any load rounding alone would decide)
        auto const s = land(0.1, 0.0, 0.0, 1.0, true);
        CHECK(s.active);
        CHECK(s.sliding);
        CHECK(s.events == 2); // the touchdown and the slip
        CHECK(std::abs(s.along - (vt - 0.1 * vn)) < 1e-10);
        CHECK(std::abs(s.up) < 1e-12);
        auto const q = land(0.8, 0.0, 0.0, 1.0, true, grav);
        CHECK(q.active);
        CHECK(!q.sliding);
        CHECK(q.events == 1);
        CHECK(std::abs(q.along - 2.0 / 3.0 * vt) < 1e-10);
    }

    TEST_CASE("pga2dp: ground_contact2dp - several contacts with friction landing")
    {
        { // two discs at the same instant: each by its own laws, as if alone
            value_t const a = 0.1;
            closed_loop_system2dp cl;
            cl.system().set_gravity(vec2dp{});
            cl.add_frame(static_frame2dp("W"));
            for (int i = 0; i < 2; ++i)
                cl.add_body(
                    static_frame2dp(i ? "b" : "a", vec2dp{value_t(i), a + 1e-3, 1.0}),
                    make_disc_body(1.0, a), kin_state2dp{.vel = vec2dp{2.0, -1.5, 0.0}},
                    0);
            ground_contact2dp gc(cl, ground(0.0));
            gc.add({.frame = 1,
                    .kind = contact_kind2dp::disc,
                    .restitution = 0.5,
                    .mu = 0.1,
                    .radius = a});
            gc.add({.frame = 2,
                    .kind = contact_kind2dp::disc,
                    .restitution = 0.8,
                    .mu = 0.8,
                    .radius = a});
            gc.step(1e-3);
            CHECK(gc.events().size() == 4);
            CHECK(std::abs(velocity_of(cl, 1).x - (2.0 - 0.1 * 1.5 * 1.5)) < 1e-10);
            CHECK(std::abs(velocity_of(cl, 1).y - 0.75) < 1e-10);
            CHECK(std::abs(velocity_of(cl, 2).x - 4.0 / 3.0) < 1e-10);
            CHECK(std::abs(velocity_of(cl, 2).y - 1.2) < 1e-10);
        }
        // a box landing flat on its two corners: both of one body, so the impact sticks
        // along the ground, and it returns e v. Stopping the slide v0 loads the corners
        // unequally, and the push back, e times theirs, turns the box about the corners:
        // w = e m v0 h / (I + m h^2), h the center's height
        value_t const inf = std::numeric_limits<value_t>::infinity();
        for (value_t const mu : {inf, value_t(0.3)}) {
            CAPTURE(mu);
            closed_loop_system2dp cl =
                one_body(make_body_from_inertia(1.0, 0.02), vec2dp{0.0, 0.051, 1.0}, 0.0,
                         vec2dp{0.3, -1.0, 0.0}, 0.0, vec2dp{});
            ground_contact2dp gc(cl, ground(0.0));
            for (value_t const x : {value_t(-0.2), value_t(0.2)})
                gc.add({.frame = 1,
                        .point_b = vec2dp{x, -0.05, 1.0},
                        .restitution = 0.6,
                        .mu = mu});
            while (gc.events().empty())
                gc.step(1e-3);
            value_t const w = 0.6 * 0.3 * 0.05 / (0.02 + 0.05 * 0.05);
            CHECK(std::abs(velocity_of(cl).y - 0.6) < 1e-10);
            CHECK(std::abs(omega_of(cl) - w) < 1e-10);
            CHECK(std::abs(velocity_of(cl).x + 0.05 * w) < 1e-10);
            CHECK(gc.events().size() == 4); // two touchdowns, two lift-offs
        }
    }

    TEST_CASE("pga2dp: ground_contact2dp - a slip that turns back")
    {
        // a point mass launched up a slope at v0 stops after v0 / (g (sin th + mu cos
        // th)); where mu < tan th it slides back down at once, a stick and a slip at the
        // same instant, and nowhere else: a velocity brought to rest keeps a remainder of
        // either sign, which must not decide the next direction
        value_t const v0 = 2.0, mu = 0.2, T = 1.5;
        for (value_t const th : {20.0 * pi / 180.0, -20.0 * pi / 180.0})
            for (value_t const mu_s : {mu, value_t(0.5)}) {
                CAPTURE(th);
                CAPTURE(mu_s);
                value_t const up = (th > 0.0) ? 1.0 : -1.0; // the way uphill
                value_t const sn = std::sin(std::abs(th)), cs = std::cos(th);
                vec2dp const t{std::cos(th), std::sin(th), 0.0};
                closed_loop_system2dp cl =
                    one_body(make_body_from_inertia(1.0, 0.01), O_2dp, 0.0,
                             vec2dp{up * v0 * t.x, up * v0 * t.y, 0.0}, 0.0,
                             vec2dp{0.0, -grav, 0.0});
                ground_contact2dp gc(cl, ground(th));
                gc.add({.frame = 1, .point_b = O_2dp, .mu = mu, .mu_static = mu_s});
                gc.engage(0);
                for (int i = 0; i < 1500; ++i)
                    gc.step(1e-3);
                value_t const t0 = v0 / (grav * (sn + mu * cs));
                value_t const rest = std::max(value_t(0.0), T - t0);
                value_t const back =
                    (mu_s > mu) ? 0.0 : 0.5 * grav * (sn - mu * cs) * rest * rest;
                vec2dp const P = origin_of(cl);
                CHECK(std::abs(up * (P.x * t.x + P.y * t.y) - (0.5 * v0 * t0 - back)) <
                      1e-9);
                CHECK(std::abs(first(gc, contact_event2dp::stick) - t0) < 1e-9);
                // touchdown and slip at the start, then the stick, then the slip back
                REQUIRE(gc.events().size() == (mu_s > mu ? 3u : 4u));
                if (!(mu_s > mu)) {
                    CHECK(gc.events()[3].kind == contact_event2dp::slip);
                    CHECK(gc.events()[3].t == gc.events()[2].t);
                }
            }
    }

    TEST_CASE("pga2dp: ground_contact2dp - several contacts with friction on one body")
    {
        // A box on two or three points: how the ground's force divides among them is not
        // determined, the box's motion is. It rests under a push F = f m g while f < mu
        // and slides as a whole at (f - mu) g beyond; launched, it stops after
        // v0^2 / (2 mu g). Each contact slips and sticks once.
        value_t const mu = 0.5, half = 0.2, h = 0.05;
        auto box = [&](int points, value_t f, value_t v0, value_t mu_k, value_t mu_s,
                       auto&& act) {
            closed_loop_system2dp cl =
                one_body(make_body_from_inertia(1.0, 0.0142), vec2dp{0.0, h, 1.0}, 0.0,
                         vec2dp{v0, 0.0, 0.0}, 0.0, vec2dp{f * grav, -grav, 0.0});
            ground_contact2dp gc(cl, ground(0.0));
            for (int i = 0; i < points; ++i)
                gc.add({.frame = 1,
                        .point_b =
                            vec2dp{-half + 2.0 * half * value_t(i) / value_t(points - 1),
                                   -h, 1.0},
                        .mu = mu_k,
                        .mu_static = mu_s});
            std::vector<size_t> all;
            for (int i = 0; i < points; ++i)
                all.push_back(size_t(i));
            gc.engage(all);
            act(cl, gc);
        };
        auto count = [](ground_contact2dp const& gc, contact_event2dp k) {
            return std::count_if(gc.events().begin(), gc.events().end(),
                                 [k](auto const& e) { return e.kind == k; });
        };
        for (int const points : {2, 3}) {
            CAPTURE(points);
            for (value_t const f : {value_t(0.1), value_t(0.45), value_t(-0.45),
                                    value_t(0.6), value_t(-0.8)}) {
                CAPTURE(f);
                box(points, f, 0.0, mu, mu, [&](auto& cl, auto& gc) {
                    for (int i = 0; i < 400; ++i)
                        gc.step(1e-3);
                    bool const slides = std::abs(f) > mu;
                    value_t const a =
                        slides ? (std::abs(f) - mu) * grav * (f > 0.0 ? 1.0 : -1.0) : 0.0;
                    CHECK(std::abs(velocity_of(cl).x - a * 0.4) < 1e-10);
                    CHECK(std::abs(origin_of(cl).x - 0.5 * a * 0.4 * 0.4) < 1e-10);
                    CHECK(count(gc, contact_event2dp::slip) == (slides ? points : 0));
                    CHECK(count(gc, contact_event2dp::stick) == 0);
                    CHECK(count(gc, contact_event2dp::lift_off) == 0);
                    value_t N = 0.0, F = 0.0;
                    for (int i = 0; i < points; ++i) {
                        N += gc.normal_force(size_t(i));
                        F += gc.force(size_t(i)).x;
                    }
                    CHECK(std::abs(N - grav) < 1e-9);
                    CHECK(std::abs(F - (a - f * grav)) < 1e-9);
                });
            }
            box(points, 0.0, 1.0, 0.2, 0.2, [&](auto& cl, auto& gc) {
                for (int i = 0; i < 800; ++i)
                    gc.step(1e-3);
                CHECK(std::abs(origin_of(cl).x - 1.0 / (2.0 * 0.2 * grav)) < 1e-9);
                CHECK(count(gc, contact_event2dp::slip) == points);
                CHECK(count(gc, contact_event2dp::stick) == points);
                value_t const stop = first(gc, contact_event2dp::stick);
                CHECK(std::abs(stop - 1.0 / (0.2 * grav)) < 1e-9);
                for (auto const& e : gc.events())
                    if (e.kind == contact_event2dp::stick) CHECK(e.t == stop); // together
            });
            // a push growing as 10 t N slips it at mu_static m g / 10 s, all points at
            // once
            box(points, 0.0, 0.0, 0.4, 0.5, [&](auto& cl, auto& gc) {
                cl.system().set_applied_wrench(
                    1, [](dynamic_system2dp const& q, value_t t) {
                        vec2dp const P = unitize(move2dp(O_2dp, q.get_pos_trafo(1, 0)));
                        return bivec2dp(wdg(P, vec2dp{10.0 * t, 0.0, 0.0}));
                    });
                for (int i = 0; i < 700; ++i)
                    gc.step(1e-3);
                value_t const t0 = 0.5 * grav / 10.0, T = 0.7;
                CHECK(count(gc, contact_event2dp::slip) == points);
                for (auto const& e : gc.events())
                    if (e.kind == contact_event2dp::slip)
                        CHECK(std::abs(e.t - t0) < 1e-8);
                CHECK(std::abs(velocity_of(cl).x -
                               (5.0 * (T * T - t0 * t0) - 0.4 * grav * (T - t0))) < 1e-7);
            });
        }
    }

    TEST_CASE("pga2dp: ground_contact2dp - a contact that does not press has no friction")
    {
        // A point mass lifted with its weight and 0.3 N more, which the ground holds back
        // (a pull below the release threshold leaves a contact down; the threshold is
        // raised above the 0.3 N here). The ground's surface does not rub then: sliding,
        // the mass keeps its velocity; at rest, a push of 0.1 N along the ground moves
        // it. A bilateral pin holds from both sides: it rubs with mu times the pull,
        // against the slip, and holds the push.
        value_t const m = 2.0, mu = 0.5, pull = 0.3, push = 0.1;
        for (bool const unilateral : {true, false})
            for (value_t const v0 : {value_t(0.0), value_t(1.0), value_t(-1.0)}) {
                CAPTURE(unilateral);
                CAPTURE(v0);
                value_t const f = (v0 == 0.0) ? push : value_t(0.0);
                closed_loop_system2dp cl =
                    one_body(make_body_from_inertia(m, 0.01), O_2dp, 0.0,
                             vec2dp{v0, 0.0, 0.0}, 0.0, vec2dp{f / m, pull / m, 0.0});
                ground_contact2dp gc(cl, ground(0.0));
                gc.set_release_acceleration(2.0 * pull / m);
                gc.add(
                    {.frame = 1, .point_b = O_2dp, .unilateral = unilateral, .mu = mu});
                gc.engage(0);
                for (int i = 0; i < 200; ++i)
                    gc.step(1e-3);
                value_t const drag = unilateral ? 0.0 : mu * pull / m;
                value_t const a = (v0 == 0.0) ? (unilateral ? f / m : value_t(0.0))
                                              : -drag * (v0 > 0.0 ? 1.0 : -1.0);
                CHECK(gc.active(0));
                CHECK(std::abs(gc.normal_force(0) + pull) < 1e-12);
                CHECK(std::abs(velocity_of(cl).x - (v0 + a * 0.2)) < 1e-12);
                CHECK(std::abs(gc.force(0).x - (m * a - f)) < 1e-12);
            }
        // with the threshold as it comes the mass leaves in the first step, and rises
        closed_loop_system2dp cl = one_body(make_body_from_inertia(m, 0.01), O_2dp, 0.0,
                                            vec2dp{}, 0.0, vec2dp{0.0, pull / m, 0.0});
        ground_contact2dp gc(cl, ground(0.0));
        gc.add({.frame = 1, .point_b = O_2dp, .mu = mu});
        gc.engage(0);
        for (int i = 0; i < 200; ++i)
            gc.step(1e-3);
        CHECK_FALSE(gc.active(0));
        CHECK(std::abs(velocity_of(cl).y - pull / m * 0.199) < 1e-12);
    }

    // two boxes hinged at the height hz, 0.36 wide and 0.1 high, on two corners each, all
    // four rubbing with mu, sliding to the right at v0 (or lying still)
    template <typename Act>
    static void hinged_boxes(value_t hz, value_t m2, value_t mu, value_t v0, Act && act)
    {
        auto plate = [](value_t m) { return make_plate_body(m, 0.36, 0.1); };
        closed_loop_system2dp cl =
            one_body(plate(1.0), vec2dp{-0.2, 0.05, 1.0}, 0.0, vec2dp{v0, 0.0, 0.0}, 0.0,
                     vec2dp{0.0, -grav, 0.0});
        cl.add_revolute_body(static_frame2dp("c", vec2dp{0.4, 0.0, 1.0}), plate(m2),
                             vec2dp{-0.2, hz - 0.05, 1.0}, 0.0, 0.0, 1);
        ground_contact2dp gc(cl, ground(0.0));
        for (size_t const frame : {1, 2})
            for (value_t const x : {value_t(-0.18), value_t(0.18)})
                gc.add({.frame = frame, .point_b = vec2dp{x, -0.05, 1.0}, .mu = mu});
        act(cl, gc);
    }

    TEST_CASE("pga2dp: ground_contact2dp - Painleve's test is for the corners that press")
    {
        // The four corners' heights depend on each other: any three determine the
        // fourth. Sliding on the first three alone, the pair jams (Painleve's paradox),
        // on the first two and the last it does not, and that is how all four carry the
        // load: the pair slides as one body, braked by mu g.
        value_t const mu = 0.33, hz = 0.08, v0 = 0.5, dt = 1e-3;
        for (value_t const m2 : {value_t(0.4), value_t(1.2)}) {
            CAPTURE(m2);
            hinged_boxes(hz, m2, mu, v0, [&](auto&, auto& gc) {
                CHECK_THROWS_WITH_AS(gc.engage({0, 1, 2}),
                                     doctest::Contains("Painleve's paradox"),
                                     std::runtime_error);
            });
            for (std::vector<size_t> const& on :
                 {std::vector<size_t>{0, 1, 3}, std::vector<size_t>{0, 1, 2, 3}})
                hinged_boxes(hz, m2, mu, v0, [&](auto& cl, auto& gc) {
                    gc.engage(on);
                    for (int i = 0; i < 100; ++i)
                        gc.step(dt);
                    value_t const v = v0 - mu * grav * 0.1;
                    for (size_t const frame : {1, 2}) {
                        CHECK(std::abs(velocity_of(cl, frame).x - v) < 1e-10);
                        CHECK(std::abs(origin_of(cl, frame).y - 0.05) < 1e-10);
                    }
                });
        }
        // a rod sliding on its foot that is refused with one contact is refused with two
        // at the same point as well
        for (int const contacts : {1, 2}) {
            CAPTURE(contacts);
            value_t const al = 1.0, L = 1.0;
            closed_loop_system2dp cl =
                one_body(make_body_from_inertia(1.0, 1.0 / 12.0),
                         vec2dp{0.5 * L * std::cos(al), 0.5 * L * std::sin(al), 1.0}, al,
                         vec2dp{-1.0, 0.0, 0.0}, 0.0, vec2dp{0.0, -grav, 0.0});
            ground_contact2dp gc(cl, ground(0.0));
            std::vector<size_t> all;
            for (int i = 0; i < contacts; ++i)
                all.push_back(gc.add(
                    {.frame = 1, .point_b = vec2dp{-0.5 * L, 0.0, 1.0}, .mu = 2.0}));
            CHECK_THROWS_AS(gc.engage(all), std::runtime_error);
        }
    }

    TEST_CASE("detail::slip_ends - a contact at the limit of its static friction")
    {
        // Two feet of a frame: one slides, the other is on the verge of slipping, where
        // static friction would still hold it if the first one's force were what it is
        // once it slides. Taken literally the two answers follow each other for ever; it
        // slides, and both forces and accelerations fit together.
        hd::ga::detail::slip_response<value_t> r;
        r.a0 = {-4.61597955, -0.916509832};
        r.N0 = {8.10808652, 7.57324697};
        r.D = {1.63189112, -0.6570641, -0.6570641, 2.06876525};
        r.E = {-0.733483054, -0.029279302, 0.142143447, 0.733483054};
        value_t const mu[2] = {0.183387, 0.125051}, dt = 1.0;
        std::vector<hd::ga::detail::slip_end<value_t>> c(2);
        c[0] = {.v = {-0.228, 0.0},
                .mu = mu[0],
                .mu_rest = mu[0],
                .dir = {-1.0, 0.0},
                .fixed = true};
        c[1] = {.mu = mu[1], .mu_rest = 0.15006, .dir = {-1.0, 0.0}};
        hd::ga::detail::slip_ends(r, c, dt);
        CHECK(c[1].slides);
        value_t const p[2] = {mu[0] * c[0].N * c[0].dir[0], mu[1] * c[1].N * c[1].dir[0]};
        for (size_t i : {0, 1})
            CHECK(std::abs(c[i].N -
                           (r.N0[i] + r.E[2 * i] * p[0] + r.E[2 * i + 1] * p[1])) < 1e-9);
        CHECK((r.a0[1] - r.D[2] * p[0] - r.D[3] * p[1]) * c[1].dir[0] > 0.0);
    }

    TEST_CASE("pga2dp: ground_contact2dp - random scenes with friction")
    {
        fmt::println("pga2dp: ground_contact2dp - random scenes with friction");

        // A box on two to four points of its edge, two hinged boxes on two corners each,
        // and two legs hinged at the top with a spring between them; on a slope, at rest
        // or sliding, pushed or not, every contact with its own friction. No scene may
        // stop with an error or pile up events, an unpushed one never gains energy, and
        // the motion does not depend on the step.
        auto run = [](int kind, unsigned seed, int k, value_t& gain, size_t& events) {
            std::mt19937 gen(seed);
            value_t r[24];
            for (value_t& x : r)
                x = value_t(gen()) /
                    value_t(4294967296.0); // (the same on every platform)
            value_t const sl = 0.4 * (r[0] - 0.5);
            value_t const v = (r[1] < 0.2) ? value_t(0.0) : 1.2 * (r[1] - 0.6);
            value_t const F = (r[2] < 0.5) ? value_t(0.0) : 8.0 * (r[3] - 0.5);
            vec2dp const g{grav * std::sin(sl), -grav * std::cos(sl), 0.0};
            closed_loop_system2dp cl;
            std::vector<std::pair<size_t, vec2dp>> points;
            if (kind == 0) {
                cl = one_body(make_plate_body(1.0, 0.4, 0.2), vec2dp{0.0, 0.1, 1.0}, 0.0,
                              vec2dp{v, 0.0, 0.0}, 0.0, g);
                int const n = 2 + int(r[4] * 3.0);
                for (int i = 0; i < n; ++i)
                    points.push_back({1, vec2dp{(i == 0)   ? value_t(-0.2)
                                                : (i == 1) ? value_t(0.2)
                                                           : -0.15 + 0.3 * r[5 + i],
                                                -0.1, 1.0}});
            }
            else if (kind == 1) {
                cl = one_body(make_plate_body(1.0, 0.36, 0.1), vec2dp{-0.2, 0.05, 1.0},
                              0.0, vec2dp{v, 0.0, 0.0}, 0.0, g);
                cl.add_revolute_body(static_frame2dp("c", vec2dp{0.4, 0.0, 1.0}),
                                     make_plate_body(0.3 + r[5], 0.36, 0.1),
                                     vec2dp{-0.2, 0.05 * (2.0 * r[6] - 1.0), 1.0}, 0.0,
                                     0.0, 1);
                for (size_t const f : {1, 2})
                    for (value_t const x : {value_t(-0.18), value_t(0.18)})
                        points.push_back({f, vec2dp{x, -0.05, 1.0}});
            }
            else {
                // feet at (-d, 0) and (d, 0), the hinge at (0, h)
                value_t const h = 0.4, d = 0.15 + 0.25 * r[5], L = std::hypot(h, d);
                value_t const al = std::atan2(h, d);
                cl = one_body(make_body_from_inertia(1.0, L * L / 12.0),
                              vec2dp{-0.5 * d, 0.5 * h, 1.0}, al, vec2dp{v, 0.0, 0.0},
                              0.0, g);
                cl.add_revolute_body(
                    static_frame2dp("c", vec2dp{d * std::cos(al), -d * std::sin(al), 1.0},
                                    pi - 2.0 * al),
                    make_body_from_inertia(0.3 + r[6], L * L / 12.0),
                    vec2dp{0.5 * L, 0.0, 1.0}, 0.0, 0.0, 1);
                cl.system().set_joint_spring_damper(2, 200.0 * r[7], 2.0 * r[8], 0.0);
                for (size_t const f : {1, 2})
                    points.push_back({f, vec2dp{-0.5 * L, 0.0, 1.0}});
            }
            if (F != 0.0)
                cl.system().set_applied_wrench(1, [F, r9 = r[9]](value_t) {
                    return bivec2dp(wdg(vec2dp{0.0, 0.1 * r9, 1.0}, vec2dp{F, 0.0, 0.0}));
                });
            ground_contact2dp gc(cl, ground(0.0));
            std::vector<size_t> all;
            for (size_t i = 0; i < points.size(); ++i) {
                value_t const mu = 0.05 + 0.45 * ((r[10] < 0.3) ? r[12] : r[12 + i]);
                all.push_back(gc.add({.frame = points[i].first,
                                      .point_b = points[i].second,
                                      .mu = mu,
                                      .mu_static = (r[11] < 0.5) ? 1.2 * mu : mu}));
                REQUIRE(std::abs(gc.contact_height(i)) < 1e-12);
            }
            gc.engage(all);
            value_t E = cl.system().total_energy();
            gain = 0.0;
            for (int i = 0; i < 200 * k; ++i) {
                gc.step(1e-3 / k);
                value_t const now = cl.system().total_energy();
                if (F == 0.0) gain = std::max(gain, now - E);
                E = now;
            }
            events = gc.events().size() - points.size();
            return std::pair{origin_of(cl),
                             move2dp(e1_2dp, cl.system().get_pos_trafo(1, 0))};
        };
        value_t worst = 0.0;
        size_t most = 0;
        for (int kind = 0; kind < 3; ++kind)
            for (unsigned seed = 1; seed <= 30; ++seed) {
                CAPTURE(kind);
                CAPTURE(seed);
                value_t gain = 0.0;
                size_t events = 0, finer = 0;
                auto const [P1, d1] = run(kind, seed, 1, gain, events);
                CHECK(gain < 1e-10);
                CHECK(events < 40);
                most = std::max(most, events);
                if (seed > 10) continue;
                auto const [P2, d2] = run(kind, seed, 2, gain, finer);
                worst = std::max({worst, std::abs(P1.x - P2.x), std::abs(P1.y - P2.y),
                                  std::abs(d1.y - d2.y)});
            }
        CHECK(worst < 1e-7);
        fmt::println("  90 scenes, at most {} events, off by {:.1e} at half the step",
                     most, worst);
    }

    TEST_CASE("detail::cones_admit - whether forces inside friction cones add up")
    {
        using cone = hd::ga::detail::force_cone<value_t>;
        using vec = std::vector<value_t>;
        value_t const tol =
            std::max(value_t(1e-10), 1e3 * std::numeric_limits<value_t>::epsilon());
        value_t const in = 1.0 - 1e4 * tol, out = 1.0 + 1e4 * tol;
        { // one contact in the plane, Q = (along, normal)
            std::vector<cone> const c{{vec{0.0, 1.0}, {vec{1.0, 0.0}}, 0.3}};
            for (value_t const s : {value_t(1.0), value_t(-1.0)}) {
                CHECK(
                    hd::ga::detail::cones_admit(vec{s * 0.3 * in, 1.0}, {}, {}, c, tol));
                CHECK(!hd::ga::detail::cones_admit(vec{s * 0.3 * out, 1.0}, {}, {}, c,
                                                   tol));
            }
            CHECK(!hd::ga::detail::cones_admit(vec{0.0, -1.0}, {}, {}, c, tol)); // a pull
            CHECK(hd::ga::detail::cones_admit(vec{0.0, 0.0}, {}, {}, c, tol));
            // a free column takes any part of Q, a push only one sign
            CHECK(hd::ga::detail::cones_admit(vec{5.0, -1.0}, {vec{1.0, -1.0}}, {}, c,
                                              tol));
            CHECK(
                hd::ga::detail::cones_admit(vec{5.0, 1.0}, {}, {vec{1.0, 0.0}}, c, tol));
            CHECK(!hd::ga::detail::cones_admit(vec{-5.0, 1.0}, {}, {vec{1.0, 0.0}}, c,
                                               tol));
        }
        { // a box on two corners, twice as high as wide, Q = (along, up, moment about the
          // ground's middle): it holds up to f = mu though one corner alone would not,
          // and beyond f = w / h it tips
            value_t const w = 0.1, h = 0.2;
            auto corners = [&](value_t mu) {
                return std::vector<cone>{{vec{0.0, 1.0, -w}, {vec{1.0, 0.0, 0.0}}, mu},
                                         {vec{0.0, 1.0, w}, {vec{1.0, 0.0, 0.0}}, mu}};
            };
            auto holds = [&](value_t f, value_t mu) { // against F = f to the right at h
                return hd::ga::detail::cones_admit(vec{-f, 1.0, f * h}, {}, {},
                                                   corners(mu), tol);
            };
            CHECK(holds(0.45, 0.5));
            CHECK(holds(0.3 * in, 0.3));
            CHECK(!holds(0.3 * out, 0.3));
            CHECK(holds(0.5 * in, 0.9));
            CHECK(!holds(0.5 * out, 0.9));
        }
        // the round cone in space, Q = (x, y, normal): the edge lies between the four the
        // search starts with
        for (value_t const al :
             {value_t(0.0), value_t(0.3), value_t(0.78), value_t(2.5), value_t(-1.1)}) {
            CAPTURE(al);
            std::vector<cone> const c{
                {vec{0.0, 0.0, 1.0}, {vec{1.0, 0.0, 0.0}, vec{0.0, 1.0, 0.0}}, 0.4}};
            auto at = [&](value_t f) {
                return vec{0.4 * f * std::cos(al), 0.4 * f * std::sin(al), 1.0};
            };
            CHECK(hd::ga::detail::cones_admit(at(in), {}, {}, c, tol));
            CHECK(!hd::ga::detail::cones_admit(at(out), {}, {}, c, tol));
        }
    }

    TEST_CASE("pga2dp / pga3dp: friction scenes in the plane and in space agree")
    {
        fmt::println("pga2dp / pga3dp: friction scenes in the plane and in space agree");

        // The layer in space, given a scene that is symmetric about a plane, stays in it:
        // the same bodies, contacts and laws must then give the same events and the same
        // motion in both dimensions. (x, y) in the plane is (x, 0, z) in space, a turn by
        // th there a turn by -th about y here, a disc a ball with the disc's moment.
        struct contact_of {
            size_t frame;
            vec2dp point;
            value_t e, mu, mu_s, radius; // radius > 0: a disc
        };
        struct scene {
            char const* name;
            value_t slope;
            value_t m, I;
            vec2dp c;
            value_t angle;
            vec2dp v; // in the body's own axes
            value_t w;
            bool arm; // a second body hinged to the first
            std::vector<contact_of> contacts;
            int steps;
            value_t tol;
        };
        value_t const inf = std::numeric_limits<value_t>::infinity();
        auto corners = [](value_t e, value_t mu, value_t mu_s) {
            std::vector<contact_of> c;
            for (value_t const x : {value_t(-0.2), value_t(0.2)})
                for (value_t const y : {value_t(-0.1), value_t(0.1)})
                    c.push_back({1, vec2dp{x, y, 1.0}, e, mu, mu_s, 0.0});
            return c;
        };
        std::vector<scene> const scenes{
            {"a disc with backspin bouncing down a slope",
             -0.2,
             1.0,
             0.005,
             vec2dp{0.0, 0.5, 1.0},
             0.0,
             vec2dp{1.0, 0.0, 0.0},
             30.0,
             false,
             {{1, O_2dp, 0.6, 0.15, 0.25, 0.1}},
             1500,
             1e-8},
            {"a box tumbling on a rough floor", 0.0, 1.0, 0.0167, vec2dp{0.0, 0.6, 1.0},
             0.4, vec2dp{1.5, 0.0, 0.0}, -4.0, false, corners(0.3, 0.4, 0.5), 1200, 1e-6},
            {"a rod sliding off its foot",
             0.0,
             1.0,
             1.0 / 12.0,
             vec2dp{0.25, 0.4330127018922193, 1.0},
             pi / 3.0,
             vec2dp{},
             0.0,
             false,
             {{1, vec2dp{-0.5, 0.0, 1.0}, 0.0, 0.2, 0.3, 0.0},
              {1, vec2dp{0.5, 0.0, 1.0}, 0.0, 0.2, 0.3, 0.0}},
             1000,
             1e-8},
            {"a hinged pair landing on a slope",
             0.15,
             1.0,
             0.01,
             vec2dp{0.0, 0.7, 1.0},
             -1.2,
             vec2dp{0.0, -0.5, 0.0},
             0.0,
             true,
             {{1, vec2dp{0.4, 0.0, 1.0}, 0.2, 0.3, 0.3, 0.0},
              {2, vec2dp{0.4, 0.0, 1.0}, 0.0, 0.5, 0.6, 0.0},
              {2, vec2dp{-0.4, 0.0, 1.0}, 0.0, inf, -1.0, 0.0}},
             800,
             1e-6},
        };
        for (auto const& s : scenes) {
            CAPTURE(std::string(s.name));
            closed_loop_system2dp cl2;
            cl2.system().set_gravity(vec2dp{0.0, -grav, 0.0});
            cl2.add_frame(static_frame2dp("W"));
            cl2.add_body(static_frame2dp("b", s.c, s.angle),
                         make_body_from_inertia(s.m, s.I),
                         kin_state2dp{.vel = s.v, .omega = s.w}, 0);
            closed_loop_system3dp cl3;
            cl3.system().set_gravity(vec3dp{0.0, 0.0, -grav, 0.0});
            cl3.add_frame(static_frame3dp("W"));
            cl3.add_body(static_frame3dp("b", vec3dp{s.c.x, 0.0, s.c.y, 1.0},
                                         vec3dp{0.0, -s.angle, 0.0, 0.0}),
                         make_body_from_inertia(s.m, s.I, s.I, s.I),
                         kin_state3dp{.vel = vec3dp{s.v.x, 0.0, s.v.y, 0.0},
                                      .omega = vec3dp{0.0, -s.w, 0.0, 0.0}},
                         0);
            if (s.arm) {
                // hinged at the first body's end (-0.4, 0), its own (-0.4, 0) there
                value_t const ca = std::cos(2.0), sa = std::sin(2.0);
                cl2.add_revolute_body(
                    static_frame2dp("arm", vec2dp{-0.4 + 0.4 * ca, 0.4 * sa, 1.0}, 2.0),
                    make_body_from_inertia(0.5, 0.02), vec2dp{-0.4, 0.0, 1.0}, 0.0, 0.0,
                    1);
                cl3.add_revolute_body(
                    static_frame3dp("arm", vec3dp{-0.4 + 0.4 * ca, 0.0, 0.4 * sa, 1.0},
                                    vec3dp{0.0, -2.0, 0.0, 0.0}),
                    make_body_from_inertia(0.5, 0.02, 0.02, 0.02),
                    vec3dp{-0.4, 0.0, 0.0, 1.0}, vec3dp{0.0, -1.0, 0.0, 0.0}, 0.0, 0.0,
                    1);
            }
            ground_contact2dp gc2(cl2, ground(s.slope));
            ground_contact3dp gc3(
                cl3, ground_contact3dp::ground_plane(
                         O_3dp, vec3dp{std::cos(s.slope), 0.0, std::sin(s.slope), 1.0},
                         vec3dp{0.0, 1.0, 0.0, 1.0}));
            for (auto const& c : s.contacts) {
                bool const round = c.radius > 0.0;
                gc2.add({.frame = c.frame,
                         .point_b = c.point,
                         .kind = round ? contact_kind2dp::disc : contact_kind2dp::point,
                         .restitution = c.e,
                         .mu = c.mu,
                         .mu_static = c.mu_s,
                         .radius = c.radius});
                gc3.add({.frame = c.frame,
                         .point_b = vec3dp{c.point.x, 0.0, c.point.y, 1.0},
                         .kind = round ? contact_kind3dp::ball : contact_kind3dp::point,
                         .restitution = c.e,
                         .mu = c.mu,
                         .mu_static = c.mu_s,
                         .radius = c.radius});
            }
            value_t off = 0.0, force_off = 0.0;
            for (int i = 0; i < s.steps; ++i) {
                gc2.step(1e-3);
                gc3.step(1e-3);
                for (size_t f = 1; f < cl2.system().size(); ++f)
                    for (vec2dp const& p : {O_2dp, vec2dp{0.2, 0.1, 1.0}}) {
                        vec2dp const A =
                            unitize(move2dp(p, cl2.system().get_pos_trafo(f, 0)));
                        vec3dp const B =
                            unitize(move3dp(vec3dp{p.x, 0.0, p.y, 1.0},
                                            cl3.system().get_pos_trafo(f, 0)));
                        off = std::max(off, std::hypot(A.x - B.x, B.y, A.y - B.z));
                    }
                for (size_t c = 0; c < s.contacts.size(); ++c)
                    if (gc2.active(c) && gc3.active(c))
                        force_off = std::max(force_off,
                                             std::hypot(gc2.force(c).x - gc3.force(c).x,
                                                        gc2.force(c).y - gc3.force(c).z));
            }
            CHECK(off < s.tol);
            REQUIRE(gc2.events().size() == gc3.events().size());
            value_t t_off = 0.0;
            std::array<int, 4> kinds{};
            for (size_t i = 0; i < gc2.events().size(); ++i) {
                auto const& e2 = gc2.events()[i];
                auto const& e3 = gc3.events()[i];
                CHECK(e2.contact == e3.contact);
                CHECK(int(e2.kind) == int(e3.kind));
                CHECK(e2.touchdown == (e2.kind == contact_event2dp::touchdown));
                t_off = std::max(t_off, std::abs(e2.t - e3.t));
                ++kinds[size_t(e2.kind)];
            }
            CHECK(t_off < s.tol);
            fmt::println("  {}: {} touchdowns, {} lift-offs, {} slips, {} sticks; the "
                         "motion off by {:.1e} m, the times by {:.1e} s, the forces by "
                         "{:.1e} N",
                         s.name, kinds[0], kinds[1], kinds[2], kinds[3], off, t_off,
                         force_off);
        }
        fmt::println("");
    }

    TEST_CASE("pga2dp / pga3dp: contacts placed one at a time")
    {
        fmt::println("pga2dp / pga3dp: contacts placed one at a time");

        // A box set on the ground corner by corner, engage(i) after engage(i): held by
        // one corner alone it would turn about it, which takes a friction force of
        // b h / (J/m + h^2) times the normal force (b the corner's distance along the
        // ground, h the centre's height, J the moment about the centre). Below that
        // coefficient the first corner slides, until the second one, placed at the same
        // instant, holds the box: this slip never happened and is no event. The events
        // are then the touchdowns alone, as if the corners had been placed together.
        value_t const b = 0.2, h = 0.05, m = 1.0, J = 0.0142;
        value_t const limit = b * h / (J / m + h * h);
        auto check = [&](auto dimension) {
            using D = decltype(dimension);
            using event = typename D::event;
            auto box = [&](value_t th) {
                typename D::system cl = D::empty();
                D::add(cl, "b", D::at(-h * std::sin(th), h * std::cos(th)), th, m, J);
                return cl;
            };
            auto corner = [&](value_t x, value_t mu) {
                typename D::layer::spec s;
                s.frame = 1;
                s.point_b = D::at(x, -h);
                s.mu = mu;
                return s;
            };
            // the events in their order, as (kind, contact)
            auto told = [](typename D::layer const& gc) {
                std::vector<std::pair<event, size_t>> v;
                for (auto const& e : gc.events())
                    v.push_back({e.kind, e.contact});
                return v;
            };
            using list = std::vector<std::pair<event, size_t>>;

            for (value_t const mu :
                 {value_t(0.3), value_t(limit * 0.999), value_t(limit * 1.001)})
                for (size_t const one : {size_t(0), size_t(1)}) {
                    CAPTURE(mu);
                    CAPTURE(one);
                    size_t const two = 1 - one;
                    auto cl = box(0.0);
                    auto gc = D::contacts(cl, 0.0);
                    gc.add(corner(-b, mu));
                    gc.add(corner(b, mu));
                    gc.engage(one);
                    bool const slides = mu < limit;
                    CHECK(gc.sliding(one) == slides);
                    CHECK(told(gc) ==
                          (slides ? list{{event::touchdown, one}, {event::slip, one}}
                                  : list{{event::touchdown, one}}));
                    gc.engage(two);
                    list const both{{event::touchdown, one}, {event::touchdown, two}};
                    CHECK(told(gc) == both);
                    CHECK(!gc.sliding(one));
                    CHECK(!gc.sliding(two));
                    for (int i = 0; i < 100; ++i)
                        gc.step(1e-3);
                    CHECK(told(gc) == both); // and it stands there
                    auto const P = D::position(cl, 1);
                    CHECK(std::abs(D::along(P)) < 1e-12);
                    CHECK(std::abs(D::up(P) - h) < 1e-12);
                }
            { // On a slope both corners slide whatever the other does: each slip stays,
              // and the box slides down with g (sin th - mu cos th).
                value_t const th = 0.4, mu = 0.2, t = 0.1;
                auto cl = box(th);
                auto gc = D::contacts(cl, th);
                gc.add(corner(-b, mu));
                gc.add(corner(b, mu));
                gc.engage(0);
                gc.engage(1);
                list const slips{{event::touchdown, 0},
                                 {event::slip, 0},
                                 {event::touchdown, 1},
                                 {event::slip, 1}};
                CHECK(told(gc) == slips);
                auto const P0 = D::position(cl, 1);
                for (int i = 0; i < 100; ++i)
                    gc.step(1e-3);
                CHECK(told(gc) == slips);
                auto const P = D::position(cl, 1);
                value_t const d = 0.5 * grav * (std::sin(th) - mu * std::cos(th)) * t * t;
                CHECK(std::abs(D::along(P) - D::along(P0) + d * std::cos(th)) < 1e-12);
                CHECK(std::abs(D::up(P) - D::up(P0) + d * std::sin(th)) < 1e-12);
            }
            { // A slip of an earlier instant did happen. The box slides on one corner for
              // 10 ms and is set back, at rest, on both: the slip stays in the record,
              // and the corner sticks now.
                auto cl = box(0.0);
                auto gc = D::contacts(cl, 0.0);
                gc.add(corner(-b, 0.3));
                auto const M0 = cl.system().joint_motor(1);
                std::vector<value_t> const at_rest(cl.system().joint_rates(1).size());
                gc.engage(0);
                for (int i = 0; i < 10; ++i)
                    gc.step(1e-3);
                value_t const now = cl.system().time();
                cl.system().set_joint_motor(1, M0);
                cl.system().set_joint_rates(1, at_rest);
                gc.add(corner(b, 0.3));
                gc.engage(1);
                CHECK(told(gc) == list{{event::touchdown, 0},
                                       {event::slip, 0},
                                       {event::touchdown, 1},
                                       {event::stick, 0}});
                CHECK(gc.events()[1].t == 0.0);
                CHECK(gc.events().back().t == now);
                CHECK(!gc.sliding(0));
            }
        };
        check(plane{});
        check(space{});
        fmt::println("  one corner alone slides below mu = {:.6f}; with the other one "
                     "placed too, two touchdowns and no slip",
                     limit);
        fmt::println("");
    }

    TEST_CASE("pga2dp / pga3dp: the rolling loop behind a disc or a ball")
    {
        fmt::println("pga2dp / pga3dp: the rolling loop behind a disc or a ball");

        // roll_loop(i) is the constraint contact i rolls on. Its multipliers, found at
        // constraint_row_offset(roll_loop(i)), are the negative contact force along the
        // ground and along its normal: two bodies of different mass on a slope, each at
        // its own rows. A body with J = k m a^2 rolling down from rest needs the friction
        // m g sin th k / (1 + k), and presses with m g cos th.
        value_t const a = 0.05, th = 0.3;
        auto check = [&](auto dimension, value_t k, size_t rows) {
            using D = decltype(dimension);
            size_t constexpr none = size_t(-1);
            std::array<value_t, 2> const mass{0.17, 0.4};
            value_t const need = k / (1.0 + k) * std::tan(th);
            for (value_t const mu : {std::numeric_limits<value_t>::infinity(),
                                     value_t(need * 1.001), value_t(need * 0.999)}) {
                CAPTURE(mu);
                bool const rolls = mu > need;
                typename D::system cl = D::empty();
                for (size_t i = 0; i < 2; ++i)
                    D::add(cl, i ? "second" : "first",
                           D::at(value_t(i) * std::cos(th) - a * std::sin(th),
                                 value_t(i) * std::sin(th) + a * std::cos(th)),
                           0.0, mass[i], k * mass[i] * a * a);
                auto gc = D::contacts(cl, th);
                for (size_t i = 0; i < 2; ++i) {
                    typename D::layer::spec s;
                    s.frame = i + 1;
                    s.kind = D::round;
                    s.radius = a;
                    s.mu = mu;
                    gc.add(s);
                }
                // a point contact has no such loop (this one stays off the ground)
                typename D::layer::spec corner;
                corner.frame = 2;
                corner.point_b = D::at(0.0, 2.0 * a);
                gc.add(corner);
                CHECK(gc.roll_loop(2) == none);
                CHECK(gc.roll_loop(0) != gc.roll_loop(1));
                for (size_t i = 0; i < 2; ++i) {
                    size_t const loop = gc.roll_loop(i);
                    REQUIRE(loop != none);
                    CHECK(cl.loop(loop).type == D::rolling);
                    CHECK(cl.loop(loop).frame_a == i + 1);
                    CHECK(cl.loop(loop).length == a);
                    CHECK(!cl.loop_active(loop));
                }
                gc.engage({0, 1});
                std::vector<value_t> lambda;
                cl.joint_accelerations(&lambda);
                for (size_t i = 0; i < 2; ++i) {
                    CAPTURE(i);
                    CHECK(cl.loop_active(gc.roll_loop(i)) == rolls);
                    CHECK(!cl.loop_active(gc.pin_loop(i))); // it rolls instead
                    CHECK(gc.sliding(i) == !rolls);
                    if (!rolls) continue;
                    size_t const row = cl.constraint_row_offset(gc.roll_loop(i));
                    CHECK(row == i * rows);
                    REQUIRE(lambda.size() == 2 * rows);
                    value_t const W = mass[i] * grav;
                    CHECK(std::abs(lambda[row] + W * std::sin(th) * k / (1.0 + k)) <
                          1e-12);
                    CHECK(std::abs(lambda[row + rows - 1] + W * std::cos(th)) < 1e-12);
                    if (rows == 3) // in space the second row is across the slope
                        CHECK(std::abs(lambda[row + 1]) < 1e-12);
                    // the force on the body is the negative of them
                    auto const F = gc.force(i);
                    CHECK(std::abs(D::along(F) + lambda[row] * std::cos(th) -
                                   lambda[row + rows - 1] * std::sin(th)) < 1e-12);
                    CHECK(std::abs(D::up(F) + lambda[row] * std::sin(th) +
                                   lambda[row + rows - 1] * std::cos(th)) < 1e-12);
                }
            }
        };
        check(plane{}, 0.5, 2); // a disc
        check(space{}, 0.4, 3); // a solid ball
        fmt::println("");
    }
}
