// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm> // std::count_if, std::max
#include <cmath>
#include <limits>
#include <random>
#include <vector>

#include "ga/ga_pga.hpp"

/////////////////////////////////////////////////////////////////////////////////////////
// Friction in ground_contact3dp where a slip changes its direction, where several
// contacts belong to one body, and where a slip starts: the events a scene has whatever
// the step size, and the motions of closed forms. (Stick, slip and rolling of a single
// contact are in ga_appl3dp_mechanics_test.hpp, the plane against space in
// ga_appl2dp_friction_test.hpp.)
/////////////////////////////////////////////////////////////////////////////////////////

namespace friction3d {

using namespace hd::ga;
using namespace hd::ga::pga;

inline constexpr value_t grav = 9.81;

inline trivec3dp floor()
{
    return ground_contact3dp::ground_plane(O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0},
                                           vec3dp{0.0, 1.0, 0.0, 1.0});
}

// a free body "b" at c, frame index 1, under the gravity g
inline closed_loop_system3dp one_body(body3dp const& body, vec3dp const& c,
                                      vec3dp const& v, vec3dp const& w, vec3dp const& g)
{
    closed_loop_system3dp cl;
    cl.system().set_gravity(g);
    cl.add_frame(static_frame3dp("W"));
    cl.add_body(static_frame3dp("b", c), body, kin_state3dp{.vel = v, .omega = w}, 0);
    return cl;
}

inline vec3dp position(closed_loop_system3dp& cl, vec3dp const& p = O_3dp)
{
    return unitize(move3dp(p, cl.system().get_pos_trafo(1, 0)));
}

inline long count(ground_contact3dp const& gc, contact_event3dp k)
{
    return long(std::count_if(gc.events().begin(), gc.events().end(),
                              [k](auto const& e) { return e.kind == k; }));
}

} // namespace friction3d

TEST_SUITE("PGA3DP: friction, several contacts and slip directions")
{
    using namespace hd::ga;
    using namespace hd::ga::pga;
    using namespace friction3d;

    TEST_CASE("pga3dp: ground_contact3dp - a slip that turns back")
    {
        // a point mass launched up a slope at v0 (the slope's fall line turned by 0.6
        // about the vertical) stops after v0 / (g (sin th + mu cos th)); where
        // mu < tan th it slides back down at once: one stick and one slip, at one instant
        value_t const v0 = 2.0, mu = 0.2, T = 1.5, th = 20.0 * pi / 180.0, turn = 0.6;
        value_t const sn = std::sin(th), cs = std::cos(th);
        vec3dp const up{cs * std::cos(turn), cs * std::sin(turn), sn, 0.0};
        vec3dp const side{-std::sin(turn), std::cos(turn), 0.0, 0.0};
        for (value_t const mu_s : {mu, value_t(0.5)}) {
            CAPTURE(mu_s);
            closed_loop_system3dp cl =
                one_body(make_body_from_inertia(1.0, 0.01, 0.01, 0.01), O_3dp, v0 * up,
                         vec3dp{}, vec3dp{0.0, 0.0, -grav, 0.0});
            ground_contact3dp gc(
                cl, ground_contact3dp::ground_plane(O_3dp, unitize(O_3dp + up),
                                                    unitize(O_3dp + side)));
            gc.add({.frame = 1, .point_b = O_3dp, .mu = mu, .mu_static = mu_s});
            gc.engage(0);
            for (int i = 0; i < 1500; ++i)
                gc.step(1e-3);
            value_t const t0 = v0 / (grav * (sn + mu * cs));
            value_t const back =
                (mu_s > mu) ? 0.0 : 0.5 * grav * (sn - mu * cs) * (T - t0) * (T - t0);
            value_t const s = 0.5 * v0 * t0 - back;
            vec3dp const P = position(cl);
            CHECK(std::hypot(P.x - s * up.x, P.y - s * up.y, P.z - s * up.z) < 1e-9);
            CHECK(count(gc, contact_event3dp::stick) == 1);
            CHECK(count(gc, contact_event3dp::slip) == (mu_s > mu ? 1 : 2));
            REQUIRE(gc.events().size() == (mu_s > mu ? 3u : 4u));
            CHECK(std::abs(gc.events()[2].t - t0) < 1e-9);
            CHECK(gc.events().back().t == gc.events()[2].t);
        }
    }

    TEST_CASE("pga3dp: ground_contact3dp - several contacts with friction on one body")
    {
        // A box on three or four corners: how the ground's force divides among them is
        // not determined, the box's motion is. It rests under a push f m g, skew to its
        // sides, while f < mu and slides as a whole at (f - mu) g beyond; launched, it
        // stops after v0^2 / (2 mu g). Each corner slips and sticks once.
        value_t const mu = 0.5;
        vec3dp const d{std::cos(0.4), std::sin(0.4), 0.0, 0.0};
        auto box = [&](int corners, value_t f, value_t v0, value_t mu_c, auto&& act) {
            closed_loop_system3dp cl = one_body(
                make_cuboid_body(1.0, 0.4, 0.3, 0.1), vec3dp{0.0, 0.0, 0.05, 1.0}, v0 * d,
                vec3dp{}, vec3dp{f * grav * d.x, f * grav * d.y, -grav, 0.0});
            ground_contact3dp gc(cl, floor());
            for (int i = 0; i < corners; ++i)
                gc.add({.frame = 1,
                        .point_b = vec3dp{(i & 1) ? 0.2 : -0.2, (i & 2) ? 0.15 : -0.15,
                                          -0.05, 1.0},
                        .mu = mu_c});
            for (int i = 0; i < corners; ++i)
                gc.engage(size_t(i));
            act(cl, gc);
        };
        for (value_t const f : {value_t(0.1), value_t(0.45), value_t(0.7)}) {
            CAPTURE(f);
            box(4, f, 0.0, mu, [&](auto& cl, auto& gc) {
                for (int i = 0; i < 200; ++i)
                    gc.step(1e-3);
                value_t const s =
                    (f > mu) ? 0.5 * (f - mu) * grav * 0.2 * 0.2 : value_t(0.0);
                vec3dp const P = position(cl), Q = position(cl, vec3dp{1, 0, 0, 1});
                CHECK(std::hypot(P.x - s * d.x, P.y - s * d.y, P.z - 0.05) < 1e-10);
                CHECK(std::hypot(Q.y - P.y, Q.z - P.z) < 1e-10); // it does not turn
                CHECK(count(gc, contact_event3dp::slip) == (f > mu ? 4 : 0));
                CHECK(count(gc, contact_event3dp::stick) == 0);
                CHECK(count(gc, contact_event3dp::lift_off) == 0);
                vec3dp F{};
                for (size_t i = 0; i < 4; ++i)
                    F = F + gc.force(i);
                value_t const hold = std::min(f, mu) * grav;
                CHECK(std::hypot(F.x + hold * d.x, F.y + hold * d.y, F.z - grav) < 1e-9);
            });
        }
        // (three corners carry the weight at the middle of the diagonal between two of
        // them: the box launched towards the third one, which braking loads, stays down)
        for (int const corners : {3, 4}) {
            CAPTURE(corners);
            value_t const way = (corners == 3) ? -1.0 : 1.0;
            box(corners, 0.0, way, 0.2, [&](auto& cl, auto& gc) {
                for (int i = 0; i < 600; ++i)
                    gc.step(1e-3);
                value_t const s = way / (2.0 * 0.2 * grav);
                vec3dp const P = position(cl);
                CHECK(std::hypot(P.x - s * d.x, P.y - s * d.y, P.z - 0.05) < 1e-9);
                CHECK(count(gc, contact_event3dp::slip) == corners);
                CHECK(count(gc, contact_event3dp::stick) == corners);
                for (auto const& e : gc.events())
                    if (e.kind == contact_event3dp::stick)
                        CHECK(std::abs(e.t - 1.0 / (0.2 * grav)) < 1e-9);
            });
        }
    }

    TEST_CASE("pga3dp: ground_contact3dp - a slip's first direction, whatever the step")
    {
        // A box launched skew and spinning on one of its corners: the corner comes to
        // rest, sticks, and slips again, sideways to the box. The friction then turns the
        // slip faster than the step can follow; the direction it settles in is found
        // from the contact itself, so the events do not depend on the step size and the
        // motion converges.
        auto run = [](int k) {
            closed_loop_system3dp cl =
                one_body(make_cuboid_body(1.0, 0.4, 0.2, 0.1),
                         vec3dp{0.0, 0.0, 0.05, 1.0}, vec3dp{1.5, 0.7, 0.0, 0.0},
                         vec3dp{0.0, 0.0, 4.0, 0.0}, vec3dp{0.0, 0.0, -grav, 0.0});
            ground_contact3dp gc(cl, floor());
            gc.add({.frame = 1, .point_b = vec3dp{0.2, 0.1, -0.05, 1.0}, .mu = 0.4});
            gc.engage(0);
            for (int i = 0; i < 400 * k; ++i)
                gc.step(1e-3 / k);
            std::vector<int> kinds;
            for (auto const& e : gc.events())
                kinds.push_back(int(e.kind));
            return std::pair{position(cl, vec3dp{0.1, 0.0, 0.0, 1.0}), kinds};
        };
        auto const [P1, k1] = run(1);
        auto const [P2, k2] = run(2);
        auto const [P8, k8] = run(8);
        CHECK(k1 == k8);
        CHECK(k2 == k8);
        CHECK(std::count(k8.begin(), k8.end(), int(contact_event3dp::stick)) >= 1);
        auto off = [](vec3dp const& a, vec3dp const& b) {
            return std::hypot(a.x - b.x, a.y - b.y, a.z - b.z);
        };
        CHECK(off(P1, P8) < 2e-6);
        CHECK(off(P2, P8) < 5e-7);
        fmt::println(
            "pga3dp: a slip's first direction: off by {:.1e} m at 1 ms, {:.1e} m "
            "at 0.5 ms, {} events",
            off(P1, P8), off(P2, P8), k8.size());
    }

    TEST_CASE("detail::cones_admit - the forces on a box's corners, in space")
    {
        // Q made of one force inside every corner's cone is always admitted, however it
        // was divided; one whose sum lies outside the sum of the cones never is
        using vec = std::vector<value_t>;
        value_t const tol =
            std::max(value_t(1e-10), 1e3 * std::numeric_limits<value_t>::epsilon());
        std::mt19937 gen(7);
        std::uniform_real_distribution<double> u(0.0, 1.0);
        int const runs = 200;
        for (int run = 0; run < runs; ++run) {
            value_t const mu = 0.1 + 0.9 * value_t(u(gen));
            value_t const h = 0.05 + 0.3 * value_t(u(gen));
            std::vector<hd::ga::detail::force_cone<value_t>> cones;
            vec Q(6, 0.0);
            for (value_t const x : {value_t(-0.2), value_t(0.2)})
                for (value_t const y : {value_t(-0.1), value_t(0.1)}) {
                    // force and moment r x F of a unit force at r = (x, y, -h)
                    auto wrench = [&](value_t fx, value_t fy, value_t fz) {
                        return vec{fx,
                                   fy,
                                   fz,
                                   y * fz + h * fy,
                                   -h * fx - x * fz,
                                   x * fy - y * fx};
                    };
                    cones.push_back({wrench(0.0, 0.0, 1.0),
                                     {wrench(1.0, 0.0, 0.0), wrench(0.0, 1.0, 0.0)},
                                     mu});
                    // up to the cone's surface, some corners without a load
                    value_t const N = (u(gen) < 0.3) ? 0.0 : 10.0 * value_t(u(gen));
                    value_t const a = 2.0 * pi * value_t(u(gen));
                    value_t const t = mu * N * ((u(gen) < 0.5) ? 1.0 : value_t(u(gen)));
                    vec const W = wrench(t * std::cos(a), t * std::sin(a), N);
                    for (size_t i = 0; i < 6; ++i)
                        Q[i] += W[i];
                }
            CAPTURE(run);
            CHECK(hd::ga::detail::cones_admit(Q, {}, {}, cones, tol));
            // the same load with more force along the ground than mu times the normal one
            value_t const f = mu * Q[2] * (1.0 + 1e4 * tol) + 1e-3;
            value_t const a = 2.0 * pi * value_t(u(gen));
            Q[0] = f * std::cos(a);
            Q[1] = f * std::sin(a);
            CHECK(!hd::ga::detail::cones_admit(Q, {}, {}, cones, tol));
        }
    }
}
