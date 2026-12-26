// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm> // std::max
#include <array>
#include <cmath>
#include <limits>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "ga/ga_pga.hpp"

/////////////////////////////////////////////////////////////////////////////////////////
// Contacts that hold a body down together, and leave the ground together: a box pushed
// past tipping against the same box on the edge it turns about, in the plane and in
// space; random boxes and hinged chains against the motion in which every contact pushes
// or leaves.
/////////////////////////////////////////////////////////////////////////////////////////

namespace lift_off_test {

using namespace hd::ga;
using namespace hd::ga::pga;

inline constexpr value_t grav = 9.81;

// uniform draws that are the same on every platform (the standard's distributions are
// not)
struct draws {
    std::mt19937_64 gen;
    explicit draws(unsigned seed) : gen(seed) {}
    value_t operator()(value_t a, value_t b)
    {
        return a + (b - a) * value_t(gen() >> 11) / 9007199254740992.0;
    }
};

// A box, half as long as a (and b) and as high as h, on points of its base, pushed at its
// centre of mass. It tips about the edge at a when the push is above m g a / h, with the
// moment of inertia about that edge; both for the mass m, which a setting can scale, the
// push with it.
inline constexpr value_t m = 2.0, a = 0.2, b = 0.15, h = 0.3;
inline constexpr value_t limit = m * grav * a / h;
inline constexpr value_t inertia = 4.0 / 3.0 * m * (a * a + h * h);

struct tipped {
    std::array<value_t, 2> lean{}; // the box's up axis along the ground
    std::vector<value_t> lifted;   // the times of its lift-offs
    size_t down{0};                // contacts on the ground at the end
};

template <typename Contact> void read_events(Contact const& gc, tipped& r)
{
    for (auto const& e : gc.events())
        if (!e.touchdown) r.lifted.push_back(e.t);
    for (size_t c = 0; c < gc.count(); ++c)
        r.down += gc.active(c) ? 1 : 0;
}

struct setting {
    value_t mu{std::numeric_limits<value_t>::infinity()};
    value_t turn{0.0};     // the whole scene's
    value_t scale{1.0};    // of the mass and of the push
    value_t release{-1.0}; // set_release_acceleration(); below 0 the library's default
};

// in the plane, after `steps` milliseconds; sole: a segment from -a to -a / 2 beside them
inline tipped tip2d(std::vector<value_t> const& xs, value_t F, setting const& s,
                    int steps, bool sole = false)
{
    vec2dp const t{std::cos(s.turn), std::sin(s.turn), 0.0}, n{-t.y, t.x, 0.0};
    closed_loop_system2dp cl;
    cl.system().set_gravity(vec2dp{-grav * n.x, -grav * n.y, 0.0});
    cl.add_frame(static_frame2dp("W"));
    cl.add_body(static_frame2dp("b", vec2dp{h * n.x, h * n.y, 1.0}, s.turn),
                make_plate_body(s.scale * m, 2.0 * a, 2.0 * h), kin_state2dp{}, 0);
    F *= s.scale;
    cl.system().set_applied_wrench(1, [F, t](dynamic_system2dp const& q, value_t) {
        vec2dp const P = unitize(move2dp(O_2dp, q.get_pos_trafo(1, 0)));
        return bivec2dp(wdg(P, vec2dp{F * t.x, F * t.y, 0.0}));
    });
    ground_contact2dp gc(cl,
                         ground_contact2dp::ground_line(O_2dp, vec2dp{t.x, t.y, 1.0}));
    if (s.release >= 0.0) gc.set_release_acceleration(s.release);
    std::vector<size_t> all;
    if (sole)
        all.push_back(gc.add({.frame = 1,
                              .point_b = vec2dp{-a, -h, 1.0},
                              .segment = true,
                              .end_b = vec2dp{-0.5 * a, -h, 1.0}}));
    for (value_t const x : xs)
        all.push_back(gc.add({.frame = 1, .point_b = vec2dp{x, -h, 1.0}, .mu = s.mu}));
    gc.engage(all);
    for (int i = 0; i < steps; ++i)
        gc.step(1e-3);
    tipped r;
    vec2dp const up = move2dp(vec2dp{0.0, 1.0, 0.0}, cl.system().get_pos_trafo(1, 0));
    r.lean[0] = up.x * t.x + up.y * t.y;
    read_events(gc, r);
    return r;
}

// in space, the scene turned by `turn` about an axis through the origin in general
// position; pushed by (Fx, Fy) along the base's sides
inline tipped tip3d(std::vector<std::array<value_t, 2>> const& xy, value_t Fx, value_t Fy,
                    setting const& s, int steps)
{
    vec3dp const axis{2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0, 0.0};
    mvec3dp_e const G = get_motor(wdg(O_3dp, axis), s.turn);
    auto turned = [&G](value_t x, value_t y, value_t z, value_t w) {
        return move3dp(vec3dp{x, y, z, w}, G);
    };
    closed_loop_system3dp cl;
    cl.system().set_gravity(turned(0.0, 0.0, -grav, 0.0));
    cl.add_frame(static_frame3dp("W"));
    cl.add_body(
        static_frame3dp("b", unitize(turned(0.0, 0.0, h, 1.0)),
                        vec3dp{axis.x * s.turn, axis.y * s.turn, axis.z * s.turn, 0.0}),
        make_cuboid_body(s.scale * m, 2.0 * a, 2.0 * b, 2.0 * h), kin_state3dp{}, 0);
    vec3dp const push = turned(s.scale * Fx, s.scale * Fy, 0.0, 0.0);
    cl.system().set_applied_wrench(1, [push](dynamic_system3dp const& q, value_t) {
        return bivec3dp(wdg(unitize(move3dp(O_3dp, q.get_pos_trafo(1, 0))), push));
    });
    ground_contact3dp gc(cl, ground_contact3dp::ground_plane(O_3dp,
                                                             turned(1.0, 0.0, 0.0, 1.0),
                                                             turned(0.0, 1.0, 0.0, 1.0)));
    if (s.release >= 0.0) gc.set_release_acceleration(s.release);
    std::vector<size_t> all;
    for (auto const& p : xy)
        all.push_back(
            gc.add({.frame = 1, .point_b = vec3dp{p[0], p[1], -h, 1.0}, .mu = s.mu}));
    gc.engage(all);
    for (int i = 0; i < steps; ++i)
        gc.step(1e-3);
    tipped r;
    vec3dp const up = move3dp(move3dp(e3_3dp, cl.system().get_pos_trafo(1, 0)), rrev(G));
    r.lean = {up.x, up.y};
    read_events(gc, r);
    return r;
}

} // namespace lift_off_test

TEST_SUITE("PGA2DP / PGA3DP: contacts that leave the ground together")
{
    using namespace lift_off_test;

    TEST_CASE("ground contact - a box tips off several contacts")
    {
        // Pushed past tipping, the box leaves the contacts behind the edge it turns
        // about, all of them at the end of the first step, and moves as the same box on
        // that edge alone does, a step later. Below, nothing leaves.
        fmt::println("ground contact - a box tips off several contacts");
        value_t const inf = std::numeric_limits<value_t>::infinity();
        value_t off = 0.0;
        size_t boxes = 0;
        auto compare = [&](tipped const& r, tipped const& edge, size_t leave,
                           size_t stay) {
            for (size_t i = 0; i < 2; ++i)
                off = std::max(off, std::abs(r.lean[i] - edge.lean[i]));
            CHECK(std::hypot(edge.lean[0], edge.lean[1]) > 0.02);
            CHECK(edge.lifted.empty());
            CHECK(r.down == stay);
            CHECK(r.lifted.size() == leave);
            for (value_t const t : r.lifted)
                CHECK(std::abs(t - 1e-3) < 1e-12);
            ++boxes;
        };
        auto stands = [&](tipped const& r, size_t all) {
            CHECK(r.lifted.empty());
            CHECK(r.down == all);
            CHECK(std::hypot(r.lean[0], r.lean[1]) < 1e-12);
            ++boxes;
        };
        std::vector<std::vector<value_t>> const bases{
            {-a, a}, {-a, 0.0, a}, {-a, -0.5 * a, 0.0, 0.5 * a, a}};
        for (value_t const mu : {inf, value_t(1.0)})
            for (value_t const turn : {0.0, 0.3, 2.0, -2.6}) {
                CAPTURE(mu);
                CAPTURE(turn);
                setting const s{.mu = mu, .turn = turn};
                for (auto const& xs : bases) {
                    CAPTURE(xs.size());
                    compare(tip2d(xs, 1.2 * limit, s, 200),
                            tip2d({a}, 1.2 * limit, s, 199), xs.size() - 1, 1);
                    // ... and backwards, about the other edge
                    compare(tip2d(xs, -1.2 * limit, s, 200),
                            tip2d({-a}, -1.2 * limit, s, 199), xs.size() - 1, 1);
                    stands(tip2d(xs, 0.99 * limit, s, 50), xs.size());
                }
                // over an edge of the base along either side, and over a corner
                std::vector<std::array<value_t, 2>> const four{
                    {-a, -b}, {a, -b}, {-a, b}, {a, b}};
                auto six = four;
                six.push_back({0.0, -b});
                six.push_back({0.0, b});
                value_t const Fx = 1.2 * limit, Fy = 1.2 * m * grav * b / h;
                for (auto const& base : {four, six}) {
                    size_t const n = base.size();
                    CAPTURE(n);
                    compare(tip3d(base, Fx, 0.0, s, 200),
                            tip3d({{a, -b}, {a, b}}, Fx, 0.0, s, 199), n - 2, 2);
                    std::vector<std::array<value_t, 2>> front;
                    for (auto const& p : base)
                        if (p[1] < 0.0) front.push_back(p);
                    compare(tip3d(base, 0.0, -Fy, s, 200), tip3d(front, 0.0, -Fy, s, 199),
                            n - front.size(), front.size());
                    compare(tip3d(base, -Fx, Fy, s, 200),
                            tip3d({{-a, b}}, -Fx, Fy, s, 199), n - 1, 1);
                    stands(tip3d(base, 0.99 * limit, 0.0, s, 50), n);
                }
            }
        CHECK(off < 1e-9);
        // a sole and two points: the same, whether the sole is flat or has rolled onto
        // one of its ends, which is its own rule and may take a step of its own
        for (value_t const turn : {0.0, 2.0}) {
            setting const s{.turn = turn};
            tipped const r = tip2d({0.0, a}, 1.2 * limit, s, 200, true);
            CHECK(r.down == 1);
            CHECK(r.lean[0] <= tip2d({a}, 1.2 * limit, s, 199).lean[0] + 1e-12);
            CHECK(r.lean[0] >= tip2d({a}, 1.2 * limit, s, 197).lean[0] - 1e-12);
            tipped const still = tip2d({0.0, a}, 0.99 * limit, s, 50, true);
            CHECK(still.down == 3);
            CHECK(std::abs(still.lean[0]) < 1e-12);
        }
        fmt::println("  {} boxes; those that tip lean as on their edge to {:.1e}", boxes,
                     off);
        fmt::println("");
    }

    TEST_CASE("ground contact - when several contacts leave")
    {
        // They count as leaving when the fastest of them would rise at more than 2e-4
        // m/s^2 (2e-8 m/s after the trial step of 1e-4 s), as a single contact does. The
        // rear edge of the box rises at 2 a (F h - m g a) / J, so the push at which it
        // tips, 1.00004 of the limit, does not depend on how many points lie between;
        // the slowest, next to the edge the box turns about, does not hold it.
        auto push = [](value_t rise) {
            return (m * grav * a + inertia * rise / (2.0 * a)) / h;
        };
        // Nor on the box's mass, from 2 mg to 200 t: the pull that releases a contact is
        // measured by the mass of its object.
        for (value_t const scale : {1e-6, 1e-3, 1.0, 1e5})
            for (auto const& xs : std::vector<std::vector<value_t>>{
                     {-a, a}, {-a, 0.0, a}, {-a, 0.0, 0.5 * a, 0.95 * a, a}}) {
                CAPTURE(scale);
                CAPTURE(xs.size());
                setting const s{.scale = scale};
                CHECK(tip2d(xs, push(1.9e-4), s, 5).lifted.empty());
                CHECK(tip2d(xs, push(2.1e-4), s, 5).lifted.size() == xs.size() - 1);
                std::vector<std::array<value_t, 2>> base;
                for (value_t const x : xs)
                    for (value_t const y : {-b, b})
                        base.push_back({x, y});
                CHECK(tip3d(base, push(1.9e-4), 0.0, s, 5).lifted.empty());
                CHECK(tip3d(base, push(2.1e-4), 0.0, s, 5).lifted.size() ==
                      base.size() - 2);
            }
        CHECK(push(2.1e-4) < 1.0001 * limit);
        // the release threshold is a contact's: two that pull with 0.6 of it each stay
        value_t const F = (m * grav * a + 2.0 * a * 1.2) / h;
        std::vector<std::array<value_t, 2>> const four{
            {-a, -b}, {a, -b}, {-a, b}, {a, b}};
        CHECK(tip3d(four, F, 0.0, {.release = 1.0 / m}, 5).lifted.empty());
        CHECK(tip3d(four, F, 0.0, {.release = 0.5 / m}, 5).lifted.size() == 2);
        // (in the plane one point has both shares)
        CHECK(tip2d({-a, a}, F, {.release = 1.3 / m}, 5).lifted.empty());
        CHECK(tip2d({-a, a}, F, {.release = 1.1 / m}, 5).lifted.size() == 1);
    }

    TEST_CASE("ground contact - a light box and a heavy one on one floor")
    {
        // The pull that releases a contact is measured by the mass of the object it
        // belongs to, not by all the mass there is: beside a box of 200 t one of 2 g tips
        // where it does alone. In the plane on points, and on a sole, which rolls onto
        // its front end by a rule of its own; in space on its corners.
        value_t const masses[2] = {2e-3, 2e5};
        for (value_t const x : {0.9999, 1.0001}) { // of each box's tipping force
            CAPTURE(x);
            size_t const leave = x > 1.0 ? 1 : 0;
            auto count = [](auto const& gc, std::vector<size_t> const& of) {
                size_t lifted = 0;
                for (auto const& e : gc.events())
                    lifted +=
                        (!e.touchdown && std::ranges::find(of, e.contact) != of.end())
                            ? 1
                            : 0;
                return lifted;
            };
            for (bool const sole : {false, true}) {
                CAPTURE(sole);
                closed_loop_system2dp cl;
                cl.system().set_gravity(vec2dp{0.0, -grav, 0.0});
                cl.add_frame(static_frame2dp("W"));
                ground_contact2dp gc(
                    cl, ground_contact2dp::ground_line(O_2dp, vec2dp{1.0, 0.0, 1.0}));
                std::array<std::vector<size_t>, 2> on;
                for (size_t k = 0; k < 2; ++k) {
                    value_t const F = x * masses[k] * grav * a / h;
                    cl.add_body(static_frame2dp(k ? "heavy" : "light",
                                                vec2dp{value_t(k), h, 1.0}),
                                make_plate_body(masses[k], 2.0 * a, 2.0 * h),
                                kin_state2dp{}, 0);
                    cl.system().set_applied_wrench(
                        k + 1, [F, k](dynamic_system2dp const& q, value_t) {
                            vec2dp const P =
                                unitize(move2dp(O_2dp, q.get_pos_trafo(k + 1, 0)));
                            return bivec2dp(wdg(P, vec2dp{F, 0.0, 0.0}));
                        });
                }
                for (size_t k = 0; k < 2; ++k) {
                    vec2dp const rear{-a, -h, 1.0}, front{a, -h, 1.0};
                    if (sole)
                        on[k] = {gc.add({.frame = k + 1,
                                         .point_b = rear,
                                         .segment = true,
                                         .end_b = front})};
                    else
                        on[k] = {gc.add({.frame = k + 1, .point_b = rear}),
                                 gc.add({.frame = k + 1, .point_b = front})};
                    gc.engage(on[k]);
                    CHECK(gc.release_threshold(on[k][0]) ==
                          doctest::Approx(gc.release_acceleration() * masses[k]));
                }
                for (int i = 0; i < 5; ++i)
                    gc.step(1e-3);
                for (size_t k = 0; k < 2; ++k)
                    CHECK(count(gc, on[k]) == leave);
            }
            closed_loop_system3dp cl;
            cl.system().set_gravity(vec3dp{0.0, 0.0, -grav, 0.0});
            cl.add_frame(static_frame3dp("W"));
            ground_contact3dp gc(
                cl, ground_contact3dp::ground_plane(O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0},
                                                    vec3dp{0.0, 1.0, 0.0, 1.0}));
            std::array<std::vector<size_t>, 2> on;
            for (size_t k = 0; k < 2; ++k) {
                value_t const F = x * masses[k] * grav * a / h;
                cl.add_body(static_frame3dp(k ? "heavy" : "light",
                                            vec3dp{value_t(k), 0.0, h, 1.0}),
                            make_cuboid_body(masses[k], 2.0 * a, 2.0 * b, 2.0 * h),
                            kin_state3dp{}, 0);
                cl.system().set_applied_wrench(k + 1, [F, k](dynamic_system3dp const& q,
                                                             value_t) {
                    vec3dp const P = unitize(move3dp(O_3dp, q.get_pos_trafo(k + 1, 0)));
                    return bivec3dp(wdg(P, vec3dp{F, 0.0, 0.0, 0.0}));
                });
            }
            for (size_t k = 0; k < 2; ++k) {
                for (value_t const px : {-a, a})
                    for (value_t const py : {-b, b})
                        on[k].push_back(
                            gc.add({.frame = k + 1, .point_b = vec3dp{px, py, -h, 1.0}}));
                gc.engage(on[k]);
            }
            for (int i = 0; i < 5; ++i)
                gc.step(1e-3);
            for (size_t k = 0; k < 2; ++k)
                CHECK(count(gc, on[k]) == 2 * leave);
        }
    }

    TEST_CASE("ground contact - the contacts a resting box keeps")
    {
        // A box on 2 to 7 random points of its base, without friction, pulled by a random
        // force at a random point. Its motion is unique: every contact on the ground
        // pushes, and none of the others sinks. Which division of the ground's force that
        // is does not follow from the box's motion, so what is checked is that there is
        // one -- bvls_solve() finds pushes with the sum and the moments the motion needs.
        // The same boxes a kilometre and a hundred kilometres from the origin, where
        // contacts on a line are off it by rounding: such a row was taken for one of its
        // own, and until 2026-12-25 some of those boxes threw in bvls_solve(), until
        // 2026-12-26 others, a hundred kilometres out, at 4096 events in a step.
        fmt::println("ground contact - the contacts a resting box keeps");
        value_t const g = grav, dt = 1e-4, W = m * g;
        size_t const boxes = 300;
        for (value_t const away : {0.0, 1000.0, 1.0e5}) {
            CAPTURE(away);
            draws u(7);
            size_t stand = 0, several = 0;
            value_t off = 0.0;
            for (size_t k = 0; k < boxes; ++k) {
                CAPTURE(k);
                value_t const hx = u(0.1, 0.5), hy = u(0.1, 0.5), hz = u(0.05, 0.6);
                std::vector<vec3dp> pts(2 + u.gen() % 6);
                for (auto& p : pts) {
                    value_t const x = u(-hx, hx), y = u(-hy, hy);
                    p = vec3dp{x, (k % 3 == 0) ? 0.3 * x : y, -hz,
                               1.0}; // (some on a line)
                }
                value_t const F = u(0.0, 1.5) * W;
                value_t const dx = u(-1.0, 1.0), dy = u(-1.0, 1.0), dz = u(-1.0, 1.0);
                value_t const d = std::sqrt(dx * dx + dy * dy + dz * dz);
                vec3dp const f{F * dx / d, F * dy / d, F * dz / d, 0.0};
                value_t const px = u(-hx, hx), py = u(-hy, hy), pz = u(-hz, hz);
                closed_loop_system3dp cl;
                auto& sys = cl.system();
                sys.set_gravity(vec3dp{0.0, 0.0, -g, 0.0});
                cl.add_frame(static_frame3dp("W"));
                cl.add_body(static_frame3dp("b", vec3dp{away, away, hz, 1.0}),
                            make_cuboid_body(m, 2.0 * hx, 2.0 * hy, 2.0 * hz),
                            kin_state3dp{}, 0);
                sys.set_applied_wrench(1, [&](dynamic_system3dp const& q, value_t) {
                    vec3dp const P =
                        unitize(move3dp(vec3dp{px, py, pz, 1.0}, q.get_pos_trafo(1, 0)));
                    return bivec3dp(wdg(P, f));
                });
                ground_contact3dp gc(
                    cl, ground_contact3dp::ground_plane(O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0},
                                                        vec3dp{0.0, 1.0, 0.0, 1.0}));
                std::vector<size_t> all;
                for (auto const& p : pts)
                    all.push_back(gc.add({.frame = 1, .point_b = p, .mu = 0.0}));
                gc.engage(all);
                // the vertical speed as a field over the box: at its centre and along x
                // and y
                auto speed = [&](value_t x, value_t y) {
                    vec3dp const P =
                        move3dp(vec3dp{x, y, 0.0, 1.0}, sys.get_pos_trafo(1, 0));
                    return sys.point_velocity(P, 1).z;
                };
                auto field = [&] {
                    value_t const v = speed(0.0, 0.0);
                    return std::array<value_t, 3>{v, speed(1.0, 0.0) - v,
                                                  speed(0.0, 1.0) - v};
                };
                for (int i = 0; i < 6; ++i)
                    gc.step(dt);
                auto const v0 = field();
                gc.step(dt);
                auto acc = field();
                for (size_t i = 0; i < 3; ++i)
                    acc[i] = (acc[i] - v0[i]) / dt;
                // what the ground exerts: its sum, and its moments about the centre
                value_t const Jx = m / 3.0 * (hy * hy + hz * hz),
                              Jy = m / 3.0 * (hx * hx + hz * hz);
                std::vector<value_t> const needed{m * (acc[0] + g) - f.z,
                                                  Jx * acc[2] - (py * f.z - pz * f.y),
                                                  Jy * acc[1] + (pz * f.x - px * f.z)};
                std::vector<value_t> A;
                std::vector<size_t> down;
                for (size_t const c : all) {
                    value_t const rise = acc[0] + acc[1] * pts[c].x + acc[2] * pts[c].y;
                    CHECK(rise > -1e-3 * g);
                    if (!gc.active(c)) continue;
                    CHECK(rise < 1e-3 * g);
                    down.push_back(c);
                }
                for (size_t row = 0; row < 3; ++row)
                    for (size_t const c : down)
                        A.push_back(row == 0   ? value_t(1.0)
                                    : row == 1 ? pts[c].y
                                               : pts[c].x);
                std::vector<value_t> N;
                if (!down.empty())
                    N = bvls_solve(A, needed, down.size(),
                                   std::vector<value_t>(down.size(), 0.0),
                                   std::vector<value_t>(down.size(), 1e9));
                for (size_t row = 0; row < 3; ++row) {
                    value_t r = needed[row];
                    for (size_t i = 0; i < down.size(); ++i)
                        r -= A[row * down.size() + i] * N[i];
                    off = std::max(off, std::abs(r) / W);
                }
                stand += (down.size() == pts.size()) ? 1 : 0;
                several += (pts.size() > down.size() + 1) ? 1 : 0;
            }
            CHECK(off < 1e-3);
            CHECK(stand > 40);
            CHECK(several > 80);
            fmt::println("  {} boxes at {:.0f} m, {} keep all their contacts, {} lose "
                         "several; the "
                         "ground pushes in all of them, to {:.1e} of the weight",
                         boxes, away, stand, several, off);
        }
        fmt::println("");
    }

    TEST_CASE("ground contact - the contacts a resting chain keeps")
    {
        // Three hinged links lying on four or five random points without friction, each
        // pulled by a random force. The reference holds every subset of the contacts for
        // good, until it has the one in which all of them push and no other point sinks.
        fmt::println("ground contact - the contacts a resting chain keeps");
        value_t const g = grav;
        struct place {
            size_t link;
            value_t x;
        };
        struct load {
            vec2dp f;
            value_t x;
        };
        struct outcome {
            std::vector<value_t> acc; // the points' vertical accelerations
            bool pushes{true};
            size_t down{0};
        };
        auto run = [&](std::vector<place> const& pts, std::array<load, 3> const& loads,
                       std::vector<size_t> const& held, bool for_good) {
            value_t const dt = for_good ? 1e-6 : 1e-4;
            closed_loop_system2dp cl;
            auto& sys = cl.system();
            sys.set_gravity(vec2dp{0.0, -g, 0.0});
            cl.add_frame(static_frame2dp("W"));
            body2dp const link = make_plate_body(1.0, 0.4, 0.05);
            cl.add_body(static_frame2dp("0", O_2dp, 0.0), link, kin_state2dp{}, 0);
            for (size_t k = 1; k < 3; ++k)
                sys.add_revolute_body(
                    static_frame2dp(std::to_string(k), vec2dp{0.4, 0.0, 1.0}), link,
                    vec2dp{-0.2, 0.0, 1.0}, 0.0, 0.0, k);
            for (size_t k = 0; k < 3; ++k)
                sys.set_applied_wrench(
                    k + 1, [&loads, k](dynamic_system2dp const& q, value_t) {
                        vec2dp const P = unitize(move2dp(vec2dp{loads[k].x, 0.0, 1.0},
                                                         q.get_pos_trafo(k + 1, 0)));
                        return bivec2dp(wdg(P, loads[k].f));
                    });
            ground_contact2dp gc(
                cl, ground_contact2dp::ground_line(O_2dp, vec2dp{1.0, 0.0, 1.0}));
            std::vector<size_t> all;
            for (size_t const i : held)
                all.push_back(gc.add({.frame = pts[i].link + 1,
                                      .point_b = vec2dp{pts[i].x, 0.0, 1.0},
                                      .unilateral = !for_good,
                                      .mu = 0.0}));
            if (!all.empty()) gc.engage(all);
            auto speeds = [&] {
                std::vector<value_t> v;
                for (auto const& p : pts) {
                    vec2dp const P =
                        move2dp(vec2dp{p.x, 0.0, 1.0}, sys.get_pos_trafo(p.link + 1, 0));
                    v.push_back(sys.point_velocity(P, p.link + 1).y);
                }
                return v;
            };
            // (one contact may leave before the others and be back once they have left)
            for (int i = 0; !for_good && i < 20; ++i)
                gc.step(dt);
            auto const v0 = speeds();
            gc.step(dt);
            outcome r{speeds(), true, 0};
            for (size_t i = 0; i < pts.size(); ++i)
                r.acc[i] = (r.acc[i] - v0[i]) / dt;
            for (size_t const c : all) {
                r.pushes = r.pushes && gc.normal_force(c) > -1e-6;
                r.down += gc.active(c) ? 1 : 0;
            }
            return r;
        };
        // (in 17, 50, 54 and these three a contact let go in the search has to be held
        // again)
        std::vector<unsigned> chains{289, 397, 586};
        for (unsigned k = 0; k < 100; ++k)
            chains.push_back(k);
        size_t stay = 0, several = 0;
        value_t off = 0.0;
        for (unsigned const k : chains) {
            CAPTURE(k);
            draws u(k);
            std::vector<place> pts(4 + u.gen() % 2);
            std::vector<size_t> all;
            for (auto& p : pts) {
                size_t const link = u.gen() % 3;
                p = {link, u(-0.2, 0.2)};
                all.push_back(all.size());
            }
            std::array<load, 3> loads;
            for (auto& l : loads) {
                value_t const fx = u(-10.0, 10.0), fy = u(-15.0, 15.0);
                l = {vec2dp{fx, fy, 0.0}, u(-0.2, 0.2)};
            }
            std::vector<value_t> ref;
            for (unsigned set = 0; ref.empty() && set < (1u << pts.size()); ++set) {
                std::vector<size_t> held;
                for (size_t i = 0; i < pts.size(); ++i)
                    if ((set >> i) & 1u) held.push_back(i);
                outcome const r = run(pts, loads, held, true);
                bool const above = std::all_of(r.acc.begin(), r.acc.end(),
                                               [](value_t x) { return x > -1e-3; });
                if (r.pushes && above) ref = r.acc;
            }
            REQUIRE(!ref.empty());
            outcome const r = run(pts, loads, all, false);
            value_t size = g;
            for (value_t const x : ref)
                size = std::max(size, std::abs(x));
            for (size_t i = 0; i < pts.size(); ++i)
                off = std::max(off, std::abs(r.acc[i] - ref[i]) / size);
            stay += (r.down == pts.size()) ? 1 : 0;
            several += (pts.size() > r.down + 1) ? 1 : 0;
        }
        CHECK(off < 1e-3);
        CHECK(stay > 10);
        CHECK(several > 40);
        fmt::println("  {} chains, {} keep all their contacts, {} lose several; the "
                     "points move as the reference's to {:.1e}",
                     chains.size(), stay, several, off);
        fmt::println("");
    }
}
