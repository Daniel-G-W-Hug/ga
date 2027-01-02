// Copyright 2024-2027, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include <algorithm> // std::max
#include <cmath>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "doctest/doctest.h"

#include "ga/ga_pga.hpp"

/////////////////////////////////////////////////////////////////////////////////////////
// Two hinged boxes whose corners come to lie on one line. Exactly in line, one of the
// corners' constraints repeats the others; almost in line, what sets it apart is an error
// of the position, and it has to count as repeated all the same: the pair then tips over
// the line as one box does. Counted as a constraint of its own it held the pair on its
// edge or threw it over.
/////////////////////////////////////////////////////////////////////////////////////////

namespace hinged_pair_test {

using namespace hd::ga;
using namespace hd::ga::pga;

inline constexpr value_t grav = 9.81;
inline constexpr value_t sticks = std::numeric_limits<value_t>::infinity();

// Two boxes of 0.4 x 0.2 x 0.2, end to end with a hinge across between them, folded by
// `fold`; or the first of them alone. They stand on their lower long edges, turned by
// `tilt` about these, on four sticking corners (two). Every length is multiplied by
// `size`, gravity too, so the motion takes the same time.
struct on_edge {
    static constexpr value_t hx = 0.2, h = 0.1;
    closed_loop_system3dp cl;
    std::vector<size_t> top; // the corners of the edge that comes down next

    on_edge(bool pair, value_t fold, value_t tilt, value_t size)
    {
        value_t const c = std::cos(tilt), s = std::sin(tilt);
        cl.system().set_gravity(vec3dp{0.0, 0.0, -grav * size, 0.0});
        cl.add_frame(static_frame3dp("W"));
        cl.add_body(
            static_frame3dp("b", vec3dp{0.0, 0.0, size * h * (s + c), 1.0},
                            vec3dp{tilt, 0.0, 0.0, 0.0}),
            make_cuboid_body(1.0, 2.0 * size * hx, 2.0 * size * h, 2.0 * size * h),
            kin_state3dp{}, 0);
        if (pair)
            cl.add_revolute_body(
                static_frame3dp("c", vec3dp{size * (2.0 * hx + 0.02), 0.0, 0.0, 1.0}),
                make_cuboid_body(0.7, 2.0 * size * hx, 2.0 * size * h, 2.0 * size * h),
                vec3dp{-size * (hx + 0.01), 0.0, 0.0, 1.0}, vec3dp{0.0, 1.0, 0.0, 0.0},
                fold, 0.0, 1);
    }
    // puts the pair (the box) on its edge
    void stand(ground_contact3dp& gc, value_t size)
    {
        std::vector<size_t> down;
        for (size_t f = 1; f < cl.system().size(); ++f)
            for (value_t const x : {-hx, hx})
                for (value_t const y : {-h, h}) {
                    vec3dp const P{size * x, size * y, -size * h, 1.0};
                    size_t const i = gc.add({.frame = f, .point_b = P});
                    (y < 0.0 ? down : top).push_back(i);
                }
        gc.engage(down);
    }
};

inline trivec3dp floor()
{
    return ground_contact3dp::ground_plane(O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0},
                                           vec3dp{0.0, 1.0, 0.0, 1.0});
}

// One of the random scenes: a hinged pair dropped onto a slope of its own, turning. Its
// corners stick, or three in five of them do and the others have a friction coefficient
// (`mixed`).
struct scene {
    int dim;
    unsigned seed;
    bool mixed;
    int steps; // of 1 ms
};
struct outcome {
    value_t gain{0.0}; // the most energy one step adds
    size_t events{0};  // the most events in one step
    value_t time{0.0}; // the clock at the end
    bool rests{false};
    value_t wide{0.0}; // twice the largest triangle of corners on the ground (3D)
};
inline outcome drop(scene const& sc)
{
    std::mt19937 gen(sc.seed);
    auto u = [&](value_t a, value_t b) {
        return a + (b - a) * value_t(gen()) / 4294967296.0;
    };
    value_t const hx = u(0.05, 0.3), hy = u(0.05, 0.3), hz = u(0.03, 0.3);
    value_t const e = (gen() % 3) ? 0.0 : u(0.0, 0.9), slope = u(-0.2, 0.2);
    REQUIRE(gen() % 3 == 0); // a pair
    bool const soles = gen() % 3 == 0;
    REQUIRE((sc.dim == 3 || !soles));
    value_t const vx = u(-2.0, 2.0), vz = u(-2.0, 0.0), w = u(-6.0, 6.0),
                  lean = u(-3.0, 3.0);
    auto mu = [&] {
        value_t const m = (gen() % 5 < 3) ? sticks : u(0.02, 0.9);
        return sc.mixed ? m : sticks;
    };
    outcome out;
    auto run = [&](auto& cl, auto& gc) {
        value_t E = cl.system().total_energy();
        for (int i = 0; i < sc.steps; ++i) {
            size_t const before = gc.events().size();
            gc.step(1e-3);
            value_t const now = cl.system().total_energy();
            out.gain = std::max(out.gain, now - E);
            out.events = std::max(out.events, gc.events().size() - before);
            E = now;
        }
        out.time = cl.system().time();
        out.rests = cl.system().kinetic_energy() < 1e-12;
    };
    if (sc.dim == 2) {
        value_t const c = std::cos(lean), s = std::sin(lean);
        closed_loop_system2dp cl;
        cl.system().set_gravity(
            vec2dp{grav * std::sin(slope), -grav * std::cos(slope), 0.0});
        cl.add_frame(static_frame2dp("W"));
        cl.add_body(static_frame2dp(
                        "b",
                        vec2dp{0.0, std::hypot(hx, hz) + 0.01 + (2.0 * hx + 0.1), 1.0},
                        lean),
                    make_plate_body(1.0, 2.0 * hx, 2.0 * hz),
                    kin_state2dp{.vel = vec2dp{vx * c + vz * s, -vx * s + vz * c, 0.0},
                                 .omega = w},
                    0);
        value_t const m2 = u(0.3, 1.5), fold = u(-1.0, 1.0);
        cl.add_revolute_body(static_frame2dp("c", vec2dp{2.0 * hx + 0.02, 0.0, 1.0}, 0.0),
                             make_plate_body(m2, 2.0 * hx, 2.0 * hz),
                             vec2dp{-hx - 0.01, 0.0, 1.0}, fold, 0.0, 1);
        cl.system().set_joint_spring_damper(2, 12.0, 0.1, 0.0);
        ground_contact2dp gc(
            cl, ground_contact2dp::ground_line(O_2dp, vec2dp{1.0, 0.0, 1.0}));
        for (size_t f = 1; f <= 2; ++f)
            for (int q = 0; q < 4; ++q)
                gc.add({.frame = f,
                        .point_b = vec2dp{(q & 1) ? hx : -hx, (q & 2) ? hz : -hz, 1.0},
                        .restitution = e,
                        .mu = mu()});
        run(cl, gc);
    }
    else {
        closed_loop_system3dp cl;
        cl.system().set_gravity(
            vec3dp{grav * std::sin(slope), 0.0, -grav * std::cos(slope), 0.0});
        cl.add_frame(static_frame3dp("W"));
        value_t const up =
            std::sqrt(hx * hx + hy * hy + hz * hz) + 0.01 + (2.0 * hx + 0.1);
        value_t const ay = u(-1.5, 1.5), az = u(-3.0, 3.0), vy = u(-1.0, 1.0),
                      wy = u(-6.0, 6.0), wz = u(-6.0, 6.0);
        cl.add_body(
            static_frame3dp("b", vec3dp{0.0, 0.0, up, 1.0}, vec3dp{lean, ay, az, 0.0}),
            make_cuboid_body(1.0, 2.0 * hx, 2.0 * hy, 2.0 * hz),
            kin_state3dp{.vel = vec3dp{vx, vy, vz, 0.0}, .omega = vec3dp{w, wy, wz, 0.0}},
            0);
        value_t const m2 = u(0.3, 1.5), fold = u(-1.0, 1.0);
        cl.add_revolute_body(static_frame3dp("c", vec3dp{2.0 * hx + 0.02, 0.0, 0.0, 1.0}),
                             make_cuboid_body(m2, 2.0 * hx, 2.0 * hy, 2.0 * hz),
                             vec3dp{-hx - 0.01, 0.0, 0.0, 1.0},
                             vec3dp{0.0, 1.0, 0.0, 0.0}, fold, 0.0, 1);
        cl.system().set_joint_spring_damper(2, 12.0, 0.1, 0.0);
        ground_contact3dp gc(cl, floor());
        for (size_t f = 1; f <= 2; ++f)
            for (int q = 0; q < 8; ++q)
                gc.add({.frame = f,
                        .point_b = vec3dp{(q & 1) ? hx : -hx, (q & 2) ? hy : -hy,
                                          (q & 4) ? hz : -hz, 1.0},
                        .restitution = e,
                        .mu = mu()});
        run(cl, gc);
        // the extent across the longest line between two corners on the ground
        std::vector<vec3dp> P;
        for (size_t c = 0; c < gc.count(); ++c)
            if (gc.active(c)) P.push_back(gc.contact_point(c));
        for (auto const& A : P)
            for (auto const& B : P)
                for (auto const& C : P)
                    out.wide = std::max(out.wide, std::abs((B.x - A.x) * (C.y - A.y) -
                                                           (B.y - A.y) * (C.x - A.x)));
    }
    return out;
}

} // namespace hinged_pair_test

TEST_SUITE("PGA2DP / PGA3DP: two hinged boxes with their corners on one line")
{
    using namespace hinged_pair_test;

    TEST_CASE("closed_loop_system - how many constraints an almost straight pair has")
    {
        fmt::println("closed_loop_system - how many constraints an almost straight pair "
                     "has");

        // Four sticking corners on one line leave seven coordinates one motion, the turn
        // about that line, for any fold too small to be meant; and that at any size, in
        // any unit. The pivots alone, against 1e-12 of the largest one, say seven for a
        // fold of 1e-7.
        for (value_t const size : {1.0e-3, 1.0, 1.0e3})
            for (value_t const fold : {0.0, 1e-13, 1e-11, 1e-9, 1e-7, 1e-6}) {
                CAPTURE(size);
                CAPTURE(fold);
                on_edge pair(true, fold, 0.9, size);
                ground_contact3dp gc(pair.cl, floor());
                pair.stand(gc, size);
                CHECK(pair.cl.constraint_rank() == 6);
                if (fold > 1e-8) { // (at 1e-9 it depends on the unit)
                    auto const J = pair.cl.constraint_jacobian();
                    CHECK(matrix_rank(J, J.size() / 7, 7) == 7);
                }
            }
        // a fold that is meant: the four corners held where they are leave no motion
        for (value_t const size : {1.0e-3, 1.0, 1.0e3})
            for (value_t const fold : {1e-3, 1e-2, 0.3}) {
                CAPTURE(size);
                CAPTURE(fold);
                on_edge bent(true, fold, 0.9, size);
                for (size_t f = 1; f <= 2; ++f)
                    for (value_t const x : {-on_edge::hx, on_edge::hx}) {
                        vec3dp const P{size * x, -size * on_edge::h, -size * on_edge::h,
                                       1.0};
                        bent.cl.add_loop_constraint(
                            {f, P, 0,
                             unitize(move3dp(P, bent.cl.system().get_pos_trafo(f, 0))),
                             constraint3dp::coincidence});
                    }
                CHECK(bent.cl.constraint_rank() == 7);
            }
        fmt::println("");
    }

    TEST_CASE("closed_loop_system - a body held twice at its own center goes on turning")
    {
        fmt::println("closed_loop_system - a body held twice at its own center goes on "
                     "turning");

        // The two points are one but for an error d, and that error is the only lever arm
        // the constraints have: its size has to be seen against the body's. Counted as a
        // constraint it stopped the turning or blew the solve up; points 1 mm apart are
        // an axis.
        value_t most = 0.0;
        for (value_t const d :
             {0.0, 1e-17, 1e-15, 1e-13, 1e-11, 1e-9, 1e-7, 1e-6, 1e-3}) {
            CAPTURE(d);
            closed_loop_system2dp cl2;
            cl2.system().set_gravity(vec2dp{0.0, -grav, 0.0});
            cl2.add_frame(static_frame2dp("W"));
            cl2.add_body(static_frame2dp("b", vec2dp{0.3, 0.5, 1.0}, 0.4),
                         make_plate_body(1.0, 0.4, 0.2), kin_state2dp{.omega = 3.0}, 0);
            closed_loop_system3dp cl3;
            cl3.system().set_gravity(vec3dp{0.0, 0.0, -grav, 0.0});
            cl3.add_frame(static_frame3dp("W"));
            cl3.add_body(static_frame3dp("b", vec3dp{0.3, 0.2, 0.5, 1.0},
                                         vec3dp{0.3, -0.4, 0.7, 0.0}),
                         make_cuboid_body(1.0, 0.4, 0.2, 0.2),
                         kin_state3dp{.omega = vec3dp{1.0, 2.0, 3.0, 0.0}}, 0);
            for (value_t const x : {value_t(0.0), d}) {
                vec2dp const P{x, 0.0, 1.0};
                vec3dp const Q{x, 0.0, 0.0, 1.0};
                cl2.add_loop_constraint(
                    {1, P, 0, unitize(move2dp(P, cl2.system().get_pos_trafo(1, 0))),
                     constraint2dp::coincidence});
                cl3.add_loop_constraint(
                    {1, Q, 0, unitize(move3dp(Q, cl3.system().get_pos_trafo(1, 0))),
                     constraint3dp::coincidence});
            }
            bool const axis = d > 1e-4;
            CHECK(cl2.constraint_rank() == (axis ? 3 : 2));
            CHECK(cl3.constraint_rank() == (axis ? 5 : 3));
            if (axis) continue;
            auto lost = [](auto& cl) {
                value_t const E = cl.system().kinetic_energy();
                for (int i = 0; i < 200; ++i)
                    cl.step(1e-3);
                return std::abs(cl.system().kinetic_energy() / E - 1.0);
            };
            value_t const l2 = lost(cl2), l3 = lost(cl3);
            CHECK(l2 < 100.0 * d + 1e-10); // (59 d and 30 d measured)
            CHECK(l3 < 100.0 * d + 1e-10);
            most = std::max({most, l2, l3});
        }
        fmt::println("    the kinetic energy changes by {:.1e} at most", most);
        fmt::println("");
    }

    TEST_CASE("ground contact - an almost straight pair tips over its edge as one box")
    {
        fmt::println("ground contact - an almost straight pair tips over its edge as one "
                     "box");

        value_t const tilt = deg2rad(50.0);
        for (value_t const size : {1.0e-3, 1.0, 1.0e2}) {
            auto fall = [&](bool pair, value_t fold, value_t& gain) {
                on_edge s(pair, fold, tilt, size);
                ground_contact3dp gc(s.cl, floor());
                s.stand(gc, size);
                std::vector<value_t> heights;
                value_t E = s.cl.system().total_energy();
                for (int i = 0; i < 300; ++i) {
                    gc.step(1e-3);
                    value_t const now = s.cl.system().total_energy();
                    gain = std::max(gain, (now - E) / (size * size));
                    E = now;
                    heights.push_back(gc.contact_height(s.top[0]) / size);
                }
                return heights;
            };
            value_t none = 0.0, off = 0.0, gain = 0.0;
            auto const one = fall(false, 0.0, none);
            CHECK(one.back() > 1.15 * one.front()); // it turns, over the edge
            for (value_t const fold : {0.0, 1e-14, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7,
                                       1e-6, -1e-9, -1e-6}) {
                CAPTURE(size);
                CAPTURE(fold);
                value_t g = 0.0, d = 0.0;
                auto const two = fall(true, fold, g);
                for (size_t i = 0; i < one.size(); ++i)
                    d = std::max(d, std::abs(two[i] - one[i]));
                CHECK(d < std::abs(fold) + 1e-12);
                CHECK(g < 5.0 * std::abs(fold) + 1e-10);
                off = std::max(off, d);
                gain = std::max(gain, g);
            }
            fmt::println("    boxes of {} m: the height off by {:.1e} box lengths, "
                         "energy added {:.1e} J (scaled)",
                         0.4 * size, off, gain);
        }
        fmt::println("");
    }

    TEST_CASE("ground contact - hinged pairs dropped at random that stopped or jumped")
    {
        fmt::println("ground contact - hinged pairs dropped at random that stopped or "
                     "jumped");

        // Scenes out of some twelve thousand in which a pair came to rest on corners of
        // one line, or landed with them: with the constraints counted at 1e-12 it stayed
        // on its edge, jumped, or got an impulse without bound, for up to 2 J in a step.
        // No step adds energy, and no pair is left standing on an edge.
        for (scene const& sc : {scene{3, 100117u, false, 1500},
                                {3, 100188u, false, 1500},
                                {3, 100204u, false, 1500},
                                {3, 100778u, false, 1500},
                                {3, 700913u, false, 1500},
                                {3, 100050u, true, 1500},
                                {2, 101143u, true, 1500},
                                {2, 700078u, true, 1500}}) {
            CAPTURE(sc.dim);
            CAPTURE(sc.seed);
            outcome const out = drop(sc);
            CHECK(out.gain < 1e-5);
            if (sc.dim == 3 && out.rests) CHECK(out.wide > 1e-4);
            fmt::println("    {}D scene {}: the most energy added {:.1e} J", sc.dim,
                         sc.seed, out.gain);
        }
        fmt::println("");
    }

    TEST_CASE(
        "ground contact - a corner that can neither hold nor slide while another pulls")
    {
        fmt::println("ground contact - a corner that can neither hold nor slide while "
                     "another pulls");

        // One corner of the pair pulls for the rest of a step; another one, held along
        // the ground by the corners that stick, has more to hold than its friction
        // allows and cannot slide either. Asked again at the start of every interval it
        // ended each as soon as it began: the clock stood still until the step gave up.
        // In the first three scenes the forces have another split, in which the corner
        // that pulls takes the load along the ground, whether its friction has a limit
        // or not; set sliding instead, the held one never settles (3D 100225) or finds
        // no acceleration (2D 4200228). In the last there is no such split.
        for (scene const& sc : {scene{3, 100008u, true, 1100},
                                {3, 100225u, true, 700},
                                {2, 4200228u, true, 1500},
                                {2, 3100005u, true, 1100}}) {
            CAPTURE(sc.dim);
            CAPTURE(sc.seed);
            outcome out;
            CHECK_NOTHROW(out = drop(sc));
            CHECK(out.gain < 1e-5);
            CHECK(std::abs(out.time - 1e-3 * sc.steps) < 1e-9);
            fmt::println(
                "    {}D scene {}: the clock reads {:.3f} s, the most events in a "
                "step {}",
                sc.dim, sc.seed, out.time, out.events);
        }
        fmt::println("");
    }

    TEST_CASE("ground contact - a sticking corner that grazes the ground comes to rest")
    {
        fmt::println("ground contact - a sticking corner that grazes the ground comes to "
                     "rest");

        // One corner stands, another one of the other box moves along the ground at a few
        // mm/s. It sticks without limit: every touch turns its closing into an opening of
        // some um/s and takes a few thousandths of the slip, so it comes back within
        // microseconds. Left to do so until it rested, it touched the ground up to 2526
        // times in one step.
        //
        // Whether a scene gets there hangs on its last digits: among 80000 seeds 6 to 11
        // do, other ones after every change of rounding. These two do in eight builds
        // (clang and GCC, with and without fused multiply-add, before and after
        // move3dp was written out).
        std::size_t most = 0;
        for (scene const& sc : {scene{3, 27109u, false, 600}, {3, 38345u, false, 600}}) {
            CAPTURE(sc.seed);
            outcome const out = drop(sc);
            CHECK(out.gain < 1e-5);
            CHECK(out.events < 1000);
            most = std::max(most, out.events);
            fmt::println("    scene {}: the most events in a step {}", sc.seed,
                         out.events);
        }
        CHECK(most > 100); // (one of them does graze the ground)
        fmt::println("");
    }
}
