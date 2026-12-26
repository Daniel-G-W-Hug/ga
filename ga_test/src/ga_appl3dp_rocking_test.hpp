// Copyright 2024-2026, Daniel Hug. All rights reserved.
// Licensed under the terms specified in LICENSE.txt file.

#include "doctest/doctest.h"

#include <algorithm> // std::max
#include <array>
#include <cmath>
#include <limits>
#include <random>
#include <string>
#include <vector>

#include "ga/ga_pga.hpp"

/////////////////////////////////////////////////////////////////////////////////////////
// A contact that is down only pushes in the impact of another one: a block rocking from
// corner to corner against Housner's closed form, in the plane and in space, on corners
// and on a segment, with and without friction; the setting that holds what is down; and
// boxes and hinged pairs on sticking contacts dropped at random.
/////////////////////////////////////////////////////////////////////////////////////////

namespace rocking_test {

using namespace hd::ga;
using namespace hd::ga::pga;

inline constexpr value_t grav = 9.81;
inline constexpr value_t sticks = std::numeric_limits<value_t>::infinity();

// uniform draws that are the same on every platform (the standard's distributions are
// not)
struct draws {
    std::mt19937 gen;
    explicit draws(unsigned seed) : gen(seed) {}
    value_t operator()(value_t a, value_t b)
    {
        return a + (b - a) * value_t(gen()) / 4294967296.0;
    }
    bool one_in(unsigned n) { return gen() % n == 0; }
};

// A block of mass 1, 2 b wide and 2 h high, let go at rest after a turn by `tilt` about
// one of its lower corners (one of its lower edges), which stands on the ground.
struct block {
    value_t b{0.0}, h{0.3}, tilt{0.0};
    value_t mu{sticks};
    value_t turn{0.0};  // the whole scene's
    bool sole{false};   // in the plane: one segment instead of two corners
    bool holds{false};  // set_hold_in_impacts()
    bool pinned{false}; // the corner it is let go on is a bilateral contact

    // the angle between the block's side and its diagonal, and Housner's ratio: the
    // landing corner takes the impulse, the angular momentum about it stays
    value_t ratio() const
    {
        value_t const s2 = b * b / (b * b + h * h);
        return std::max(value_t(1.0) - value_t(1.5) * s2, value_t(0.0));
    }
    // the rate at which it comes down flat for the first time, from the height its
    // center has lost
    value_t first_rate() const
    {
        value_t const up = b * std::sin(tilt) + h * std::cos(tilt) - h;
        return std::sqrt(1.5 * grav * up / (b * b + h * h));
    }
    // the turning rate of the block standing level, from its energy
    value_t rate_of(value_t energy) const
    {
        value_t const kin = energy - grav * h;
        return std::sqrt(std::max(value_t(1.5) * kin / (b * b + h * h), value_t(0.0)));
    }
};

// what a run did: the rates right after each impact, the most energy a step added, and
// what stood at the end
struct rocked {
    std::vector<value_t> rates;
    std::vector<value_t> lifted; // the times of the lift-offs
    std::vector<value_t>
        landed; // ... and of the landings, those at one time counted once
    value_t gain{0.0}, energy{0.0};
    size_t down{0};
    std::vector<value_t> path; // the up axis along the ground, step by step
};

template <typename System, typename Contact, typename Lean>
rocked run(System& cl, Contact& gc, block const& k, int steps, Lean lean)
{
    rocked r;
    value_t E = cl.system().total_energy();
    size_t seen = gc.events().size();
    for (int i = 0; i < steps; ++i) {
        gc.step(1e-3);
        value_t const now = cl.system().total_energy();
        r.gain = std::max(r.gain, now - E);
        E = now;
        bool hit = false;
        for (; seen < gc.events().size(); ++seen) {
            auto const& e = gc.events()[seen];
            using kind = std::remove_cvref_t<decltype(e.kind)>;
            if (e.kind == kind::lift_off) r.lifted.push_back(e.t);
            if (e.kind != kind::touchdown) continue;
            hit = true;
            if (r.landed.empty() || e.t != r.landed.back()) r.landed.push_back(e.t);
        }
        if (hit) r.rates.push_back(k.rate_of(E));
        r.path.push_back(lean());
    }
    r.energy = E;
    for (size_t c = 0; c < gc.count(); ++c)
        r.down += gc.active(c) ? 1 : 0;
    return r;
}

inline rocked rock2d(block const& k, int steps)
{
    vec2dp const t{std::cos(k.turn), std::sin(k.turn), 0.0}, n{-t.y, t.x, 0.0};
    closed_loop_system2dp cl;
    cl.system().set_gravity(vec2dp{-grav * n.x, -grav * n.y, 0.0});
    cl.add_frame(static_frame2dp("W"));
    value_t const c = std::cos(k.tilt), s = std::sin(k.tilt);
    value_t const x = k.b - k.b * c + k.h * s, y = k.b * s + k.h * c;
    cl.add_body(static_frame2dp("b", vec2dp{x * t.x + y * n.x, x * t.y + y * n.y, 1.0},
                                k.turn - k.tilt),
                make_plate_body(1.0, 2.0 * k.b, 2.0 * k.h), kin_state2dp{}, 0);
    ground_contact2dp gc(cl,
                         ground_contact2dp::ground_line(O_2dp, vec2dp{t.x, t.y, 1.0}));
    gc.set_hold_in_impacts(k.holds);
    vec2dp const right{k.b, -k.h, 1.0}, left{-k.b, -k.h, 1.0};
    if (k.sole) gc.add({.frame = 1, .point_b = right, .segment = true, .end_b = left});
    else {
        gc.add({.frame = 1, .point_b = right, .unilateral = !k.pinned, .mu = k.mu});
        gc.add({.frame = 1, .point_b = left, .mu = k.mu});
    }
    gc.engage(0);
    return run(cl, gc, k, steps, [&] {
        vec2dp const up = move2dp(vec2dp{0.0, 1.0, 0.0}, cl.system().get_pos_trafo(1, 0));
        return up.x * t.x + up.y * t.y;
    });
}

// in space, on two corners per side; the scene turned about an axis through the origin in
// general position
inline rocked rock3d(block const& k, int steps)
{
    vec3dp const axis{2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0, 0.0};
    mvec3dp_e const G = get_motor(wdg(O_3dp, axis), k.turn);
    auto turned = [&G](value_t x, value_t y, value_t z, value_t w) {
        return move3dp(vec3dp{x, y, z, w}, G);
    };
    closed_loop_system3dp cl;
    cl.system().set_gravity(turned(0.0, 0.0, -grav, 0.0));
    cl.add_frame(static_frame3dp("W"));
    value_t const c = std::cos(k.tilt), s = std::sin(k.tilt);
    mvec3dp_e const M =
        rgpr(G, get_motor(wdg(vec3dp{k.b, 0.0, 0.0, 1.0}, e2_3dp), k.tilt));
    bivec3dp const w = 2.0 * rlog(M);
    cl.add_body(static_frame3dp(
                    "b",
                    unitize(turned(k.b - k.b * c + k.h * s, 0.0, k.b * s + k.h * c, 1.0)),
                    vec3dp{w.vx, w.vy, w.vz, 0.0}),
                make_cuboid_body(1.0, 2.0 * k.b, 0.3, 2.0 * k.h), kin_state3dp{}, 0);
    ground_contact3dp gc(cl, ground_contact3dp::ground_plane(O_3dp,
                                                             turned(1.0, 0.0, 0.0, 1.0),
                                                             turned(0.0, 1.0, 0.0, 1.0)));
    gc.set_hold_in_impacts(k.holds);
    for (value_t const x : {k.b, -k.b})
        for (value_t const y : {0.15, -0.15})
            gc.add({.frame = 1,
                    .point_b = vec3dp{x, y, -k.h, 1.0},
                    .unilateral = !(k.pinned && x > 0.0),
                    .mu = k.mu});
    gc.engage(std::vector<size_t>{0, 1});
    return run(cl, gc, k, steps, [&] {
        vec3dp const up =
            move3dp(move3dp(e3_3dp, cl.system().get_pos_trafo(1, 0)), rrev(G));
        return up.x;
    });
}

// the five ways to stand the block on the ground
struct model {
    char const* name;
    bool space, sole;
    value_t mu;
};
inline constexpr std::array<model, 5> models{
    {{"plane, corners that stick", false, false, sticks},
     {"plane, corners with mu = 1e6", false, false, 1e6},
     {"plane, a segment", false, true, sticks},
     {"space, corners that stick", true, false, sticks},
     {"space, corners with mu = 1e6", true, false, 1e6}}};

inline rocked rock(block k, model const& m, int steps)
{
    k.mu = m.mu;
    k.sole = m.sole;
    return m.space ? rock3d(k, steps) : rock2d(k, steps);
}

// the largest difference of two runs' leans
inline value_t apart(rocked const& p, rocked const& q)
{
    value_t d = (p.path.size() == q.path.size()) ? 0.0 : 1e3;
    for (size_t i = 0; i < std::min(p.path.size(), q.path.size()); ++i)
        d = std::max(d, std::abs(p.path[i] - q.path[i]));
    return d;
}

} // namespace rocking_test

TEST_SUITE("PGA2DP / PGA3DP: a contact that is down only pushes in an impact")
{
    using namespace rocking_test;

    TEST_CASE("ground contact - a block rocks from corner to corner")
    {
        fmt::println("ground contact - a block rocks from corner to corner");

        // Housner (1963): where a rocking block comes down flat, the corner that lands
        // takes the whole impulse and the one it turned about leaves, so the angular
        // momentum about the landing corner stays, and the turning rate goes to
        // 1 - 3/2 sin^2(alpha) of what it was, alpha = atan(b / h). A corner that leaves
        // slower than bounce_threshold() stays, and the block has come to rest: so the
        // number of impacts is known too. A block with sin^2(alpha) >= 2/3 stops at its
        // first impact, both corners pushing. Without friction and restitution the
        // contact that was down used to hold as if the ground could pull, and every block
        // stopped at once.
        value_t const h = 0.3;
        for (value_t const q : {value_t(0.1), value_t(0.25), value_t(0.5), value_t(0.8),
                                value_t(1.0), value_t(1.3), value_t(1.5), value_t(2.0)})
            for (value_t const turn : {value_t(0.0), value_t(-2.5)}) {
                block k{.b = q * h, .h = h, .turn = turn};
                k.tilt = 0.3 * std::min(std::atan(q), value_t(1.0));
                // the rates after each impact until the block rests
                std::vector<value_t> want;
                for (value_t w = k.first_rate() * k.ratio();; w *= k.ratio()) {
                    bool const leaves = 2.0 * k.b * w > 1e-2;
                    want.push_back(leaves ? w : 0.0);
                    if (!leaves) break;
                }
                value_t worst = 0.0;
                size_t impacts = 0;
                for (model const& m : models) {
                    CAPTURE(q);
                    CAPTURE(turn);
                    CAPTURE(m.name);
                    rocked const r = rock(k, m, 3000);
                    REQUIRE(!r.rates.empty());
                    // (the slenderest two still rock after 3 s)
                    bool const rests = q > 0.4;
                    if (rests) REQUIRE(r.rates.size() == want.size());
                    else REQUIRE(r.rates.size() < want.size());
                    for (size_t i = 0; i < r.rates.size(); ++i)
                        worst = std::max(worst, std::abs(r.rates[i] - want[i]));
                    CHECK(worst < 1e-6);
                    // every impact but the last lifts what stood behind, at that time
                    size_t const each = m.space ? 2 : 1;
                    REQUIRE(r.landed.size() == r.rates.size());
                    REQUIRE(r.lifted.size() == each * (r.rates.size() - (rests ? 1 : 0)));
                    for (size_t i = 0; i < r.lifted.size(); ++i)
                        CHECK(r.lifted[i] == r.landed[i / each]);
                    if (rests) {
                        CHECK(r.down == (m.sole ? 1 : 2 * each));
                        CHECK(std::abs(r.energy - grav * h) < 1e-8);
                        CHECK(std::abs(r.path.back()) < 1e-8);
                    }
                    CHECK(r.gain < 1e-12);
                    impacts = r.rates.size();
                }
                if (turn == 0.0)
                    fmt::println("    b / h = {:4.2f}: Housner's {:.6f} at each of {:2} "
                                 "impacts, the rate off by {:.1e} at most",
                                 q, k.ratio(), impacts, worst);
            }

        // and on until the slender one rests as well
        block k{.b = 0.25 * h, .h = h, .tilt = 0.3 * std::atan(value_t(0.25))};
        int n = 1;
        for (value_t w = k.first_rate() * k.ratio(); 2.0 * k.b * w > 1e-2; w *= k.ratio())
            ++n;
        rocked const r = rock(k, models[0], 5000);
        CHECK(r.rates.size() == size_t(n));
        CHECK(r.down == 2);
        fmt::println("");
    }

    TEST_CASE("ground contact - a sticking corner is one with a great mu, in impacts too")
    {
        // A finite mu, however great, takes the general solve at every landing; a contact
        // that sticks whatever pulls takes it only where one of them would have to pull.
        // Both are one motion, step by step, and so are the segment's and the box's in
        // space.
        for (value_t const q : {value_t(0.25), value_t(0.7), value_t(1.1)}) {
            block k{.b = q * 0.3, .tilt = 0.25 * std::atan(q), .turn = 0.4};
            CAPTURE(q);
            CHECK(apart(rock(k, models[0], 2000), rock(k, models[1], 2000)) < 1e-9);
            CHECK(apart(rock(k, models[0], 2000), rock(k, models[2], 2000)) < 1e-9);
            CHECK(apart(rock(k, models[3], 2000), rock(k, models[4], 2000)) < 1e-9);
            CHECK(apart(rock(k, models[0], 2000), rock(k, models[3], 2000)) < 1e-9);
        }
    }

    TEST_CASE("ground contact - set_hold_in_impacts and a bilateral contact")
    {
        fmt::println("ground contact - what is down holds through an impact on demand");

        // Held, or on a bilateral contact at the corner it turns about, the block stops
        // at its first impact, however slender it is.
        for (model const& m : models) {
            CAPTURE(m.name);
            block k{.b = 0.1, .tilt = 0.1};
            size_t const all = m.sole ? 1 : (m.space ? 4 : 2);
            CHECK(rock(k, m, 400).rates[0] > 0.8 * k.first_rate());
            if (m.mu == sticks) { // (with a mu a contact takes part as before)
                k.holds = true;
                rocked const r = rock(k, m, 400);
                REQUIRE(r.rates.size() == 1);
                CHECK(r.rates[0] < 1e-6);
                CHECK(r.lifted.empty());
                CHECK(r.down == all);
                k.holds = false;
            }
            if (m.mu == sticks && !m.sole) {
                k.pinned = true;
                rocked const r = rock(k, m, 400);
                REQUIRE(r.rates.size() == 1);
                CHECK(r.rates[0] < 1e-6);
                CHECK(r.lifted.empty());
                CHECK(r.down == all);
            }
        }

        // Where every contact pushes the setting changes nothing, not in the last digit:
        // the stout block, stopped at its first impact.
        for (model const& m : models) {
            CAPTURE(m.name);
            block k{.b = 0.5, .tilt = 0.1, .turn = 0.7};
            rocked const free = rock(k, m, 600);
            k.holds = true;
            CHECK(free.rates.size() == 1);
            CHECK(apart(free, rock(k, m, 600)) == 0.0);
        }

        // the setting itself: off at first, and kept by a layer copied onto a copy
        closed_loop_system2dp cl2;
        cl2.add_frame(static_frame2dp("W"));
        ground_contact2dp gc2(cl2,
                              ground_contact2dp::ground_line(O_2dp, vec2dp{1, 0, 1}));
        closed_loop_system3dp cl3;
        cl3.add_frame(static_frame3dp("W"));
        ground_contact3dp gc3(cl3, ground_contact3dp::ground_plane(
                                       O_3dp, vec3dp{1, 0, 0, 1}, vec3dp{0, 1, 0, 1}));
        CHECK_FALSE(gc2.hold_in_impacts());
        CHECK_FALSE(gc3.hold_in_impacts());
        gc2.set_hold_in_impacts(true);
        gc3.set_hold_in_impacts(true);
        CHECK(gc2.hold_in_impacts());
        CHECK(gc3.hold_in_impacts());
        closed_loop_system2dp cl2c = cl2;
        closed_loop_system3dp cl3c = cl3;
        CHECK(ground_contact2dp(gc2, cl2c).hold_in_impacts());
        CHECK(ground_contact3dp(gc3, cl3c).hold_in_impacts());
        fmt::println("");
    }

    TEST_CASE("ground contact - a sticking point that would pull at its own landing")
    {
        fmt::println("ground contact - a rod's end that sticks where it lands, or skips");

        // A rod's end comes down with (vt, vn), the lever r from its center: per unit
        // impulse the end's velocity changes by S = 1/m + r_n^2 / I along the ground,
        // 1/m + r_t^2 / I along the normal, and -r_t r_n / I across. Stopped along the
        // ground, the end goes on along the normal with vn + r_t r_n / (I S_tt) vt: below
        // zero the ground has to push as well, and the end stays where it is; above, it
        // would have to pull, so it does not: the end is stopped along the ground alone
        // and leaves.
        value_t const m = 1.3, L = 0.5, th = 0.6, vn = -0.8;
        value_t const I = m * (4.0 * L * L + 4.0e-4) / 12.0;
        value_t const rt = -L * std::sin(th), rn = -L * std::cos(th);
        value_t const Stt = 1.0 / m + rn * rn / I, Stn = -rt * rn / I;
        value_t const edge = vn * Stt / Stn; // the vt at which the end just rests
        CHECK(edge > 0.0);
        auto check = [&](auto& gc, value_t vt, size_t t_row, size_t n_row,
                         auto velocity) {
            CAPTURE(vt);
            gc.step(2e-8);             // (the end starts 1e-8 above the ground)
            auto of_rod = gc.events(); // (a box beside it has events of its own)
            std::erase_if(of_rod, [](auto const& e) { return e.contact != 0; });
            REQUIRE(!of_rod.empty());
            auto const& P = of_rod[0].impulse; // (its rows come first)
            value_t const up = vn - Stn / Stt * vt;
            std::array<value_t, 2> const v = velocity();
            CHECK(std::abs(v[0]) < 1e-5);
            if (gc.hold_in_impacts()) { // held whatever it takes, so with a pull
                CHECK(std::abs(v[1]) < 1e-5);
                CHECK((-P[n_row] < 0.0) == (up > 0.0));
                return up;
            }
            bool const skips = up > 1e-2; // bounce_threshold()
            CHECK(gc.active(0) == !skips);
            CHECK(of_rod.size() == (skips ? 2 : 1));
            CHECK(std::abs(v[1] - (skips ? up : 0.0)) < 1e-5);
            if (skips) {
                CHECK(std::abs(-P[t_row] + vt / Stt) < 1e-5);
                CHECK(P[n_row] == 0.0);
            }
            else if (up < 0.0) CHECK(-P[n_row] > 0.0);
            return up;
        };
        // Each also with a box that rests 5 m away on contacts WITH friction: every
        // impact is then solved with friction, and the rod's end has to do what it does
        // alone.
        struct setting {
            bool holds, beside;
        };
        for (auto const [holds, beside] : {setting{false, false}, setting{true, false},
                                           setting{false, true}, setting{true, true}})
            for (value_t const share :
                 {value_t(-1.0), value_t(0.0), value_t(0.9), value_t(1.005), value_t(1.1),
                  value_t(2.0), value_t(5.0)}) {
                // a fifth of vt from the rate of turn, the rest from the center
                value_t const vt = share * edge, w = -0.2 * vt / rn;
                value_t const cx = vt + w * rn, cy = vn - w * rt; // v = c + w (-rn, rt)
                // (heavy enough to stay on its end while it turns about it)
                closed_loop_system2dp cl2;
                cl2.system().set_gravity(vec2dp{0.0, -100.0, 0.0});
                cl2.add_frame(static_frame2dp("W"));
                cl2.add_body(
                    static_frame2dp("rod", vec2dp{0.0, 1e-8 - rn, 1.0}, -th),
                    make_plate_body(m, 0.02, 2.0 * L),
                    kin_state2dp{.vel =
                                     vec2dp{cx * std::cos(th) - cy * std::sin(th),
                                            cx * std::sin(th) + cy * std::cos(th), 0.0},
                                 .omega = w},
                    0);
                ground_contact2dp gc2(
                    cl2, ground_contact2dp::ground_line(O_2dp, vec2dp{1.0, 0.0, 1.0}));
                gc2.set_hold_in_impacts(holds);
                gc2.add({.frame = 1, .point_b = vec2dp{0.0, -L, 1.0}});
                if (beside) {
                    cl2.add_body(static_frame2dp("box", vec2dp{5.0, 0.1, 1.0}),
                                 make_plate_body(1.0, 0.2, 0.2), kin_state2dp{}, 0);
                    for (value_t const x : {-0.1, 0.1})
                        gc2.engage(gc2.add(
                            {.frame = 2, .point_b = vec2dp{x, -0.1, 1.0}, .mu = 0.5}));
                }
                auto v2 = [&] {
                    vec2dp const v = cl2.system().point_velocity(gc2.contact_point(0), 1);
                    return std::array<value_t, 2>{v.x, v.y};
                };
                // (the rod's end is at its lower tip: r = R(-th) (0, -L))
                vec2dp const r2 = gc2.contact_point(0);
                CHECK(std::abs(r2.x - rt) < 1e-12);
                CHECK(std::abs(v2()[0] - vt) < 1e-12);
                CHECK(std::abs(v2()[1] - vn) < 1e-12);
                value_t const up = check(gc2, vt, 0, 1, v2);

                // the same rod in the plane y = 0 of space
                closed_loop_system3dp cl3;
                cl3.system().set_gravity(vec3dp{0.0, 0.0, -100.0, 0.0});
                cl3.add_frame(static_frame3dp("W"));
                cl3.add_body(
                    static_frame3dp("rod", vec3dp{0.0, 0.0, 1e-8 - rn, 1.0},
                                    vec3dp{0.0, th, 0.0, 0.0}),
                    make_cuboid_body(m, 0.02, 0.02, 2.0 * L),
                    kin_state3dp{.vel =
                                     vec3dp{cx * std::cos(th) - cy * std::sin(th), 0.0,
                                            cx * std::sin(th) + cy * std::cos(th), 0.0},
                                 .omega = vec3dp{0.0, -w, 0.0, 0.0}},
                    0);
                ground_contact3dp gc3(cl3, ground_contact3dp::ground_plane(
                                               O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0},
                                               vec3dp{0.0, 1.0, 0.0, 1.0}));
                gc3.set_hold_in_impacts(holds);
                gc3.add({.frame = 1, .point_b = vec3dp{0.0, 0.0, -L, 1.0}});
                if (beside) {
                    cl3.add_body(static_frame3dp("box", vec3dp{5.0, 0.0, 0.1, 1.0}),
                                 make_cuboid_body(1.0, 0.2, 0.2, 0.2), kin_state3dp{}, 0);
                    for (value_t const x : {-0.1, 0.1})
                        for (value_t const y : {-0.1, 0.1})
                            gc3.engage(gc3.add({.frame = 2,
                                                .point_b = vec3dp{x, y, -0.1, 1.0},
                                                .mu = 0.5}));
                }
                auto v3 = [&] {
                    vec3dp const v = cl3.system().point_velocity(gc3.contact_point(0), 1);
                    return std::array<value_t, 2>{v.x, v.z};
                };
                CHECK(std::abs(v3()[0] - vt) < 1e-12);
                CHECK(std::abs(v3()[1] - vn) < 1e-12);
                (void)check(gc3, vt, 0, 2, v3);
                if (holds || beside) continue;
                fmt::println(
                    "    along the ground at {:6.3f} m/s: the end would {} {:.4f} "
                    "m/s; it {}",
                    vt, up > 0.0 ? "open at" : "close at", std::abs(up),
                    gc2.active(0) ? "stays" : "leaves");
            }
        fmt::println("");
    }

    TEST_CASE("ground contact - a point a rounding below the ground and rising")
    {
        // A contact that leaves in an impact starts where it was, on the ground or a
        // rounding below it. It lands when it comes down, not while it rises through the
        // ground: here from 5e-10 m below at 1e-4 m/s, which used to end within 1e-10 s
        // in an impact that pulled.
        value_t const deep = 5e-10, up = 1e-4;
        value_t const T = (up + std::sqrt(up * up - 2.0 * grav * deep)) / grav;
        auto check = [&](auto& gc) {
            gc.step(1e-3);
            REQUIRE(gc.events().size() == 1);
            CHECK(std::abs(gc.events()[0].t - T) < 1e-9);
            CHECK(std::abs(gc.events()[0].impulse.back() + (grav * T - up)) < 1e-8);
        };
        closed_loop_system2dp cl2;
        cl2.system().set_gravity(vec2dp{0.0, -grav, 0.0});
        cl2.add_frame(static_frame2dp("W"));
        cl2.add_body(static_frame2dp("b", vec2dp{0.0, 0.1 - deep, 1.0}),
                     make_disc_body(1.0, 0.1), kin_state2dp{.vel = vec2dp{0.0, up, 0.0}},
                     0);
        ground_contact2dp gc2(cl2,
                              ground_contact2dp::ground_line(O_2dp, vec2dp{1, 0, 1}));
        gc2.add({.frame = 1, .point_b = vec2dp{0.0, -0.1, 1.0}});
        check(gc2);
        closed_loop_system3dp cl3;
        cl3.system().set_gravity(vec3dp{0.0, 0.0, -grav, 0.0});
        cl3.add_frame(static_frame3dp("W"));
        cl3.add_body(static_frame3dp("b", vec3dp{0.0, 0.0, 0.1 - deep, 1.0}),
                     make_cuboid_body(1.0, 0.2, 0.2, 0.2),
                     kin_state3dp{.vel = vec3dp{0.0, 0.0, up, 0.0}}, 0);
        ground_contact3dp gc3(cl3, ground_contact3dp::ground_plane(
                                       O_3dp, vec3dp{1, 0, 0, 1}, vec3dp{0, 1, 0, 1}));
        gc3.add({.frame = 1, .point_b = vec3dp{0.0, 0.0, -0.1, 1.0}});
        check(gc3);
    }

    TEST_CASE("ground contact - boxes on sticking corners dropped at random")
    {
        fmt::println("ground contact - boxes on sticking corners dropped at random");

        // Boxes, and in the plane hinged pairs of them, thrown onto a slope they stick
        // to, on all their corners (or, in the plane, on two long sides). No step adds
        // energy, and no corner sinks into the ground. In an impact that lifts something,
        // what leaves got no impulse along the normal and every other contact pushes.
        // Where nothing leaves, one that would have opened slower than
        // bounce_threshold() is held, by no more than a box's mass times that speed.
        struct tally {
            size_t scenes{0}, impacts{0}, lifting{0}, held{0};
            value_t gain{0.0}, sunk{0.0}, pull{0.0}, held_pull{0.0};
        };
        // one step; `below` gives a contact's depth, `push` the normal part of its
        // impulse
        auto watch = [](auto& cl, auto& gc, tally& t, bool single, size_t rows,
                        auto below, auto push) {
            ++t.scenes;
            value_t E = cl.system().total_energy();
            size_t seen = 0;
            for (int i = 0; i < 1000; ++i) {
                std::vector<char> down(gc.count());
                for (size_t c = 0; c < gc.count(); ++c)
                    down[c] = gc.active(c);
                gc.step(1e-3);
                value_t const now = cl.system().total_energy();
                t.gain = std::max(t.gain, now - E);
                E = now;
                for (size_t c = 0; c < gc.count(); ++c)
                    t.sunk = std::max(t.sunk, below(c));
                while (seen < gc.events().size()) {
                    // the landings of one time, then the lift-offs of that time
                    auto const& ev = gc.events();
                    if (!ev[seen].touchdown) {
                        down[ev[seen++].contact] = 0;
                        continue;
                    }
                    size_t const first = seen;
                    while (seen < ev.size() && ev[seen].touchdown &&
                           ev[seen].t == ev[first].t)
                        down[ev[seen++].contact] = 1;
                    std::vector<char> leaves(gc.count(), 0);
                    size_t n = 0;
                    for (; seen < ev.size() && !ev[seen].touchdown &&
                           ev[seen].t == ev[first].t;
                         ++seen, ++n)
                        leaves[ev[seen].contact] = 1;
                    auto const& L = ev[first].impulse;
                    size_t const all = size_t(std::count(down.begin(), down.end(), 1));
                    if (rows == 0 || L.size() != rows * all) continue; // (a segment)
                    ++t.impacts;
                    t.lifting += n > 0 ? 1 : 0;
                    value_t most = 0.0, least = 0.0, gone = 0.0;
                    for (size_t c = 0, r = 0; c < gc.count(); ++c) {
                        if (!down[c]) continue;
                        value_t const P = push(L, r);
                        r += rows;
                        most = std::max(most, std::abs(P));
                        least = std::min(least, P);
                        if (leaves[c]) gone = std::max(gone, std::abs(P));
                    }
                    if (n > 0) t.pull = std::max({t.pull, -least / most, gone / most});
                    else {
                        t.held += least < -1e-9 * most ? 1 : 0;
                        if (single) t.held_pull = std::max(t.held_pull, -least);
                    }
                    for (size_t c = 0; c < gc.count(); ++c)
                        if (leaves[c]) down[c] = 0;
                }
            }
        };
        auto report = [](char const* where, tally const& t) {
            CHECK(t.gain < 1e-9);
            CHECK(t.sunk < 1e-6);
            CHECK(t.pull < 1e-9);
            CHECK(t.held_pull < 1e-2); // (the mass 1 kg times the threshold)
            CHECK(t.lifting > t.scenes);
            fmt::println(
                "    {}: {} scenes, {} impacts, {} of them lift something, {} hold "
                "what would open slowly; the most energy added {:.1e} J",
                where, t.scenes, t.impacts, t.lifting, t.held, t.gain);
        };

        draws u(20261226u);
        tally plane;
        for (int scene = 0; scene < 120; ++scene) {
            value_t const hx = u(0.05, 0.3), hz = u(0.05, 0.3), slope = u(-0.2, 0.2);
            bool const pair = u.one_in(3), soles = u.one_in(3);
            closed_loop_system2dp cl;
            cl.system().set_gravity(
                vec2dp{grav * std::sin(slope), -grav * std::cos(slope), 0.0});
            cl.add_frame(static_frame2dp("W"));
            value_t const up = std::hypot(hx, hz) + (pair ? 2.0 * hx + 0.1 : 0.0);
            // (drawn in this order on every compiler)
            value_t const lean = u(-3.0, 3.0);
            vec2dp const v{u(-1.5, 1.5), u(-1.5, 1.5), 0.0};
            value_t const w = u(-6.0, 6.0);
            cl.add_body(static_frame2dp("b", vec2dp{0.0, up, 1.0}, lean),
                        make_plate_body(1.0, 2.0 * hx, 2.0 * hz),
                        kin_state2dp{.vel = v, .omega = w}, 0);
            if (pair) {
                value_t const m2 = u(0.3, 1.5), bend = u(0.3, 1.0);
                cl.add_revolute_body(
                    static_frame2dp("c", vec2dp{2.0 * hx + 0.02, 0.0, 1.0}, 0.0),
                    make_plate_body(m2, 2.0 * hx, 2.0 * hz), vec2dp{-hx - 0.01, 0.0, 1.0},
                    bend, 0.0, 1);
                cl.system().set_joint_spring_damper(2, 12.0, 0.1, 0.0);
            }
            ground_contact2dp gc(
                cl, ground_contact2dp::ground_line(O_2dp, vec2dp{1.0, 0.0, 1.0}));
            std::vector<std::pair<size_t, vec2dp>> corners;
            for (size_t f = 1; f <= (pair ? 2u : 1u); ++f)
                for (value_t const z : {-hz, hz}) {
                    vec2dp const A{-hx, z, 1.0}, B{hx, z, 1.0};
                    if (soles)
                        gc.add({.frame = f, .point_b = A, .segment = true, .end_b = B});
                    else {
                        gc.add({.frame = f, .point_b = A});
                        gc.add({.frame = f, .point_b = B});
                    }
                    corners.push_back({f, A});
                    corners.push_back({f, B});
                }
            watch(
                cl, gc, plane, !pair, soles ? 0 : 2,
                [&](size_t c) {
                    value_t d = 0.0;
                    for (size_t q = c; q < corners.size(); q += gc.count())
                        d = std::max(d, -unitize(move2dp(corners[q].second,
                                                         cl.system().get_pos_trafo(
                                                             corners[q].first, 0)))
                                             .y);
                    return d;
                },
                [](std::vector<value_t> const& L, size_t r) { return -L[r + 1]; });
        }
        report("plane", plane);

        tally space;
        for (int scene = 0; scene < 30; ++scene) {
            value_t const hx = u(0.05, 0.3), hy = u(0.05, 0.3), hz = u(0.05, 0.3);
            value_t const slope = u(-0.2, 0.2);
            closed_loop_system3dp cl;
            cl.system().set_gravity(
                vec3dp{grav * std::sin(slope), 0.0, -grav * std::cos(slope), 0.0});
            cl.add_frame(static_frame3dp("W"));
            vec3dp const lean{u(-1.5, 1.5), u(-1.5, 1.5), u(-1.5, 1.5), 0.0};
            vec3dp const v{u(-1.0, 1.0), u(-1.0, 1.0), u(-1.0, 1.0), 0.0};
            vec3dp const w{u(-6.0, 6.0), u(-6.0, 6.0), u(-6.0, 6.0), 0.0};
            value_t const up = std::sqrt(hx * hx + hy * hy + hz * hz);
            cl.add_body(static_frame3dp("b", vec3dp{0.0, 0.0, up, 1.0}, lean),
                        make_cuboid_body(1.0, 2.0 * hx, 2.0 * hy, 2.0 * hz),
                        kin_state3dp{.vel = v, .omega = w}, 0);
            ground_contact3dp gc(
                cl, ground_contact3dp::ground_plane(O_3dp, vec3dp{1.0, 0.0, 0.0, 1.0},
                                                    vec3dp{0.0, 1.0, 0.0, 1.0}));
            std::vector<vec3dp> corners;
            for (value_t const x : {-hx, hx})
                for (value_t const y : {-hy, hy})
                    for (value_t const z : {-hz, hz}) {
                        corners.push_back(vec3dp{x, y, z, 1.0});
                        gc.add({.frame = 1, .point_b = corners.back()});
                    }
            watch(
                cl, gc, space, true, 3,
                [&](size_t c) {
                    return -unitize(move3dp(corners[c], cl.system().get_pos_trafo(1, 0)))
                                .z;
                },
                [](std::vector<value_t> const& L, size_t r) { return -L[r + 2]; });
        }
        report("space", space);
        fmt::println("");
    }
}
